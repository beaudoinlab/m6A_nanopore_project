import numpy as np
import pandas as pd
from copy import deepcopy
import cevbio_copy as cb, json
from cevbio_copy import genome
import ast
import os
from functools import partial
from collections import Counter
import matplotlib as mpl
mpl.rcParams['svg.fonttype'] = 'none'
mpl.rcParams['font.family'] = 'DejaVu Sans'
import matplotlib.pyplot as plt
import seaborn as sns
import datetime
today = datetime.datetime.today().strftime('%m%d%y')
from scipy.stats import mannwhitneyu
from statannotations.Annotator import Annotator

'''
####
NOTE: Look for __name__ == "__main__" at the bottom of the script for instructions (around line 275)
###
'''

# on pc have low memory true, but could be false on cluster
def read_data_processor(path1,path2,low_memory = True):
#2h

    pr_rep1 = pd.read_csv(path1,sep="\t",low_memory=low_memory)

    pr_rawreadcount_rep1 = len(pr_rep1)

    pr_rep1['assignment_type'] = pr_rep1['assignment_type'].fillna(' ')
    pr_rep1= pr_rep1[pr_rep1['assignment_type'].str.contains('unique')]



    pr_rep2 = pd.read_csv(path2,sep="\t",low_memory=low_memory)

    pr_rawreadcount_rep2 = len(pr_rep2)


    pr_rep2['assignment_type'] = pr_rep2['assignment_type'].fillna(' ')
    pr_rep2= pr_rep2[pr_rep2['assignment_type'].str.contains('unique')]


    isoform_cutoff1 = pr_rep1.groupby('isoform_id',as_index=False).read_id.count()
    isoform_cutoff1 = set(isoform_cutoff1[isoform_cutoff1.read_id > 25]['isoform_id'].tolist())

    #pr_rep1 = pr_rep1.progress_apply(lambda x: x.isoform_id in isoform_cutoff.tolist(),axis=1)
    #pr_rep1 = pr_rep1.merge(isoform_cutoff, on='isoform_id',how='inner')
    isoform_cutoff2 = pr_rep2.groupby('isoform_id',as_index=False).read_id.count()
    isoform_cutoff2 = set(isoform_cutoff2[isoform_cutoff2.read_id > 25]['isoform_id'].tolist())

    #pr_rep2 = pr_rep2.progress_apply(lambda x: x.isoform_id in isoform_cutoff.tolist(),axis=1)
    #pr_rep2 = pr_rep2.merge(isoform_cutoff, on='isoform_id',how='inner')

    isoform_cutoff = isoform_cutoff1.intersection(isoform_cutoff2)
    '''
    pr_2h = pd.concat([pr_2h_rep1,pr_2h_rep2], ignore_index=True)
    pr_2h['assignment_type'] = pr_2h['assignment_type'].fillna(' ')
    '''
    pr_rep1 = pr_rep1[pr_rep1['isoform_id'].apply(lambda x: x in isoform_cutoff)]
    pr_rep2 = pr_rep2[pr_rep2['isoform_id'].apply(lambda x: x in isoform_cutoff)]
    pr =  pd.concat([pr_rep1,pr_rep2], ignore_index=True)#pr_2h[pr_2h['assignment_type'].str.contains('unique')]
    

    return pr, pr_rep1, pr_rep2




def is_captured(r,appended = False):

    x = r['isoform_id']

    pos = deepcopy(r['pos_m6A_sites']) #m6a modification on genome

    pos = set([j for i in pos for j in i]) #set([j-1 for i in pos for j in i])
    
    methylated = len(pos) > 0
    if methylated:
        furthest_m6as = min(pos),max(pos)
    else:
        furthest_m6as = None, None    


    sites = []
    num = []
    new_reads = []
    new_starts = []
    new_ends = []
    new_tails = []
    count = 0
    for i in range(len(r.read_length)):
        #if r.read_length[i] > (r.exons_on_transcript[-1][-1] - furthest_m6a):
        if methylated:

            if min(r.start_aln[i],r.end_aln[i]) > furthest_m6as[0] or max(r.start_aln[i],r.end_aln[i]) < furthest_m6as[1]:
                count+=1
                continue
            
        if appended:
            sites.append(r.pos_m6A_sites[i])
        else:
            sites.extend(r.pos_m6A_sites[i])
        num.append(r.num_m6a_sites[i])
        new_reads.append(r.read_length[i])
        new_starts.append(r.start_aln[i])
        new_ends.append(r.end_aln[i])
        new_tails.append(r.tailfindr[i])

    return [sites,num,new_reads,new_starts,new_ends,new_tails]
    
# ---- Coordinate conventions: set these once, used by every function below ----
# Exons are assumed 0-based half-open [start, end).
ALN_START_ONE_BASED = True   # True if start_aln is 1-based (e.g. SAM POS)
M6A_ONE_BASED       = True   # True if pos_m6A_sites are 1-based
# end_aln: the last aligned base is end_aln - 1 whether end_aln is 1-based inclusive
# or 0-based exclusive, so it needs no flag.


def _locate(pos, exons, strand):
    """Classify a 0-based genomic base: 'none' (exonic), 'internal_misalign' (intronic),
    'long_utr5' or 'long_utr3' (outside the annotated transcript, in transcript orientation)."""
    if pos < exons[0][0]:
        return 'long_utr5' if strand == '+' else 'long_utr3'
    if pos >= exons[-1][1]:
        return 'long_utr3' if strand == '+' else 'long_utr5'
    if any(s <= pos < e for s, e in exons):
        return 'none'
    return 'internal_misalign'


def _read_end_bases(r, strand):
    """0-based genomic positions of the read's 5' and 3' terminal aligned bases."""
    first = r['start_aln'] - 1 if ALN_START_ONE_BASED else r['start_aln']
    last = r['end_aln'] - 1
    return (first, last) if strand == '+' else (last, first)


def _m6a_positions(r):
    return [p - 1 for p in r['pos_m6A_sites']] if M6A_ONE_BASED else list(r['pos_m6A_sites'])


def _check_mapper(r, strand):
    mapper = cb.genome.CoordMapper(r['exons'], strand)
    mapped = [tuple(e) for e in mapper.coords_genome2transcript_0based(r['exons'])]
    expected = [tuple(e) for e in r['exons_on_transcript']]
    if mapped != expected:
        raise ValueError(
            f"Coordinate mapping mismatch for read {r.get('read_id')}:\n"
            f"  mapped:   {mapped}\n  expected: {expected}"
        )
    return mapper

def _snap_to_splice_site(pos, exons, strand, which_end, mode='nearest'):
    """
    Move an intronic 0-based genomic base to an exon boundary next to that intron.

    which_end: '5' or '3' (which end of the read this is, in transcript orientation)
    mode:
      'nearest' - the closer flanking boundary (ties go inward, toward the read body)
      'inward'  - always the boundary inside the read, so the read only ever gets shorter
    """
    for (s0, e0), (s1, e1) in zip(exons, exons[1:]):
        if e0 <= pos < s1:
            left, right = e0 - 1, s1      # last base of upstream exon, first base of downstream exon
            break
    else:
        raise ValueError(f"Position {pos} is not intronic")

    # Inward = genomically rightward for a + strand 5' end or a - strand 3' end
    inward = right if (strand == '+') == (which_end == '5') else left

    if mode == 'inward':
        return inward
    d_left, d_right = pos - left, right - pos
    if d_left == d_right:
        return inward
    return left if d_left < d_right else right


def read_grapher(r, snap_mode='nearest'):

    NONE_RESULT = [None] * 9
    strand = r['strand']
    exons = sorted(tuple(e) for e in r['exons'])
    tx_len = sum(e - s for s, e in exons)

    mapper = _check_mapper(r, strand)

    # m6A sites: every site must be exonic, otherwise the read is rejected
    tpos = []
    for site in _m6a_positions(r):
        if _locate(site, exons, strand) != 'none':
            return NONE_RESULT
        tpos.append(mapper.coord_genome2transcript_0based(site))

    five_base, three_base = _read_end_bases(r, strand)

    # 5' end
    loc5 = _locate(five_base, exons, strand)
    if loc5 == 'none':
        start = mapper.coord_genome2transcript_0based(five_base)
    elif loc5 == 'long_utr5':
        start = 0
    elif loc5 == 'internal_misalign':
        snapped = _snap_to_splice_site(five_base, exons, strand, '5', snap_mode)
        start = mapper.coord_genome2transcript_0based(snapped)
    else:                       # 5' end lies beyond the transcript's 3' end: no overlap
        return NONE_RESULT

    # 3' end
    loc3 = _locate(three_base, exons, strand)
    if loc3 == 'none':
        end = mapper.coord_genome2transcript_0based(three_base)
    elif loc3 == 'long_utr3':
        end = tx_len - 1
    elif loc3 == 'internal_misalign':
        snapped = _snap_to_splice_site(three_base, exons, strand, '3', snap_mode)
        end = mapper.coord_genome2transcript_0based(snapped)
    else:                       # 3' end lies before the transcript's 5' end: no overlap
        return NONE_RESULT

    if start > end:             # e.g. both ends in the same intron and snapped apart
        return NONE_RESULT

    return [r['isoform_id'], tpos, r['read_length'], start, end, r['tailfindr'],
            r['utr5_exons_on_transcript'], r['cds_exons_on_transcript'],
            r['utr3_exons_on_transcript']]


def read_plotter(iso,prdf,plot_pa_tail = False, m6aposcolor = 'red', m6a_read_color = 'silver', nonm6a_read_color = 'gainsboro',
                utr5splice_color = 'blue', cdssplice_color = 'green', utr3splice_color = 'purple', start_codon_color = 'brown',
                 stop_codon_color = 'magenta',max_reads_to_plot = 2000): #originally m6a_read_color = 'dimgrey', nonm6a_read_color = 'gainsboro'
    

    temp = prdf[prdf['isoform_id'] == iso]
    #display(temp.head(3))
    example = pd.DataFrame()
    #print(temp[['isoform_id','pos_m6A_sites','tailfindr']])
    example[['isoform','pos','sequence_length','read_start','read_end','tailfindr','utr5_exons_on_transcript','cds_exons_on_transcript','utr3_exons_on_transcript']] = temp.explode(['start_aln','end_aln','pos_m6A_sites','read_length','tailfindr']).apply(read_grapher,axis=1,result_type = 'expand').reset_index(drop=True)

    if not plot_pa_tail:
        example.drop(columns=['tailfindr'], inplace=True)

    example.dropna(inplace=True)

    example['has_m6a'] = example['pos'].apply(lambda x:  len(x)>0 )
    #display(example.head(3))
    max_len = example['sequence_length'].max()  # longest sequence
    if plot_pa_tail:
        max_tail = example['tailfindr'].max()  # longest tail
    example['read_length'] = example['read_end'] - example['read_start']
    example.sort_values(by=['has_m6a','read_length'],inplace=True)#,ascending=False)
    if sort_by_tail == True:
        example.sort_values(by=['has_m6a','tailfindr'],inplace=True)#,ascending=False)
    example.reset_index(inplace=True, drop=True)

    #example['pair1_present'] = example.apply(lambda x: x['pair'][0] in x['pos'],axis=1)

    #example.sort_values(by='pair1_present',inplace=True,ascending=False)

    markersize = 3 if example.shape[0] < 1000 else 1
    linewidth = 3 if example.shape[0] < 1000 else 1

    fig, axbig = plt.subplots(1,1,figsize=(10, 15)) ### figure size original 10, 30
    label_m6A = True
    
    print(list(example.columns))
    print(example.head())
    print(example.tail())
    print(example.describe())


    if max_reads_to_plot is None or max_reads_to_plot <= 0:
        max_reads_to_plot = example.shape[0]

    print(f"Total reads for isoform {iso}: {example.shape[0]}. Plotting the longest {max_reads_to_plot} reads." if example.shape[0] > max_reads_to_plot else f"Total reads for isoform {iso}: {example.shape[0]}. Plotting all reads.")

    length_cutoff = example['sequence_length'].sort_values(ascending=False).iloc[max_reads_to_plot-1] if example.shape[0] > max_reads_to_plot else 0



    plot_df = example[example['sequence_length'] >= length_cutoff].reset_index(drop=True)

    for idx, row in plot_df.iterrows():
        L = row['sequence_length']
        offset = max_len - L
        y = idx
        
        # draw right-aligned baseline
        '''
        if (row['pair'][0] in row['pos']):
            ax.hlines(y, offset, max_len, color='green', linewidth=2)
        else:
        '''    
        axbig.hlines(y, row['read_start'], row['read_end'], color=nonm6a_read_color if len(row['pos']) == 0 else m6a_read_color, linewidth=linewidth,zorder=-1) #y,offset, max_len, color='gainsboro', linewidth=2,zorder=-1)
        if plot_pa_tail:
            axbig.hlines(y, row['read_end'], row['read_end'] + row['tailfindr'], color='purple', linewidth=linewidth,zorder=-1)
        # plot markers, shifted by offset
        for p in row['pos']:
            x = p #offset + p            
            axbig.scatter(x, y, marker='*', s=markersize, color=m6aposcolor,
                    label="m6A sites" if label_m6A else "",zorder=0)
            label_m6A = False
    
    utr5_splice_sites = sorted(list(set([j for i in example.utr5_exons_on_transcript.iloc[0] for j in i])))
    cds_splice_sites = sorted(list(set([j for i in example.cds_exons_on_transcript.iloc[0] for j in i])))
    utr3_splice_sites = sorted(list(set([j for i in example.utr3_exons_on_transcript.iloc[0] for j in i])))

    spliceflag = True
    for s in utr5_splice_sites:
        axbig.axvline(x=s, color=utr5splice_color, linestyle='--', linewidth=0.5, label='5\'UTR splice sites' if spliceflag else "",zorder=-1)
        spliceflag = False
    spliceflag = True
    for s in cds_splice_sites:
        axbig.axvline(x=s, color=cdssplice_color, linestyle='--', linewidth=0.5, label='CDS splice sites' if spliceflag else "",zorder=-1)
        spliceflag = False
    spliceflag = True
    for s in utr3_splice_sites: 
        axbig.axvline(x=s, color=utr3splice_color, linestyle='--', linewidth=0.5, label='3\'UTR splice sites' if spliceflag else "",zorder=-1)
        spliceflag = False
    
    start_codon = example.cds_exons_on_transcript.iloc[0][0][0]
    stop_codon = example.cds_exons_on_transcript.iloc[0][-1][1]
    axbig.axvline(x=start_codon, color=start_codon_color, linestyle='-', linewidth=0.5, label='Start codon',zorder=-1)
    axbig.axvline(x=stop_codon, color=stop_codon_color, linestyle='-', linewidth=0.5, label='Stop codon',zorder=-1)
            
    axbig.set_xlim(-1, example['read_end'].max() + 1 if not plot_pa_tail else example['read_end'].max() + max_tail + 1)
    axbig.set_ylim(-1, len(plot_df))
    axbig.set_yticks(range(len(plot_df)))
    axbig.set_yticklabels([])#f'Row {i}' for i in example.index])
    axbig.set_xlabel('Position on transcript')
    axbig.set_ylabel('Reads (Sorted by length and m6A presence)')
    axbig.set_title(f'{f"Top {max_reads_to_plot}" if max_reads_to_plot else ""} Reads of isoform {iso} with {len(example[example.has_m6a])} reads having m6A and {len(example[~example.has_m6a])} reads without m6A')
    leg = axbig.legend(loc='lower left')
    #leg.set_color('gray')
    #print(pie_dict)
    plt.tight_layout()
    
    if plot_pa_tail == True:
        figtail, axtail =  plt.subplots(1,1,figsize=(7, 7))
        sns.boxplot(
            x="has_m6a",
            y="tailfindr",
            data=example,
            ax=axtail,
            showfliers=False,
            color="mediumorchid",
            boxprops=dict(edgecolor="black", linewidth=2),
            whiskerprops=dict(color="black", linewidth=2),
            capprops=dict(color="black", linewidth=2),
            medianprops=dict(color="black", linewidth=2)
        )
        
        axtail.set_ylabel("Tail Length by m6A Status")
        axtail.set_title(f'{f"Top {max_reads_to_plot}" if max_reads_to_plot else ""} Reads of isoform {iso} with {len(example[example.has_m6a])} reads having m6A and {len(example[~example.has_m6a])} reads without m6A, polyA tail length')
        # Define comparison pairs
        pairs = [(True, False)]
        
        # Add Mann-Whitney test with stars
        annotator = Annotator(
            axtail,
            pairs,
            data=example,
            x="has_m6a",
            y="tailfindr"
        )
        
        annotator.configure(
            test='Mann-Whitney',
            text_format='star',   # shows *, **, ***, ****
            loc='inside',
            verbose=1
        )
        
        annotator.apply_and_annotate()
        # Extract p-value
        p_value = annotator.annotations[0].data.pvalue
        pv = str(p_value)
        axtail.set_xlabel("Contains m6A (p_value = %s)"%(pv))
    else:
         figtail = None
         axtail = None
    

    return fig,axbig, figtail, axtail





#################### Here is where you put in your input paths and ids !!!! :D ###################################

if __name__ == "__main__":

    print(f"\n\nWARNING: If you are running this script make sure to change the paths in the read_data_processor function to the correct paths for your data. The current paths are placeholders and may not work for your specific dataset.")

    '''
        Below are the variables/paths/names to be changed as per need and compatibility

    '''
    low_memory = False # Whether to use low memory mode while loading data (Set to False if you have enough RAM and want faster loading)

    path_annot = '../additional_datasets/danrer_cdna_protein_coding_ensembl110.fon1.json' # Path to ensmbl 110 protein coding annotation

    rep1_path, rep2_path = '../m6A_basecaller_outputs/WT MZT/per_read_WT_6hpf_Rep1.tsv','../m6A_basecaller_outputs/WT MZT/per_read_WT_6hpf_Rep3.tsv' # Rep1 and 2 of desired dataset and timepoint (Provide Absolute paths if possible)
    #sarah added name of sample
    sample = rep1_path.split("per_read_")[-1].split("_Rep")[0]
    
    ####change name to analysis if you wish####
    fig_path =  f'../plots_and_outputs/isoform_script_plots/regeneratedplots_{today}/withcoverage' # add timepoint!!in name Path to save figures (Can create folder if doesnt exist)
    
    # Isoform/s to plot (String for 1 isoform, list for multiple isoforms)
    isoform_to_plot = ['ENSDART00000059013','ENSDART00000105532']

    #table to get some sample isoforms in GraphsFromHariIsoformTables.py script last cell

    plot_pa_tail = True # Whether to plot the polyA tail length
    sort_by_tail = True # Keep False unless you want sorted by pA length
    
    m6aposcolor = 'red' # Color for m6A site markers
    m6a_read_color = 'dimgrey' # Color for reads with m6A
    nonm6a_read_color = 'gainsboro' # Color for reads without m6A
    utr5splice_color = 'blue' # Color for 5'UTR splice sites
    cdssplice_color = 'green' # Color for CDS splice sites
    utr3splice_color = 'purple' # Color for 3'UTR splice sites
    start_codon_color = 'brown' # Color for start codon
    stop_codon_color = 'magenta' # Color for stop codon
    max_reads_to_plot = None # Maximum number of reads to plot per isoform (plots the longest reads if there are more than this number);(Can be set to 0 or None for displaying all reads)

    apply_coverage_filter = True # Whether to remove reads that dont cover all m6A sites
    


    acf = str(apply_coverage_filter)
    print(f"\n\nThe current settings are:")
    print(f"Low memory mode: {'Enabled' if low_memory else 'Disabled'}")
    print(f"Path to annotation: {path_annot}")
    print(f"Replicate 1 path: {rep1_path}")
    print(f"Replicate 2 path: {rep2_path}")
    print(f"Figure save path: {fig_path}")
    print(f"Isoform to plot: {isoform_to_plot}")
    print(f"Plot polyA tail: {plot_pa_tail}")
    print(f"Apply coverage filter: {apply_coverage_filter}")
    print(f"Max reads to plot: {max_reads_to_plot}")
    print(f"Color settings:\n\tm6A site color: {m6aposcolor}\n\tReads with m6A color: {m6a_read_color}\n\tReads without m6A color: {nonm6a_read_color}\n\t5'UTR splice site color: {utr5splice_color}\n\tCDS splice site color: {cdssplice_color}\n\t3'UTR splice site color: {utr3splice_color}\n\tStart codon color: {start_codon_color}\n\tStop codon color: {stop_codon_color}\n\n")

    '''
        Below this line is the analysis part (No change required)
    '''
    print("Loading annotations ...")
    annots = json.load(open(path_annot))
    transcripts = {a['transcript_stable_id']: a for a in annots['features']}
    trans_df = pd.DataFrame.from_dict(transcripts,orient='index')

    print("Loading and processing read data ...")
    prdf, prdf_rep1, prdf_rep2 = read_data_processor(rep1_path, rep2_path, low_memory=low_memory)
    print("\t Done loading ...")
    prdf = prdf[prdf.assignment_type.str.contains('unique')][['read_id','isoform_id','num_m6a_sites','pos_m6A_sites','read_length','start_aln','end_aln','tailfindr']]
    print("\t Done filtering uniquely mapped reads ...")
    prdf.fillna({'pos_m6A_sites':''}, inplace=True)
    prdf['pos_m6A_sites'] = prdf['pos_m6A_sites'].apply(lambda x: ast.literal_eval('['+str(x)+']'))
    print("\t Done processing m6A site positions ...")
    prdf.dropna(inplace=True)
    prdf = prdf.groupby('isoform_id',as_index=False).agg(list)
    print("\t Done grouping by isoform ...")    
    prdf = prdf.merge(trans_df, left_on='isoform_id',right_on='transcript_stable_id',how='inner')
    print("\t Done merging with annotation ...")

    
    if apply_coverage_filter:
        print("Applying coverage filter ...")
        prdf[['pos_m6A_sites','num_m6a_sites','read_length','start_aln','end_aln','tailfindr']] = prdf.apply(partial(is_captured,appended=True),axis=1,result_type = 'expand')
    else:
        print("Skipping coverage filter ...")

    if not os.path.exists(fig_path):
        os.makedirs(fig_path)

    ############    
    print("Plotting ...")
    if isinstance(isoform_to_plot, list):
        for iso in isoform_to_plot:
            fig,axbig, figtail, axtail = read_plotter(iso, prdf, plot_pa_tail, m6aposcolor, m6a_read_color, nonm6a_read_color,
                                utr5splice_color, cdssplice_color, utr3splice_color, start_codon_color,
                                stop_codon_color, max_reads_to_plot)
            fig.savefig(f'{fig_path}/Read_m6A_distribution_{sample}_{iso}_{"with_pAtail" if plot_pa_tail else "read_only"}{"sorted" if sort_by_tail else ""}_acf{acf}_{today}.svg',
                        bbox_inches='tight')
            if plot_pa_tail == True:            
                figtail.savefig(f'{fig_path}/polyAboxplot_{sample}_{iso}_{"with_pAtail" if plot_pa_tail else "read_only"}_acf{acf}_{today}.svg',
                        bbox_inches='tight')
            
            print(f"Plotted isoform {iso} ...")
        print(f"All done! Check the output figures at {fig_path}/Read_m6A_distribution_[isoform]_{'with_pa_tail' if plot_pa_tail else 'read_only'}_{today}.svg")
    else:
        fig,axbig, figtail, axtail = read_plotter(isoform_to_plot, prdf, plot_pa_tail, m6aposcolor, m6a_read_color, nonm6a_read_color,
                            utr5splice_color, cdssplice_color, utr3splice_color, start_codon_color,
                            stop_codon_color, max_reads_to_plot)
        fig.savefig(f'{fig_path}/Read_m6A_distribution_{sample}_{isoform_to_plot}_{"with_pAtail" if plot_pa_tail else "read_only"}{"sorted" if sort_by_tail else ""}_acf{acf}_{today}.svg',
                    bbox_inches='tight')
        if plot_pa_tail == True:
            figtail.savefig(f'{fig_path}/polyAboxplot_{sample}_{isoform_to_plot}_{"with_pAtail" if plot_pa_tail else "read_only"}_acf{acf}_{today}.svg',
                    bbox_inches='tight')
        
        print(f"Plotted isoform {isoform_to_plot} ...")

        print(f"All done! Check the output figure at {fig_path}/Read_m6A_distribution_{sample}_{isoform_to_plot}_{'with_pAtail' if plot_pa_tail else 'read_only'}{'sorted' if sort_by_tail else ''}_acf{acf}_{today}.svg")
