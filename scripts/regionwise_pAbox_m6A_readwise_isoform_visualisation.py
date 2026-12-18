import numpy as np
import pandas as pd
from copy import deepcopy
import cevbio_copy as cb, json
from cevbio_copy import genome
import ast
import os
from functools import partial
from itertools import combinations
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
from multiprocessing import cpu_count, Pool
from tqdm.auto import tqdm
tqdm.pandas()
from pandarallel import pandarallel

pandarallel.initialize(progress_bar=False)

# df.apply(func)
#df.parallel_apply(func)

'''
####
NOTE: Look for __name__ == "__main__" at the bottom of the script for instructions (around line 275)
NOTE: **THIS SCRIPT IS FOR REGIONWISE GROUPINGS ONLY**
###
'''
       
# on pc have low memory true, but could be false on cluster

def bottom_whisker_finder(x):
    
    try:
        x.dropna(inplace = True)
        if len(x) == 0:
            return np.nan

        Q1, median, Q3 = np.percentile(np.asarray(x), [25, 50, 75])
        IQR = Q3 - Q1

        loval = Q1 - 1.5 * IQR
        hival = Q3 + 1.5 * IQR
    
        wiskhi = np.compress(x <= hival, x)
        wisklo = np.compress(x >= loval, x)
        actual_hival = np.max(wiskhi)
        actual_loval = np.min(wisklo)
    except Exception as e:
        print(x)
        raise e

    return actual_loval

def plot_number_counts(ax, df, x, y,order = None, hue=None,hue_order=None,offset_fraction = 0.05,width = 0.8,fontsize = 6):
    n_levels = len(df[hue].unique()) if hue else 1
    each_width = width / n_levels
    offsets = np.linspace(0, width - each_width, n_levels)
    offsets -= offsets.mean()
    current_ylim = ax.get_ylim()
    y_range = current_ylim[1] - current_ylim[0]
    yoffset = offset_fraction * y_range

    if not order:
        order = df[x].unique()
    if hue and not hue_order:
        hue_order = df[hue].unique()

    pos = [x+o for x in np.arange(len(order)) for o in offsets]

    counts = df.groupby([x,hue] if hue else x)[y].count()
    if hue:
        counts = counts.reindex(pd.MultiIndex.from_product([order,hue_order]))
    else:
        counts = counts.reindex(order)
    medians = df.groupby([x,hue] if hue else [x])[y].apply(bottom_whisker_finder)
    if hue:
        medians = medians.reindex(pd.MultiIndex.from_product([order,hue_order]))
    else:
        medians = medians.reindex(order)
    print(counts,pos , medians)
    for p,n,m in zip(pos,counts,medians):
        if not np.isnan(m):
            ax.annotate('N={:.0f}'.format(n), xy=(p, (m + current_ylim[0] - yoffset)/2), xycoords='data', ha='center', va='top', fontsize=fontsize)#'bottom')


 
    ax.set_ylim(current_ylim[0] - yoffset, current_ylim[1])    
    return df.groupby([x,hue] if hue else [x])[y].count().reset_index(name='count')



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
    

def region_mapper_pr(x):
    rbool = [False]*3
    ref = ['UTR5','UTR3','CDS']

    if x.num_m6a_sites == 0:
        return 'm6A-'
    try:
        for p in x.pos_m6A_sites:
            for i in x['utr5_exons']:
                if (p > i[0]) and (p < i[1]):
                    rbool[0] = True #region + 'UTR5'
                    break
            for i in x['utr3_exons']:
                if (p > i[0]) and (p < i[1]):
                    rbool[1] = True  #f'{region if len(region) > 0 else region+" &"} UTR3'
                    break
            for i in x['cds_exons']:
                if (p > i[0]) and (p < i[1]):
                    rbool[2] = True #f'{region if len(region) > 0 else region+" &"} CDS'
                    break

        if any(rbool):
            return ' & '.join([ref[i] for i in range(3) if rbool[i]])
    except Exception as e:
        print(f"Error in x.pos_m6A_sites:{x.pos_m6A_sites} \n {e}")
        raise e
    
    return 'None' #'m6A-'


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
            r['utr3_exons_on_transcript'],r['region']]



def read_plotter(iso,prdf,plot_pa_tail = False, m6aposcolor = 'red', m6a_read_color = 'silver', nonm6a_read_color = 'gainsboro',
                utr5splice_color = 'blue', cdssplice_color = 'green', utr3splice_color = 'purple', start_codon_color = 'brown',
                 stop_codon_color = 'magenta',max_reads_to_plot = 2000,regions_to_select = ['m6A-','UTR3 & CDS', 'UTR3', 'CDS']): #originally m6a_read_color = 'dimgrey', nonm6a_read_color = 'gainsboro'
    

    region_color_dict = {'m6A-': sns.color_palette("Paired")[1],
                        'UTR3 & CDS': sns.color_palette("Paired")[-1],
                        'UTR3': sns.color_palette("Set2")[1],
                        'CDS': sns.color_palette("Set2")[0]}

    temp = prdf[prdf['isoform_id'] == iso]


    #display(temp.head(3))
    example = pd.DataFrame()
    #print(temp[['isoform_id','pos_m6A_sites','tailfindr']])
    temp = temp.explode(['start_aln','end_aln','num_m6a_sites','pos_m6A_sites','read_length','tailfindr'])

    print(f"Number of NaNs = {temp['pos_m6A_sites'].isna().sum()}")

    temp.dropna(inplace=True)

    print(temp.head(30))
    if temp.shape[0] == 0:
        print(f"No reads found for isoform {iso}")
        return [None]*4

    temp['region'] = temp.apply(region_mapper_pr, axis=1)
    #temp.dropna(subset=['region'],inplace=True)
    temp = temp[temp['region'] != 'None']
    example[['isoform','pos','sequence_length','read_start','read_end','tailfindr','utr5_exons_on_transcript','cds_exons_on_transcript','utr3_exons_on_transcript','region']] = temp.apply(read_grapher,axis=1,result_type = 'expand').reset_index(drop=True)
    #print(example['region'].value_counts())
    if not plot_pa_tail:
        example.drop(columns=['tailfindr'], inplace=True)
    
    example.dropna(inplace=True)

    example['has_m6a'] = example['pos'].apply(lambda x:  len(x)>0 )
    #display(example.head(3))
    max_len = example['sequence_length'].max()  # longest sequence
    if plot_pa_tail:
        max_tail = example['tailfindr'].max()  # longest tail
    example['read_length'] = example['read_end'] - example['read_start']
    example = example[example['region'].isin(regions_to_select)]
    example['region'] = pd.Categorical(example['region'].tolist(), categories=regions_to_select, ordered=True)

    if sort_by_tail == True:
        example.sort_values(by=['region','tailfindr'],inplace=True)#,ascending=False)

    else:
        example.sort_values(by=['region','read_length'],inplace=True)#,ascending=False)

        
    example.reset_index(inplace=True, drop=True)



    
    #example['pair1_present'] = example.apply(lambda x: x['pair'][0] in x['pos'],axis=1)

    #example.sort_values(by='pair1_present',inplace=True,ascending=False)

    if max_reads_to_plot is None or max_reads_to_plot <= 0:
        max_reads_to_plot = example.shape[0]

    markersize = 3 if example.shape[0] < 1000 else 1
    linewidth = 3 if example.shape[0] < 1000 else 1

    fig, axbig = plt.subplots(1,1,figsize=(10, 15)) ### figure size original 10, 30
    label_m6A = True
    label_region = {reg:True for reg in regions_to_select}
    '''
        print(list(example.columns))
        print(example.head())
        print(example.tail())
        print(example.describe())
    '''
    print(f"Total reads for isoform {iso}: {example.shape[0]}. Plotting the longest {max_reads_to_plot} reads." if example.shape[0] > max_reads_to_plot else f"Total reads for isoform {iso}: {example.shape[0]}. Plotting all reads.")

    length_cutoff = example['sequence_length'].sort_values(ascending=False).iloc[max_reads_to_plot-1] if example.shape[0] > max_reads_to_plot else 0
    
    plot_df = example[example['sequence_length'] >= length_cutoff].reset_index(drop=True)
    plot_df = plot_df[plot_df['region'].isin(regions_to_select)].reset_index(drop=True)

    if plot_df.shape[0] == 0:
        print(f"No reads to plot for isoform {iso} after applying length cutoff and region filter.")
        return [None]*4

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

        linecolorbyregion = region_color_dict[row['region']]

        axbig.hlines(y, row['read_start'], row['read_end'],
                    color=linecolorbyregion,
                    linewidth=linewidth,
                    label = row['region'] if label_region[row['region']] else '',
                    zorder=-1) #y,offset, max_len, color='gainsboro', linewidth=2,zorder=-1)
        label_region[row['region']] = False
        if plot_pa_tail:
            axbig.hlines(y, row['read_end'], row['read_end'] + row['tailfindr'],
                         color='purple',
                         linewidth=linewidth,
                         zorder=-1)
            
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
    
    region_order = [reg for reg in regions_to_select[::-1] if reg in example['region'].tolist()]

    if plot_pa_tail == True:
        figtail, axtail =  plt.subplots(1,1,figsize=(7, 7))
        sns.boxplot(
            x="region",
            y="tailfindr",
            data=example,
            ax=axtail,
            showfliers=False,
            order = region_order,
            color="gold",
            #hue = 'region',
            #palette = region_color_dict,
            boxprops=dict(edgecolor="black", linewidth=2),
            whiskerprops=dict(color="black", linewidth=2),
            capprops=dict(color="black", linewidth=2),
            medianprops=dict(color="black", linewidth=2)
        )
        
        axtail.set_ylabel("Tail Length by m6A Status")
        axtail.set_title(f'{f"Top {max_reads_to_plot}" if max_reads_to_plot else ""} Reads of isoform {iso} with {len(example[example.has_m6a])} reads having m6A and {len(example[~example.has_m6a])} reads without m6A, polyA tail length')
        # Define comparison pairs
        pairs = list(combinations(example['region'].unique(), 2))
        
        # Add Mann-Whitney test with stars
        if len(region_order) < 2:
            print(f"Not enough regions to compare for isoform {iso}")
        else:
            annotator = Annotator(
                axtail,
                pairs,
                data=example,
                x="region",
                y="tailfindr",
                order = region_order,
            )
            
            annotator.configure(
                test='Mann-Whitney',
                text_format='star',   # shows *, **, ***, ****
                loc='inside',
                verbose=1
            )
            
            annotator.apply_and_annotate()

        axtail.set_xlabel("Region")

        print(example['region'].value_counts())

        counts_df = plot_number_counts(ax=axtail, df=example,x='region',y='tailfindr',order=region_order,fontsize=8)

        #print(counts_df)


    else:
         figtail ="blah"
         axtail ="placeholder"
    

    return fig,axbig, figtail, axtail





#################### Here is where you put in your input paths and ids !!!! :D ###################################

if __name__ == "__main__":

    print(f"\n\nWARNING: If you are running this script make sure to change the paths in the read_data_processor function to the correct paths for your data. The current paths are placeholders and may not work for your specific dataset.")

    '''
        Below are the variables/paths/names to be changed as per need and compatibility

    '''
    low_memory = False # Whether to use low memory mode while loading data (Set to False if you have enough RAM and want faster loading)

    path_annot = '../additional_datasets/danrer_cdna_protein_coding_ensembl110.fon1.json' # Path to ensmbl 110 protein coding annotation

    #rep1_path, rep2_path = '../m6A_basecaller_outputs/WT MZT/per_read_WT_6hpf_Rep1.tsv','../m6A_basecaller_outputs/WT MZT/per_read_WT_6hpf_Rep3.tsv' # Rep1 and 2 of desired dataset and timepoint (Provide Absolute paths if possible)
    #sarah added name of sample
    
    ####change name to analysis if you wish####
    fig_path = f'../plots_and_outputs/regionwise_isoform_script_plots/new_regionwise_regeneratedplots_{today}/withoutcoverage' # add timepoint!!in name Path to save figures (Can create folder if doesnt exist)
    
    # Isoform/s to plot (String for 1 isoform, list for multiple isoforms)
    isoform_to_plot = ['ENSDART00000128433','ENSDART00000006173']#'ENSDART00000073635, ENSDART00000150148, ENSDART00000137187, ENSDART00000146368, ENSDART00000126273, ENSDART00000022170, ENSDART00000153074, ENSDART00000054867, ENSDART00000129393, ENSDART00000160387, ENSDART00000173209, ENSDART00000058958, ENSDART00000134725, ENSDART00000027718, ENSDART00000156579, ENSDART00000081561, ENSDART00000025171, ENSDART00000045659, ENSDART00000063779, ENSDART00000104703, ENSDART00000125611, ENSDART00000061299, ENSDART00000168589, ENSDART00000053240, ENSDART00000147210, ENSDART00000110224, ENSDART00000038495, ENSDART00000064032, ENSDART00000040443, ENSDART00000159419, ENSDART00000087568, ENSDART00000053187, ENSDART00000010647, ENSDART00000181700, ENSDART00000041627, ENSDART00000019743, ENSDART00000042060, ENSDART00000040926, ENSDART00000158462, ENSDART00000165656, ENSDART00000162175, ENSDART00000020344, ENSDART00000056767, ENSDART00000062143, ENSDART00000149471, ENSDART00000040427, ENSDART00000029930, ENSDART00000006173, ENSDART00000031498, ENSDART00000161015, ENSDART00000128433, ENSDART00000143088, ENSDART00000016592'.split(', ') #'ENSDART00000105532'#'ENSDART00000038495'#'ENSDART00000168589'#['ENSDART00000105532']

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
    regions_to_select = ['m6A-','UTR3 & CDS', 'UTR3', 'CDS']#[ 'CDS','UTR3', 'UTR3 & CDS','m6A-']
    apply_coverage_filter = False # Whether to remove reads that dont cover all m6A sites
    
    timepoints = ['2hpf','6hpf'] #'2hpf',

    acf = str(apply_coverage_filter)
    print(f"\n\nThe current settings are:")
    print(f"Low memory mode: {'Enabled' if low_memory else 'Disabled'}")
    print(f"Path to annotation: {path_annot}")
    #print(f"Replicate 1 path: {rep1_path}")
    #print(f"Replicate 2 path: {rep2_path}")
    print(f"Figure save path: {fig_path}")
    print(f"Isoform to plot: {isoform_to_plot}")
    print(f"Plot polyA tail: {plot_pa_tail}")
    print(f"Apply coverage filter: {apply_coverage_filter}")
    print(f"Max reads to plot: {max_reads_to_plot}")
    print(f"Color settings:\n\tm6A site color: {m6aposcolor}\n\tReads with m6A color: {m6a_read_color}\n\tReads without m6A color: {nonm6a_read_color}\n\t5'UTR splice site color: {utr5splice_color}\n\tCDS splice site color: {cdssplice_color}\n\t3'UTR splice site color: {utr3splice_color}\n\tStart codon color: {start_codon_color}\n\tStop codon color: {stop_codon_color}\n\n")
    print(f"Regions to select: {regions_to_select}")
    '''
        Below this line is the analysis part (No change required)
    '''
    print("Loading annotations ...")
    annots = json.load(open(path_annot))
    transcripts = {a['transcript_stable_id']: a for a in annots['features']}
    trans_df = pd.DataFrame.from_dict(transcripts,orient='index')
    for tp in timepoints:
        print(f"________STARTING WITH {tp}______")
        print("Loading and processing read data ...")
        rep1_path, rep2_path = f"../m6A_basecaller_outputs/WT MZT/per_read_WT_{tp}_Rep1.tsv",f"../m6A_basecaller_outputs/WT MZT/per_read_WT_{tp}_Rep{'2' if '2' in tp else '3'}.tsv" # Rep1 and 2 of desired dataset and timepoint (Provide Absolute paths if possible)
        print(f"Replicate 1 path: {rep1_path}")
        print(f"Replicate 2 path: {rep2_path}")

        sample = rep1_path.split("per_read_")[-1].split("_Rep")[0]    
        prdf, prdf_rep1, prdf_rep2 = read_data_processor(rep1_path, rep2_path, low_memory=low_memory)
        print("\t Done loading ...")
        prdf = prdf[prdf.assignment_type.str.contains('unique')][['read_id','isoform_id','num_m6a_sites','pos_m6A_sites','read_length','start_aln','end_aln','tailfindr']]
        print("\t Done filtering uniquely mapped reads ...")
        prdf.fillna({'pos_m6A_sites':''}, inplace=True)
        prdf['pos_m6A_sites'] = prdf['pos_m6A_sites'].parallel_apply(lambda x: ast.literal_eval('['+str(x)+']'))
        print("\t Done processing m6A site positions ...")

        if plot_pa_tail:
            prdf.dropna(subset=['tailfindr'], inplace=True)
            prdf['tailfindr'] = prdf['tailfindr'].astype(float)
            print("\t Done processing polyA tail lengths ...")
        else:
            print("\t Skipping polyA tail length processing ...")

        prdf.dropna(inplace=True)
        prdf = prdf.groupby('isoform_id',as_index=False).agg(list)
        print("\t Done grouping by isoform ...")    
        prdf = prdf.merge(trans_df, left_on='isoform_id',right_on='transcript_stable_id',how='inner')
        print("\t Done merging with annotation ...")
        #prdf['region'] = prdf.apply(region_mapper_pr, axis=1)
        #prdf.dropna(subset=['region'], inplace=True)
        #prdf = prdf[prdf['region'].isin(regions_to_select)]
        #print("\t Done mapping regions ...")


        
        if apply_coverage_filter:
            print("Applying coverage filter ...")
            prdf[['pos_m6A_sites','num_m6a_sites','read_length','start_aln','end_aln','tailfindr']] = prdf.parallel_apply(partial(is_captured,appended=True),axis=1,result_type = 'expand')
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
                                    stop_codon_color, max_reads_to_plot,regions_to_select)
                
                if fig is None or figtail is None:
                    print(f"No reads to plot for isoform {iso} after applying length cutoff and region filter.")
                    continue

                fig.savefig(f'{fig_path}/Read_m6A_distribution_{sample}_{iso}_{"with_pAtail" if plot_pa_tail else "read_only"}{"sorted" if sort_by_tail else ""}_acf{acf}_{today}.svg',
                            bbox_inches='tight')
                plt.close(fig)
                if plot_pa_tail == True:            
                    figtail.savefig(f'{fig_path}/regionwise_polyAboxplot_{sample}_{iso}_{"with_pAtail" if plot_pa_tail else "read_only"}_acf{acf}_{today}.svg',
                            bbox_inches='tight')
                    plt.close(figtail)
                print(f"Plotted isoform {iso} ...")
            print(f"All done! Check the output figures at {fig_path}/regionwise_Read_m6A_distribution_[isoform]_{'with_pa_tail' if plot_pa_tail else 'read_only'}_{today}.svg")
        else:
            fig,axbig, figtail, axtail = read_plotter(isoform_to_plot, prdf, plot_pa_tail, m6aposcolor, m6a_read_color, nonm6a_read_color,
                                utr5splice_color, cdssplice_color, utr3splice_color, start_codon_color,
                                stop_codon_color, max_reads_to_plot,regions_to_select)
        
            if fig is None or figtail is None:
                print(f"No reads to plot for isoform {isoform_to_plot} after applying length cutoff and region filter.")
                continue

            fig.savefig(f'{fig_path}/Read_m6A_distribution_{sample}_{isoform_to_plot}_{"with_pAtail" if plot_pa_tail else "read_only"}{"sorted" if sort_by_tail else ""}_acf{acf}_{today}.svg',
                        bbox_inches='tight')
            plt.close(fig)
            if plot_pa_tail == True:
                figtail.savefig(f'{fig_path}/regionwise_polyAboxplot_{sample}_{isoform_to_plot}_{"with_pAtail" if plot_pa_tail else "read_only"}_acf{acf}_{today}.svg',
                        bbox_inches='tight')
                plt.close(figtail)
            print(f"Plotted isoform {isoform_to_plot} ...")

            print(f"All done! Check the output figure at {fig_path}/regionwise_Read_m6A_distribution_{sample}_{isoform_to_plot}_{'with_pAtail' if plot_pa_tail else 'read_only'}{'sorted' if sort_by_tail else ''}_acf{acf}_{today}.svg")


print("[[[[All Quiet on the Western Front]]]]")
