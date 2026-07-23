# -*- coding: utf-8 -*-

#
# Copyright (C) 2012-2021 Charles E. Vejnar
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.
#

from . import utils

def get_canonical_genes(transcripts, method='union', intersection_threshold=0.):
    """
    Works on the assumption that transcripts are sorted by gene.
    """
    if method == 'union':
        genes = {}
        for gene_stable_id, transcript_exons in transcripts:
            if gene_stable_id in genes:
                genes[gene_stable_id].extend(transcript_exons)
            else:
                genes[gene_stable_id] = transcript_exons
        canonical_genes = {}
        for gene_stable_id, exons in genes.items():
            canonical_genes[gene_stable_id] = utils.get_intervals_union(exons)
    elif method == 'intersection':
        print('Warning: This does work only with non-genomic coordinates')
        coverage_genes = {}
        for gene_stable_id, transcript_exons in transcripts:
            if gene_stable_id not in coverage_genes:
                coverage_genes[gene_stable_id] = [0] * max(utils.flatten(transcript_exons))
            for exon in transcript_exons:
                for i in range(exon[0]-1, exon[1]):
                    coverage_genes[gene_stable_id][i] += 1
        canonical_genes = {}
        for gene_stable_id, coverage in coverage_genes.items():
            thld = max(coverage) * intersection_threshold
            in_exon = False
            starts = []
            ends = []
            for i in range(len(coverage)):
                if coverage[i] >= thld and not in_exon:
                    in_exon = True
                    starts.append(i+1)
                elif coverage[i] < thld and in_exon:
                    in_exon = False
                    ends.append(i)
            if in_exon:
                ends.append(i+1)
            canonical_genes[gene_stable_id] = list(zip(starts, ends))
    return canonical_genes

def trim_intervals_start(intervals, new_start):
    # Testing if new_start is valid
    assert new_start < intervals[-1][1], "new_start not in intervals"
    # Finding where to insert new_start
    iint = 0
    while iint < len(intervals):
        s, e = intervals[iint]
        if new_start < e:
            break
        elif new_start == e:
            iint += 1
            break
        iint += 1
    return [[new_start, intervals[iint][1]]] + intervals[iint+1:]

def trim_intervals_end(intervals, new_end):
    # Testing if new_end is valid
    assert intervals[0][0] <= new_end, "new_end not in intervals"
    # Finding where to insert new_end
    iint = len(intervals) - 1
    while iint >= 0:
        s, e = intervals[iint]
        if s < new_end:
            break
        elif s == new_end:
            iint -= 1
            break
        iint -= 1
    return intervals[:iint] + [[intervals[iint][0], new_end]]

def trim_intervals(intervals, new_start, new_end):
    return trim_intervals_end(trim_intervals_start(intervals, new_start), new_end)

def trim_genomic_intervals(features, trim_start, trim_end, min_length):
    new_features = []
    for name, chrom, strand, exons in features:
        coord_mapper = CoordMapper(exons, strand)
        if coord_mapper.get_transcript_length() > min_length:
            if strand == 1 or strand == '+':
                new_start = coord_mapper.coord_transcript2genome(trim_start)
                new_end = coord_mapper.coord_transcript2genome(coord_mapper.get_transcript_length() - trim_end - 1) + 1
            else:
                new_start = coord_mapper.coord_transcript2genome(coord_mapper.get_transcript_length() - trim_end - 1)
                new_end = coord_mapper.coord_transcript2genome(trim_start) + 1
            new_features.append([name, chrom, strand, trim_intervals(exons, new_start, new_end)])
    return new_features

class CoordMapper(object):
    def __init__(self, coords_on_genome, strand, coord_system=None):
        # Coordinate system
        if coord_system is None:
            self.coord_system = 0
        else:
            self.coord_system = coord_system
        if self.coord_system == 0:
            self.is_genome_coord = self.is_genome_coord_0based
            self.get_transcript_length = self.get_transcript_length_0based
            self.coords_genome2transcript = self.coords_genome2transcript_0based
            self.coords_transcript2genome = self.coords_transcript2genome_0based
            self.coord_genome2transcript = self.coord_genome2transcript_0based
            self.coord_transcript2genome = self.coord_transcript2genome_0based
        elif self.coord_system == 1:
            self.get_transcript_length = self.get_transcript_length_1based
            self.coords_genome2transcript = self.coords_genome2transcript_1based
            self.coord_genome2transcript = self.coord_genome2transcript_1based
            self.coord_transcript2genome = self.coord_transcript2genome_1based

        # Other parameters
        if isinstance(coords_on_genome, str):
            self.coords_on_genome = []
            exons = list(map(int, coords_on_genome.split('.')))
            for i in range(0, len(exons), 2):
                self.coords_on_genome.append([exons[i], exons[i+1]])
        else:
            self.coords_on_genome = coords_on_genome
        self.strand = strand
        # Translate from genome to transcript coordinates
        self.coords_on_transcript = self.coords_genome2transcript(self.coords_on_genome, init=True)
        # Transcript length
        self.transcript_length = self.get_transcript_length()

    def is_genome_coord_0based(self, pos):
        for exon in self.coords_on_genome:
            if exon[0] <= pos < exon[1]:
                return True
        return False

    def get_transcript_length_0based(self):
        return sum([exon[1]-exon[0] for exon in self.coords_on_transcript])

    def coords_genome2transcript_0based(self, csg, init=False):
        cst = []
        if self.strand == -1 or self.strand == '-':
            csg = csg[::-1]
        # At init, chicken and egg situation (coord_genome2transcript needs coords_on_transcript); first position is 0
        if init:
            tlength = 0
        else:
            if self.strand == 1 or self.strand == '+':
                tlength = self.coord_genome2transcript_0based(csg[0][0])
            else:
                tlength = self.coord_genome2transcript_0based(csg[0][1] - 1)
        for exon in csg:
            exon_len = exon[1] - exon[0]
            cst.append([tlength, tlength+exon_len])
            tlength += exon_len
        return cst

    def coords_transcript2genome_0based(self, cst):
        csg = []
        exg_start = self.coord_transcript2genome_0based(cst[0][0])
        exg_end = self.coord_transcript2genome_0based(cst[-1][1] - 1)
        if self.strand == -1 or self.strand == '-':
            tmp = exg_start
            exg_start = exg_end
            exg_end = tmp
        for exon in self.coords_on_genome:
            if exg_end >= exon[0] and exg_start < exon[1]:
                csg.append([exon[0], exon[1]])
        csg[0][0] = exg_start
        csg[-1][1] = exg_end + 1
        return csg

    def coord_genome2transcript_0based(self, pos):
        exon_i = 0
        exon_pos = -1
        while exon_pos == -1:
            if pos >= self.coords_on_genome[exon_i][0] and pos < self.coords_on_genome[exon_i][1]:
                exon_pos = exon_i
            exon_i += 1
        if self.strand == 1 or self.strand == '+':
            return self.coords_on_transcript[exon_pos][0] + (pos - self.coords_on_genome[exon_pos][0])
        elif self.strand == -1 or self.strand == '-':
            return self.coords_on_transcript[(exon_pos + 1) * -1][1] - 1 - (pos - self.coords_on_genome[exon_pos][0])

    def coord_transcript2genome_0based(self, pos):
        exon_i = 0
        exon_pos = -1
        while exon_pos == -1:
            if pos >= self.coords_on_transcript[exon_i][0] and pos < self.coords_on_transcript[exon_i][1]:
                exon_pos = exon_i
            exon_i += 1
        if self.strand == 1 or self.strand == '+':
            return self.coords_on_genome[exon_pos][0] + (pos - self.coords_on_transcript[exon_pos][0])
        elif self.strand == -1 or self.strand == '-':
            return self.coords_on_genome[(exon_pos + 1) * -1][1] - 1 - (pos - self.coords_on_transcript[exon_pos][0])

    def get_transcript_length_1based(self):
        return sum([exon[1]-exon[0]+1 for exon in self.coords_on_transcript])

    def coords_genome2transcript_1based(self, csg, init=False):
        cst = []
        # At init, chicken and egg situation (coord_genome2transcript needs coords_on_transcript); first position is 1
        if init:
            tlength = 1
        else:
            if self.strand == 1 or self.strand == '+':
                tlength = self.coord_genome2transcript_0based(csg[0][0])
            else:
                tlength = self.coord_genome2transcript_0based(csg[0][1])
        for exon in csg:
            exon_len = exon[1] - exon[0] + 1
            cst.append([tlength, tlength+exon_len-1])
            tlength += exon_len
        return cst

    def coord_genome2transcript_1based(self, pos):
        exon_pos = -1
        exon_i = 0
        while exon_pos == -1:
            if pos >= self.coords_on_genome[exon_i][0] and pos <= self.coords_on_genome[exon_i][1]:
                exon_pos = exon_i
            exon_i += 1
        if self.strand == 1 or self.strand == '+':
            return self.coords_on_transcript[exon_pos][0] + (pos - self.coords_on_genome[exon_pos][0])
        elif self.strand == -1 or self.strand == '-':
            return self.coords_on_transcript[exon_pos][1] - (pos - self.coords_on_genome[exon_pos][0])

    def coord_transcript2genome_1based(self, pos):
        exon_pos = -1
        exon_i = 0
        while exon_pos == -1:
            if pos <= self.coords_on_transcript[exon_i][1]:
                exon_pos = exon_i
            exon_i += 1
        if self.strand == 1 or self.strand == '+':
            return self.coords_on_genome[exon_pos][0] + (pos - self.coords_on_transcript[exon_pos][0])
        elif self.strand == -1 or self.strand == '-':
            return self.coords_on_genome[exon_pos][1] - (pos - self.coords_on_transcript[exon_pos][0])
