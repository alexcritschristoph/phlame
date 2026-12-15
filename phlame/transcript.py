import gzip
import pickle
import sys
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd

from ete4 import Tree

BASE = np.array(["-", "A", "T", "C", "G"])          # classifier encodes alleles as NATCG = 0..4


class Transcript():
    '''
    Main controller for transcript classification.
    '''

    def __init__(self,
        classifier,
        tree,
        ref_fasta,
        gff,
        min_prob = 0.5
        min_abundance = 0.05):

        self.classifier = classifier
        self.tree = tree
        self.ref_fasta  = ref_fasta
        self.gff = gff
        self.min_prob = min_prob
        self.min_abundance = min_abundance

    def load_classifier(self):
        ''' load the classifier csSNP positions '''

        BASE = np.array(["-", "A", "T", "C", "G"])          # classifier encodes alleles as NATCG = 0..4

        # load the phlame classifier
        with gzip.open(self.classifier, "rb") as f:
            c = pickle.load(f)

        # get the names of clades and alleles
        names = np.array(c["clade_names"])
        alleles = c["cssnps"].astype(int)
        rows, cols = np.nonzero(alleles)

        csSNP_table = pd.DataFrame({"branch": names[cols],
                                "pos": c["cssnp_pos"][rows].astype(int),
                                "genotype_branch": BASE[alleles[rows, cols]]})

        csSNP_table = csSNP_table.sort_values(["branch", "pos"], ignore_index=True)

        return csSNP_table

    def read_genes(self):
        ### 2. Link csSNPs to their genes
        from phlame.helper_functions import genomestats, p2chrpos

        cssnp_pos = csSNP_table['pos']
        ref_fasta = self.ref_fasta
        gff_file =  self.gff_file

        ## get phlame positions -> [contig, pos] array
        starts, _, contigs = genomestats(ref_fasta)
        chrpos = p2chrpos(np.asarray(cssnp_pos), starts)
        gene_table = pd.DataFrame({'cssnp_pos': cssnp_pos,
                                'contig': contigs[chrpos[:, 0] - 1],
                                'contig_pos': chrpos[:, 1]})

        gene_table = gene_table.drop_duplicates('cssnp_pos')

        gff = pd.read_csv(gff_file, sep='\t', comment='#', header=None,
                            names=['contig', 'source', 'type', 'start', 'end',
                                    'score', 'strand', 'frame', 'attributes'])
        gff = gff[gff['type'] == 'CDS'].sort_values(['contig', 'start'])

        #adds prodigal style gene ids, note these are CDS only
        gff['gene_id'] = gff['contig'] + '_' + gff.groupby('contig').cumcount().add(1).astype(str)

        ## name genes - by locus tag, then ID, then just the prodigal style gene id if none exist
        gff['gene'] = gff['attributes'].str.extract(r'ID=([^;]+)')[0].fillna(
                        gff['attributes'].str.extract(r'locus_tag=([^;]+)')[0]).fillna(
                        gff['gene_id'] )

        # assign genes to csSNPs
        gene_table['gene'] = None
        # for each contig and its genes
        for contig, genes in gff.groupby('contig'):
            
            snp_positions = gene_table.loc[gene_table['contig'] == contig, 'contig_pos'].values
            # search for the nearest gene that this snp could be in
            gene_hit = np.searchsorted(genes['start'].values, snp_positions, side='right') - 1
            gene_hit[gene_hit < 0] = 0

            # check that the snp is actually within the gene (before its end)
            gene_hits = (snp_positions >= genes['start'].values[gene_hit]) & (snp_positions <= genes['end'].values[gene_hit])

            # label identified genes in table
            gene_table.loc[gene_table['contig'] == contig, 'gene'] = np.where(gene_hits, genes['gene'].values[gene_hit], None)

        csSNP_table = pd.merge(csSNP_table, gene_table, left_on='pos', right_on = 'cssnp_pos', how='left')

        csSNP_table

    def load_sample_data(self):
        ### 3. Load the real data for a sample
        sample_csv = Path('./phlame_out_all/rna_mix019.rna.csv')

        ## get the strains detected
        freqs = pd.read_csv(sample_csv, index_col=0).query("`Probability score` > @MIN_PROB and `Relative abundance` > @MIN_ABUNDANCE")
        freqs['group'] = freqs.index.map(clade2phylo)
        freqs = freqs[~freqs.group.isna()]


        ## load the raw data for a samplee 
        with gzip.open(sample_csv.with_suffix(".data"), "rb") as f:
                d = pickle.load(f)[0]
        sample_data = pd.concat([
                    pd.DataFrame({"branch": name, "pos": pos,
                                  "allele_reads": fwd + rev, "total_reads": fwd_tot + rev_tot})
                    for name, pos, (fwd, rev, fwd_tot, rev_tot) in zip(names, d["clade_counts_pos"], d["clade_counts"])
                ],
                ignore_index=True)

        ## filter SNPs to SNPs from identified strains
        cssnp_data = sample_data[sample_data.branch.isin(freqs.index)]

        ## merge with csSNPs table for all info in one table
        results_by_snp = pd.merge(csSNP_table[csSNP_table.branch.isin(freqs.index)], cssnp_data, how='left', on=['branch','pos'])

        ## count csSNP reads
        results_cssnp = results_by_snp[['gene', 'branch', 'allele_reads', 'total_reads']].groupby(["gene", "branch"]).aggregate(
            csSNP_allele_reads = ("allele_reads", "sum"),
            csSNP_total_reads = ("total_reads", "sum"),
            csSNP_count = ("allele_reads", "count")   
        ).reset_index()


        ## ubSNPs reads - unique branch SNPs
        # ## get unique branches associated with each strain
        strains = freqs.index
        unique_branches = get_unique_branches(strains)

        # ## get all ubSNPs for each strain
        ubsnp_data = sample_data[sample_data.branch.isin(unique_branches.unique_ancestor)]
        ubsnp_data['clade'] = ubsnp_data.branch.map(unique_branches.set_index("unique_ancestor")['clade'].to_dict())

        results_by_snp = pd.merge(csSNP_table[csSNP_table.branch.isin(unique_branches.unique_ancestor)], ubsnp_data, how='left', on=['branch','pos'])

        # ubsnp_data
        results_ubsnp = results_by_snp[['gene', 'clade', 'branch', 'allele_reads', 'total_reads']].groupby(["gene", "clade"]).aggregate(
            ubSNP_allele_reads = ("allele_reads", "sum"),
            ubSNP_total_reads = ("total_reads", "sum"),
            ubSNP_count = ("allele_reads", "count")   
        ).reset_index()

        combined_results = pd.merge(results_cssnp, results_ubsnp, left_on = ['gene', 'branch'], right_on = ['gene', 'clade'], how='outer')

        return combined_results


    def level_map(clade_file, level_file):
        """clade ID to clade labels."""

        ## read clades to genomes
        clades = defaultdict(set)
        for line in open(clade_file):
            iso, clade = line.rstrip("\n").split("\t")
            clades[clade].add(iso)

        ## read group labels to genomes
        groups = defaultdict(set)
        for line in open(level_file):
            iso, lab = line.rstrip("\n").split("\t")
            if lab != "-1":
                groups[lab].add(iso)

        ## index the clades by their exact set of genomes so lookups are direct
        clade_of_genomes = {}
        for clade, genomes in clades.items():
            clade_of_genomes[frozenset(genomes)] = clade

        ## every label must reproduce one clade's genome set exactly
        for label, genomes in groups.items():
            if frozenset(genomes) not in clade_of_genomes:
                raise ValueError(f"label {label} doesn't match a single clade")

        ## build the clade -> label mapping
        mapping = {}
        for label, genomes in groups.items():
            clade = clade_of_genomes[frozenset(genomes)]
            mapping[clade] = label
        return mapping


    def get_unique_branches(self):
        nodes_found = defaultdict(int)
        strain2ancestors = defaultdict(list)
        for strain in strains:
            strain2ancestors[strain].append(strain)
            nodes_found[strain] += 1
            for node in tree[strain].ancestors():
                if node.name != 'None':
                    nodes_found[node.name] += 1
                    strain2ancestors[strain].append(node.name)

        strain_unique_ancestors = []
        for strain in strain2ancestors:
            for ancestor in strain2ancestors[strain]:
                if nodes_found[ancestor] == 1:
                    if ancestor:
                        strain_unique_ancestors.append([strain, ancestor])

        return pd.DataFrame(strain_unique_ancestors, columns=['clade', 'unique_ancestor'])