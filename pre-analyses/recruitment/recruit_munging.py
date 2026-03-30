import pandas as pd
import numpy as np
import math
import glob
import gzip
import os
import os.path as op
from collections import Counter
import openpyxl

import click

virome_count = 5922080.0
microbiome_count = 8279226.0

def get_dmnd(sag, mg):
    try1 = '/mnt/scgc/simon/simonsproject/gss_vs/diamond'
    try2 = '/mnt/scgc/simon/simonsproject/bats248_vs/diamond/pergenome/'
    try3 = '/mnt/scgc/simon/simonsproject/gss_vs/new_sags_vs/diamond'
    
    for dd in [try1, try2, try3]:
        out = op.join(dd, '{}_vs_{}.tsv.gz'.format(sag, mg))
        if op.exists(out):
            break
        else:
            out = op.join(dd, '{}_proteins_vs_{}.tsv.gz'.format(sag, mg))
            
        if op.exists(out):
            break
        else: continue
        
    if not op.exists(out):
        print("could not find table for {} and {}".format(sag, mg))
    else:
        return out



def import_diamond_tsv(tsv, pctid=50.0, best_hit=True):
    df = pd.read_csv(tsv,
                     names="qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore".split(),
                     sep="\t")
    df = df[df['pident'] >= pctid]
    if best_hit:
        df = df.sort_values(by=['qseqid', 'length','bitscore'], ascending=False).drop_duplicates(subset='qseqid', keep='first')
    return df


def munge_diamond_outfile(dout, pctid = 50):

    df = pd.read_csv(dout,
                     names="qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore".split(),
                     sep="\t", compression = 'gzip')
    df = df[df['pident'] >= pctid].sort_values(by=['qseqid', 'length','bitscore'], ascending=False).drop_duplicates(subset='qseqid', keep='first')
    pdf = df.groupby('sseqid', as_index=False)['qseqid'].count()
    return pdf

def recruit_category(l, threshold = 20):
    if (l['hit_mg-bac'] > threshold) | (l['hit_mg-vir'] > threshold):
        if l['fr_mg-vir'] > l['fr_mg-bac']:
            return 'vir'
        else:
            return 'bac'
    else:
        if l['fr_mg-vir'] > l['fr_mg-bac']:
            return 'low_vir'
        elif l['fr_mg-vir'] < l['fr_mg-bac']:
            return 'low_bac'
        else:
            return 'low recruitment'
    
def calculate_log10(value):
    try:
        return math.log10(value)
    except:
        return math.nan

    
def get_tbls(sag, suffix):
    return op.join("/mnt/scgc/simon/simonsproject/gorg-annotations/",
                   '{sag}_functional_annotation'.format(sag=sag),
                   'Prokka',
                   '{sag}.{suffix}'.format(sag=sag, suffix=suffix))


def process_diamond_files(virus_diamond, bac_diamond, virome_read_count, microbiome_read_count):
    
    pdf = munge_diamond_outfile(virus_diamond)
    pdf.rename(columns={'qseqid':'hit_mg-vir'}, inplace=True)
    pdf['hit_mg-vir'] = [i + 1 for i in pdf['hit_mg-vir']]


    bdf = munge_diamond_outfile(bac_diamond)
    bdf.rename(columns={'qseqid':'hit_mg-bac'}, inplace=True)
    bdf['hit_mg-bac'] = [i + 1 for i in bdf['hit_mg-bac']]

    tdf = bdf[['sseqid','hit_mg-bac']].merge(pdf[['sseqid','hit_mg-vir']], how='outer').fillna(0)
    
    # adds 1 to each hit count to prevent 'inf' or 0 values for next log calculation
    tdf['fr_mg-vir'] = ((tdf['hit_mg-vir'] + 1) / virome_read_count)
    tdf['fr_mg-bac'] = ((tdf['hit_mg-bac'] + 1) / microbiome_read_count) 

    tdf['mvbr'] = (tdf['fr_mg-vir']) / (tdf['fr_mg-bac'])
    tdf['recruit_category'] = [recruit_category(l, 10) for i,l in tdf.iterrows()]
    tdf['log_mvbr'] = [calculate_log10(i) for i in tdf['mvbr']]
    
    tdf['contig'] = ["_".join(i.split("_")[:-1]) for i in tdf['sseqid']]
    tdf['orf_chron'] = [i.split("_")[-1] for i in tdf['sseqid']]
    tdf = tdf.rename(columns = {'sseqid':'orfid'})
    return tdf


def summarize_contig_recruitment(tdf, virome_read_count = virome_count, microbiome_read_count=microbiome_count):
    recruit_category_df = tdf.groupby(
                                ['contig','recruit_category'], 
                                as_index = False)['orfid'].count().sort_values(
                                by = ['contig','orfid'], 
                                ascending = False).drop_duplicates(
                                subset = ['contig'], 
                                keep = 'first')
    
    
    contighits = tdf.groupby(['contig'], as_index = False)['hit_mg-bac','hit_mg-vir'].sum()
    contighits['fr_mg-bac'] = (contighits['hit_mg-bac']+1) / microbiome_read_count
    contighits['fr_mg-vir'] = (contighits['hit_mg-vir']+1) / virome_read_count
    contighits['mvbr'] = contighits['fr_mg-vir'] / contighits['fr_mg-bac']
    contighits['log_mvbr'] = [calculate_log10(i) for i in contighits['mvbr']]
    return contighits.merge(recruit_category_df[['contig','recruit_category']])

@click.command(context_settings=dict(help_option_names=['-h', '--help']))
@click.argument('sag')
@click.argument('outdir')
def write_recruit_tables_sag(sag, outdir):
    orfout = op.join(outdir, '{}_defaut_dbs_per_orf_recruitment.csv'.format(sag))
    contigout = op.join(outdir, '{}_defaut_dbs_per_contig_recruitment.csv'.format(sag))
    if not op.exists(orfout):
        virus_diamond = get_dmnd(sag,'POV')
        bac_diamond = get_dmnd(sag, 'LineP-all')

        tdf = process_diamond_files(virus_diamond, bac_diamond, virome_count, microbiome_count)
        print('writing orf stats to {}'.format(orfout))
        tdf.to_csv(orfout, index = False)

        cdf = summarize_contig_recruitment(tdf)
        print('writing contig stats to {}'.format(contigout))
        cdf.to_csv(contigout, index = False)
    else:
        print('{} found, will not reprocess'.format(orfout))
        
if __name__ == '__main__':
    write_recruit_tables_sag()