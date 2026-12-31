#!/usr/bin/env python3
"""Build Cyclops nutrient transcript annotation and complete three-contrast DGE master.
Run from 3. functional_families: python 05_build_cyclops_nutrient_master.py
Requires pandas. Does not rerun DGE or BLAST.
"""
from pathlib import Path
import argparse
import re
import pandas as pd

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--dge-dir', type=Path, default=HERE.parent / '2. BLASTP_results')
a = ap.parse_args()
SOURCE = HERE / '1. Cyclops_nutrient_master_functional_annotation.csv'
FAMILY = HERE / '3. Cyclops_nutrient_transcript_family_master.csv'
OUT_A = HERE / '05_Cyclops_Nutrient_Unique_Transcript_Annotation_Master.csv'
OUT_D = HERE / '06_Cyclops_Nutrient_Complete_DGE_Master.csv'
OUT_Q = HERE / '07_Cyclops_Nutrient_Master_QC.txt'
DGE = [
 ('16to1_vs_Control', '1. cyclops_16to1_vs_Control_results.csv'),
 ('64to1_vs_Control', '2. cyclops_64to1_vs_Control_results.csv'),
 ('High_P_vs_Low_P', '3. Cyclops_High_P_vs_Low_P_results.csv'),
]

def load(path):
    if not path.is_file(): raise FileNotFoundError(f'Missing input: {path}')
    return pd.read_csv(path, sep='\t' if path.suffix.lower()=='.tsv' else ',', low_memory=False)

def col(df, choices, required=False):
    mapping = {str(c).strip().lower():c for c in df.columns}
    for c in choices:
        if c.lower() in mapping: return mapping[c.lower()]
    if required: raise ValueError(f'No column among {choices}. Found: {list(df.columns)}')
    return None

def uniq(s):
    return '; '.join(sorted({str(x).strip() for x in s.dropna() if str(x).strip() and str(x).strip().lower() not in ('nan','none')}))

def extract_symbol(x):
    m = re.search(r'\bGN=([^\s;]+)', str(x))
    return m.group(1) if m else pd.NA

ann = load(SOURCE)
idcol = col(ann,['gene_id','transcript_id','transcript','target_id','query_transcript_id'], True)
ann = ann.rename(columns={idcol:'transcript_id'}).dropna(subset=['transcript_id']).copy()
ann.transcript_id = ann.transcript_id.astype(str).str.strip()
if not len(ann): raise ValueError('Annotation input is empty')

sym = col(ann,['swissprot_uniprot_gene_name','swissprot_gene_name','uniprot_gene_name','gene_symbol','gene_name','copepoda_uniprot_gene_name'])
name = col(ann,['swissprot_protein_name','selected_protein_name','preferred_description','protein_name','copepoda_protein_name','swissprot_description'])
desc = col(ann,['swissprot_description','preferred_description','description'])
prot = col(ann,['protein_id','query_id','qseqid','query'])
swiss = col(ann,['swissprot_sseqid','swissprot_uniprot_accession','swissprot_id','swissprot_accession'])
cope = col(ann,['copepoda_sseqid','copepoda_uniprot_accession','copepoda_id','copepoda_accession'])
evalue = col(ann,['swissprot_evalue','evalue','best_evalue'])
bits = col(ann,['swissprot_bitscore','bitscore','best_bitscore'])
ann['_symbol'] = ann[sym].astype('string').str.strip().replace('',pd.NA) if sym else pd.Series(pd.NA,index=ann.index,dtype='string')
if desc: ann['_symbol'] = ann['_symbol'].fillna(ann[desc].map(extract_symbol))
for target, src in [('_name',name),('_protein',prot),('_swiss',swiss),('_cope',cope)]:
    ann[target] = ann[src] if src else pd.NA
ann['_eval'] = pd.to_numeric(ann[evalue],errors='coerce') if evalue else float('nan')
ann['_bits'] = pd.to_numeric(ann[bits],errors='coerce') if bits else float('nan')
ann['_has_symbol'] = ann['_symbol'].notna().astype(int)
ann['_has_name'] = ann['_name'].notna().astype(int)
ann = ann.sort_values(['transcript_id','_has_symbol','_has_name','_eval','_bits'],ascending=[True,False,False,True,False],na_position='last',kind='stable')
rep = ann.drop_duplicates('transcript_id')
summary = ann.groupby('transcript_id',sort=False).agg(
    annotation_rows=('transcript_id','size'),
    predicted_protein_count=('_protein',lambda s:s.dropna().nunique()),
    candidate_symbol_count=('_symbol',lambda s:s.dropna().nunique()),
    all_candidate_gene_symbols=('_symbol',uniq),
    all_candidate_protein_names=('_name',uniq),
).reset_index()
selected = rep[['transcript_id','_symbol','_name','_protein','_swiss','_cope']].rename(columns={
 '_symbol':'candidate_gene_symbol','_name':'representative_protein_name',
 '_protein':'representative_protein_id','_swiss':'representative_swissprot_id',
 '_cope':'representative_copepoda_id'})
master = summary.merge(selected,on='transcript_id',validate='one_to_one')
master['gene_symbol_conflict'] = master.candidate_symbol_count.gt(1)
master.loc[master.gene_symbol_conflict,'candidate_gene_symbol'] = pd.NA
master['gene_symbol_status'] = 'No candidate symbol'
master.loc[master.candidate_symbol_count.eq(1),'gene_symbol_status'] = 'Single homolog-based candidate'
master.loc[master.gene_symbol_conflict,'gene_symbol_status'] = 'Conflicting candidate symbols'
master['putative_assembly_group'] = master.transcript_id.str.extract(r'_g(\d+)_i\d+$')[0].map(lambda x:'g'+x if pd.notna(x) else pd.NA)

fam = load(FAMILY)
fid = col(fam,['gene_id','transcript_id'],True)
fam = fam.rename(columns={fid:'transcript_id'}).dropna(subset=['transcript_id']).copy()
fam.transcript_id = fam.transcript_id.astype(str).str.strip()
fields = [c for c in ['functional_families','family_count','proteins_with_families','protein_count','family_classification'] if c in fam]
if fam.transcript_id.duplicated().any():
    agg = {}
    for f in fields:
        if f in ['functional_families','family_classification']: agg[f] = uniq
        else:
            fam[f] = pd.to_numeric(fam[f],errors='coerce')
            agg[f] = 'max'
    fam = fam.groupby('transcript_id',as_index=False).agg(agg) if agg else fam[['transcript_id']].drop_duplicates()
master = master.merge(fam[['transcript_id']+fields],how='outer',on='transcript_id',validate='one_to_one')
master = master.sort_values('transcript_id').reset_index(drop=True)
master.insert(0,'gene_id',master.transcript_id)
master.to_csv(OUT_A,index=False)

report = ['Cyclops nutrient master integration',f'Annotation: {SOURCE}',f'Functional families: {FAMILY}',
 f'Unique annotation/family IDs: {master.transcript_id.nunique():,}',
 f'Conflicting candidate symbols: {int(master.gene_symbol_conflict.fillna(False).sum()):,}',
 'Gene symbols are candidate homolog labels, not verified Cyclops gene identities.',
 'Predicted proteins are not counted as independent DGE units.']
all_dge = []
for contrast, filename in DGE:
    path = a.dge_dir.expanduser()/filename
    df = load(path)
    ident = col(df,['gene_id','gene id','transcript_id','Geneid','Unnamed: 0'],True)
    df = df.rename(columns={ident:'transcript_id'})
    missing = [c for c in ['log2FoldChange','pvalue','padj'] if c not in df]
    if missing: raise ValueError(f'{filename}: missing {missing}; found {list(df.columns)}')
    if df.transcript_id.isna().any(): raise ValueError(f'{filename}: missing transcript IDs')
    df.transcript_id = df.transcript_id.astype(str).str.strip()
    if df.transcript_id.duplicated().any(): raise ValueError(f'{filename}: duplicated transcript IDs; inspect before merging')
    for c in ['log2FoldChange','pvalue','padj']: df[c] = pd.to_numeric(df[c],errors='coerce')
    df['contrast'] = contrast
    # Retain original classifications separately; calculate standardized FDR status.
    if 'regulation' in df.columns:
        df = df.rename(columns={'regulation': 'original_regulation'})
    if 'significant' in df.columns:
        df = df.rename(columns={'significant': 'original_significant'})
    df['regulation'] = 'Not significant'
    df.loc[df.padj.isna(),'regulation'] = 'FDR unavailable'
    df.loc[df.padj.lt(.05)&df.log2FoldChange.gt(0),'regulation'] = 'Upregulated'
    df.loc[df.padj.lt(.05)&df.log2FoldChange.lt(0),'regulation'] = 'Downregulated'
    df.loc[df.padj.lt(.05)&df.log2FoldChange.eq(0),'regulation'] = 'Significant, zero LFC'
    # Prevent existing annotations or regulation columns from overriding source DGE statistics.
    merge = df.merge(master,on='transcript_id',how='left',validate='many_to_one',indicator=True)
    unmatched = int(merge['_merge'].eq('left_only').sum())
    merge = merge.drop(columns='_merge')
    all_dge.append(merge)
    report.extend(['',f'Contrast: {contrast}',f'DGE file: {path}',f'DGE rows: {len(df):,}',
       f'Significant padj < 0.05: {int(df.padj.lt(.05).sum()):,}',
       f'Upregulated: {int(df.regulation.eq("Upregulated").sum()):,}',
       f'Downregulated: {int(df.regulation.eq("Downregulated").sum()):,}',
       f'Missing padj: {int(df.padj.isna().sum()):,}',
       f'DGE IDs without annotation/family match: {unmatched:,}'])
combined = pd.concat(all_dge,ignore_index=True)
combined.to_csv(OUT_D,index=False)
report += ['',f'Total transcript-contrast rows: {len(combined):,}',
 f'Unique DGE IDs: {combined.transcript_id.nunique():,}',
 f'Annotation output: {OUT_A.name}',f'DGE output: {OUT_D.name}',
 'Positive log2FC directions must be checked against the original DGE model.',
 'Existing functional family regulation summary may omit the third contrast; update separately.']
OUT_Q.write_text('\n'.join(report)+'\n')
print('\n'.join(report))
