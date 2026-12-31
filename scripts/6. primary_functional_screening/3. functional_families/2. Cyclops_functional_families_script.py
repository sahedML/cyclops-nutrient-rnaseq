#!/usr/bin/env python3
"""Provisional protein-description functional screening for Cyclops nutrient DGE.
Run in the directory containing '1. Cyclops_nutrient_master_functional_annotation.csv'.
No extra dependencies. Classification is NOT Pfam or pathway enrichment.
"""
import csv
import re
import statistics
from collections import defaultdict
from pathlib import Path

INPUT = Path('1. Cyclops_nutrient_master_functional_annotation.csv')
OUT_MASTER = Path('3. Cyclops_nutrient_transcript_family_master.csv')
OUT_SUMMARY = Path('4. Cyclops_nutrient_family_regulation_summary.csv')
FAMILIES = {
 'Heat shock and protein folding': [r'heat.shock',r'\bhsp\d',r'chaperon',r'protein disulfide.isomerase',r'calnexin',r'calreticulin'],
 'Oxidative stress and detoxification': [r'superoxide dismutase',r'catalase',r'glutathione',r'peroxiredoxin',r'thioredoxin',r'cytochrome p450',r'detoxif',r'oxidative stress'],
 'Energy metabolism': [r'atp synthase',r'atpase subunit',r'glycolysis',r'hexokinase',r'pyruvate kinase',r'citrate synthase',r'dehydrogenase',r'respiratory chain',r'electron transport',r'cytochrome c oxidase'],
 'Protein synthesis': [r'ribosomal protein',r'translation initiation',r'translation elongation',r'aminoacyl.trna',r'ribosome biogenesis',r'trna synthetase'],
 'Protein degradation': [r'proteasom',r'ubiquitin',r'proteolysis',r'cathepsin',r'peptidase',r'protein degradation'],
 'Growth development and molting': [r'ecdys',r'molting',r'moulting',r'cuticle',r'chitin',r'developmental protein',r'juvenile hormone'],
 'Lipid metabolism': [r'fatty acid',r'lipase',r'lipid',r'phospholipase',r'acyl.coa',r'sterol',r'cholesterol',r'triacylglycerol'],
 'DNA repair and cellular signaling': [r'dna repair',r'dna damage',r'dna helicase',r'receptor kinase',r'signal transduc',r'map kinase',r'checkpoint kinase',r'cell signaling'],
 'Reproduction': [r'vitellogenin',r'oogenesis',r'ovary',r'oocyte',r'spermatogen',r'sperm',r'fertilization',r'reproductive protein'],
}
REGEX = {k:[re.compile(x,re.I) for x in v] for k,v in FAMILIES.items()}
CONTRASTS = ['High_P_vs_Control','Low_P_vs_Control','High_P_vs_Low_P']
SUMMARY_COLS = ['contrast','functional_family','unique_transcripts','upregulated','downregulated','unchanged','regulation_unavailable','median_log2FoldChange','median_up_log2FoldChange','median_down_log2FoldChange','up_abs_log2FC_ge_1','down_abs_log2FC_ge_1']

def classify(description):
 if not description or re.search(r'uncharacterized|hypothetical|unknown protein',description,re.I): return set()
 return {family for family, patterns in REGEX.items() if any(p.search(description) for p in patterns)}

def number(x):
 try: return float(x)
 except (ValueError,TypeError): return None

def median(x): return statistics.median(x) if x else ''

def main():
 if not INPUT.exists(): raise SystemExit(f'Missing input: {INPUT}')
 transcripts=set(); proteins=defaultdict(set); families_by_protein=defaultdict(set); dge={}; observed=set()
 with INPUT.open(newline='') as f:
  reader=csv.DictReader(f)
  required={'gene_id','comparison','protein_id','padj','log2FoldChange','swissprot_protein_name','copepoda_protein_name'}
  if not required.issubset(reader.fieldnames or []): raise SystemExit(f'Missing columns: {sorted(required-set(reader.fieldnames or []))}')
  for row in reader:
   gene=row['gene_id'].strip(); contrast=row['comparison'].strip(); pid=row['protein_id'].strip()
   if not gene: continue
   transcripts.add(gene); observed.add(contrast)
   key=(contrast,gene)
   if key not in dge:
    dge[key]=(number(row['log2FoldChange']),number(row['padj']))
   if pid:
    proteins[gene].add(pid)
    for db in ('swissprot','copepoda'):
     families_by_protein[pid].update(classify(row.get(db+'_protein_name','')))
 extra=observed-set(CONTRASTS)
 if extra: print('WARNING: Unexpected contrast labels:',sorted(extra))
 gene_families={}
 with OUT_MASTER.open('w',newline='') as f:
  w=csv.writer(f); w.writerow(['transcript_id','protein_count','proteins_with_families','functional_families','family_count'])
  for gene in sorted(transcripts):
   ps=proteins[gene]; fam=set().union(*(families_by_protein[p] for p in ps)) if ps else set()
   gene_families[gene]=fam
   w.writerow([gene,len(ps),sum(bool(families_by_protein[p]) for p in ps),'; '.join(sorted(fam)),len(fam)])
 with OUT_SUMMARY.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=SUMMARY_COLS);w.writeheader()
  for contrast in CONTRASTS:
   for family in FAMILIES:
    genes=[g for g,fs in gene_families.items() if family in fs]
    up=[];down=[]; all_fc=[]; unchanged=0; unavailable=0
    for gene in genes:
     fc,padj=dge.get((contrast,gene),(None,None))
     if fc is None or padj is None:
      unavailable+=1;continue
     all_fc.append(fc)
     if padj<0.05 and abs(fc)>=1 and fc>0: up.append(fc)
     elif padj<0.05 and abs(fc)>=1 and fc<0: down.append(fc)
     else: unchanged+=1
    w.writerow(dict(contrast=contrast,functional_family=family,unique_transcripts=len(genes),upregulated=len(up),downregulated=len(down),unchanged=unchanged,regulation_unavailable=unavailable,median_log2FoldChange=median(all_fc),median_up_log2FoldChange=median(up),median_down_log2FoldChange=median(down),up_abs_log2FC_ge_1=sum(x>=1 for x in up),down_abs_log2FC_ge_1=sum(x<=-1 for x in down)))
 print('Unique transcripts:',format(len(transcripts),','))
 print('Transcripts with any provisional family:',format(sum(bool(v) for v in gene_families.values()),','))
 print('Protein counts reflect BLAST-matched proteins present in the master file, not all predicted proteins.')
 print('Created:',OUT_MASTER,'and',OUT_SUMMARY)
 print('Significant: padj < 0.05 and abs(log2FoldChange) >= 1')

if __name__=='__main__': main()
