#!/usr/bin/env python3
"""Build a Cyclops nutrient master annotation matching the Eurytemora 29-column schema.

Run inside '2. BLASTP_results'. Reads three DGE CSVs, two 13-column BLASTP
TSVs, and UniProt FASTA headers from the configured database directory.
"""
import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

DB_DIR = Path('/Users/kanishkwa/fishBase/PhD/GenomicData/uniprot_db')
DGE_FILES = [
    ('High_P_vs_Control', '1. cyclops_16to1_vs_Control_results.csv'),
    ('Low_P_vs_Control', '2. cyclops_64to1_vs_Control_results.csv'),
    ('High_P_vs_Low_P', '3. Cyclops_High_P_vs_Low_P_results.csv'),
]
BLAST_FILES = {
    'swissprot': '4. cyclops_swissprot.tsv',
    'copepoda': '5. cyclops_copepoda.tsv',
}
DGE_COLS = ['baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj', 'significant', 'regulation']
HIT_COLS = ['sseqid', 'uniprot_accession', 'protein_name', 'organism', 'uniprot_gene_name',
            'pident', 'length', 'evalue', 'bitscore']
COLUMNS = ['gene_id', 'comparison', 'protein_id'] + DGE_COLS + [
    f'{db}_{col}' for db in BLAST_FILES for col in HIT_COLS
]
OUTPUT = '7. Cyclops_nutrient_master_functional_annotation.csv'


def find_fasta(directory, kind, override=None):
    if override:
        path = Path(override).expanduser()
        if not path.is_file():
            raise FileNotFoundError(f'FASTA not found: {path}')
        return path
    if not directory.is_dir():
        raise FileNotFoundError(f'Database directory not found: {directory}')
    extensions = ('.fa', '.faa', '.fasta', '.fa.gz', '.faa.gz', '.fasta.gz')
    files = [p for p in directory.iterdir() if p.is_file() and p.name.lower().endswith(extensions)]
    if kind == 'swissprot':
        matches = [p for p in files if any(t in p.name.lower() for t in ('sprot', 'swissprot', 'swiss-prot'))]
    else:
        matches = [p for p in files if any(t in p.name.lower() for t in ('copepoda', 'copepod'))]
    if len(matches) != 1:
        raise RuntimeError(f'Expected exactly one {kind} FASTA in {directory}, found: {[p.name for p in matches]}. '
                           f'Use --{kind}-fasta to specify the correct file.')
    return matches[0]


def load_headers(path):
    open_fn = gzip.open if str(path).endswith('.gz') else open
    annotations = {}
    with open_fn(path, 'rt', encoding='utf-8', errors='replace') as handle:
        for line in handle:
            if not line.startswith('>'):
                continue
            header = line[1:].strip()
            token, _, remainder = header.partition(' ')
            accession = token.split('|')[1] if token.count('|') >= 2 else token
            name = remainder.split(' OS=')[0].strip() if remainder else ''
            organism_match = re.search(r'\bOS=(.*?)(?=\s(?:OX|GN|PE|SV)=|$)', header)
            gene_match = re.search(r'\bGN=([^\s]+)', header)
            annotations[token] = (
                accession, name,
                organism_match.group(1).strip() if organism_match else '',
                gene_match.group(1) if gene_match else ''
            )
    print(f'  FASTA headers loaded: {len(annotations):,}')
    return annotations


def load_best_blast(path, fasta_annotations):
    """BLAST outfmt: qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore stitle."""
    best = {}
    with open(path, newline='', encoding='utf-8', errors='replace') as handle:
        for line_no, fields in enumerate(csv.reader(handle, delimiter='\t'), 1):
            if not fields or fields[0].startswith('#') or fields[0].lower() == 'qseqid':
                continue
            if len(fields) != 13:
                raise ValueError(f'{path}:{line_no}: expected 13 columns; got {len(fields)}')
            query, subject, ident, length, qlen, slen, qstart, qend, sstart, send, evalue, bitscore, title = fields
            rank = (float(bitscore), -float(evalue), float(ident))
            if query not in best or rank > best[query][0]:
                fallback_accession = subject.split('|')[1] if subject.count('|') >= 2 else subject
                accession, name, organism, gene_name = fasta_annotations.get(
                    subject, (fallback_accession, '', '', ''))
                # BLAST's stitle carries the description even if a FASTA lookup misses.
                title_name = title.split(' OS=')[0].strip()
                if title_name and not name:
                    name = title_name
                if not organism:
                    m = re.search(r'\bOS=(.*?)(?=\s(?:OX|GN|PE|SV)=|$)', title)
                    organism = m.group(1).strip() if m else ''
                if not gene_name:
                    m = re.search(r'\bGN=([^\s]+)', title)
                    gene_name = m.group(1) if m else ''
                hit = dict(zip(HIT_COLS, [subject, accession, name, organism, gene_name,
                                          ident, length, evalue, bitscore]))
                best[query] = (rank, hit)
    return {q: pair[1] for q, pair in best.items()}


def parent_id(query):
    return re.sub(r'\.p\d+$', '', query)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--db-dir', default=str(DB_DIR))
    parser.add_argument('--swissprot-fasta')
    parser.add_argument('--copepoda-fasta')
    args = parser.parse_args()
    directory = Path(args.db_dir).expanduser()
    hits = defaultdict(dict)
    for db, blast_filename in BLAST_FILES.items():
        override = getattr(args, f'{db}_fasta')
        annotations = {}
        if override:
            fasta = find_fasta(directory, db, override)
            print(f'\n{db} FASTA: {fasta}')
            annotations = load_headers(fasta)
        else:
            print(f'\n{db}: reading descriptions from BLASTP column 13')
        best = load_best_blast(blast_filename, annotations)
        described = sum(bool(hit['protein_name']) for hit in best.values())
        print(f'  BLAST queries: {len(best):,}; with protein descriptions: {described:,}')
        for protein_id, hit in best.items():
            hits[parent_id(protein_id)].setdefault(protein_id, {})[db] = hit

    total_rows = 0
    with open(OUTPUT, 'w', newline='') as outfile:
        writer = csv.DictWriter(outfile, fieldnames=COLUMNS)
        writer.writeheader()
        for contrast, filename in DGE_FILES:
            unique, matched = set(), set()
            with open(filename, newline='') as infile:
                reader = csv.DictReader(infile)
                if not reader.fieldnames:
                    raise ValueError(f'No header in {filename}')
                gene_col = next((col for col in ('gene_id', 'transcript_id', 'Geneid', 'index')
                                 if col in reader.fieldnames), reader.fieldnames[0])
                missing = set(DGE_COLS) - set(reader.fieldnames)
                if missing:
                    raise ValueError(f'{filename} missing DGE columns: {sorted(missing)}')
                for dge in reader:
                    gene = dge[gene_col].strip()
                    if not gene:
                        continue
                    unique.add(gene)
                    proteins = hits.get(gene, {})
                    if proteins:
                        matched.add(gene)
                    for pid in (sorted(proteins) if proteins else ['']):
                        row = {'gene_id': gene, 'comparison': contrast, 'protein_id': pid}
                        row.update({col: dge.get(col, '') for col in DGE_COLS})
                        for db in BLAST_FILES:
                            hit = proteins.get(pid, {}).get(db, {})
                            row.update({f'{db}_{col}': hit.get(col, '') for col in HIT_COLS})
                        writer.writerow(row)
                        total_rows += 1
            print(f'{contrast}: {len(unique):,} DGE IDs; {len(matched):,} with BLAST matches; '
                  f'{len(unique) - len(matched):,} without')
    print(f'\nCreated {OUTPUT}: {total_rows:,} rows, {len(COLUMNS)} columns')
    print('Note: unmatched IDs may indicate BLAST coverage gaps or incompatible transcript IDs.')

if __name__ == '__main__':
    main()
