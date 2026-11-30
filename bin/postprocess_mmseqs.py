# (C) 2024, Maria Schreiber, MIT license
"""
Postprocess_mmseqs.py
Convert an MMseqs2 cluster TSV into a 3-column mapping file (cluster, member, label).
The label is the gene name parsed from the representative's ID.
"""
import csv
import argparse
from pathlib import Path
import re

ID_PATTERN = re.compile(r'^.+:\d+_(?P<name>.+)_\d+_\d+_(?:sense|antisense)_\w+$')

def setup_parser():
    parser = argparse.ArgumentParser(description='Postprocessing MMseqs2 clustering for SweetSynteny')
    parser.add_argument('-i', '--input', required=True, help='MMseqs2 clusters.tsv file')
    parser.add_argument('-o', '--output', required=True, help='Path for output mapping file')
    parser.add_argument('-gof', '--gene_of_interest', required=True, help='Name of gene of interest (e.g., CrfA)')
    return parser

def ensure_output_dir(path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)

def extract_gene_name(identifier, gene_of_interest):
    """
    Return the gene name from an ID like
    NZ_CP026100.1:0_CrfA_1428029_1428165_sense_infernal.
    Falls back to the full identifier if the pattern doesn't match.
    """
    if gene_of_interest in identifier:
        return gene_of_interest
    match = ID_PATTERN.match(identifier)
    return match.group('name') if match else identifier

def process_mmseqs(input_file, output_file, gene_of_interest):
    with open(input_file, 'r') as f_in, open(output_file, 'w', newline='') as f_out:
        reader = csv.reader(f_in, delimiter='\t')
        writer = csv.writer(f_out, delimiter='\t')
        
        for row in reader:
            if not row or len(row) < 2:
                continue
            
            cluster_rep = row[0]
            member = row[1]
            
            # Generate the simplified label for the 3rd column
            label = extract_gene_name(cluster_rep, gene_of_interest)
            
            # Output: [Cluster, Member, Label]
            writer.writerow([cluster_rep, member, label])

def main():
    parser = setup_parser()
    args = parser.parse_args()

    ensure_output_dir(args.output)
    process_mmseqs(args.input, args.output, args.gene_of_interest)

if __name__ == '__main__':
    main()
