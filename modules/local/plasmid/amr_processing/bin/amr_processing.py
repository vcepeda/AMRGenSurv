#!/usr/bin/env python3

import argparse
import csv
import sys


OUT_HEADER = ['sample_id', 'id', 'contig_id', 'strand',
                'amr_gene', 'subtype', 'class', 'subclass',
                'start', 'end',
                'ref_identity', 'contig_coverage',]



def read_fasta_contigs(path):
    """
    Return [{contig_id: (contig_length, contig_coverage)}] from the plasmid/chromosome FASTA headers.
    """
    contigs = {}
    with open(path) as fasta:
        for line in fasta:
            if not line.startswith('>'):
                continue
            header = line[1:].strip()
            # NRZ-84964_00002 len=362356 cov=134.0 ... -> NRZ-84964_00002
            parts = header.split(" ")
            contig_id = parts[0].split("_")[-1]  # NRZ-84964_00002 -> 00002
            contig_number = int(contig_id)
            coverage = parts[2].split("=")[1] if "=" in parts[2] else None
            length = parts[1].split("=")[1] if "=" in parts[1] else None
            contigs[contig_number] = (length, coverage)
        return contigs



def process_amr_data(fasta, amr, output, sample_id, id, contigs, subclasses):

    with open(fasta, newline='') as fasta_infile, open(amr, newline='') as amr_infile, open(output, 'w', newline='') as amr_outfile:
            reader = csv.DictReader(amr_infile, delimiter='\t')
            writer = csv.DictWriter(amr_outfile, fieldnames=OUT_HEADER, delimiter='\t')
            writer.writeheader()  # always, even without any AMR genes on that plasmid
    
            for row in reader:
                # keep only real AMR genes (no stress, metal, heat)
                if row['Type'] != 'AMR' or row['Subtype'] != 'AMR':
                    continue
                # skip AMR genes that are not in the requested subclasses (if any)
                if subclasses and row['Subclass'].lower() not in subclasses:
                    continue
                # gnl|Bactopia|NRZ-89179_2
                raw = row['Contig id'].split('|')[-1]
                # GenSurv+ fix (PIPELINE_DESIGN.md Phase 5): rsplit on the
                # LAST underscore only, not split() -- sample ids containing
                # their own underscore (e.g. "Tue_24_51") made the plain
                # split('_') unpack more than 2 values and crash every AMR
                # task for those samples (not caught in Phase 3b's own test
                # batch, which happened to have no underscored sample ids).
                name, number = raw.rsplit('_', 1)
                if name != sample_id:
                    sys.exit(f"Sample mismatch: {name} in AMR file, {sample_id} expected")
                if int(number) not in contigs:
                    continue
                length, coverage = contigs[int(number)]
                end = int(row['Stop'])
                if length is not None and end > int(length):
                    sys.exit(f"AMR gene end {end} exceeds contig length {length} on {raw}: "
                             f"contig numbering probably differs between assembly and annotation")
                
                writer.writerow({
                    'sample_id': sample_id, 'id': id,
                    'contig_id': number, 'strand': row['Strand'],
                    'amr_gene': row['Element symbol'], 'subtype': row['Subtype'],
                    'class': row['Class'], 'subclass': row['Subclass'],
                    'start': int(row['Start']), 'end': end,
                    'ref_identity': float(row['% Identity to reference'])/100.0, 
                    'contig_coverage': coverage,
                })


def main():
    parser = argparse.ArgumentParser(description='Select AMR genes on the contigs of one plasmid.')
    parser.add_argument('--fasta', required=True)
    parser.add_argument('--amr', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--plasmid', required=False)
    parser.add_argument('--subclasses', required=False, 
                        help='Comma-separated list of AMR subclasses to keep (e.g. "Carbapenem,Cephalosporin"). If not provided, all AMR subclasses are kept.')
    arguments = parser.parse_args()

    contigs = read_fasta_contigs(arguments.fasta)
    fasta = arguments.fasta
    amr = arguments.amr
    output = arguments.output
    sample_id = arguments.sample
    plasmid_id = arguments.plasmid
    id = plasmid_id if plasmid_id else 'chromosome'

    subclasses = None
    if arguments.subclasses and arguments.subclasses.strip().lower() != 'all':
        subclasses = [s.strip().lower() for s in arguments.subclasses.split(',')]
    process_amr_data(fasta, amr, output, sample_id, id, contigs, subclasses)


if __name__ == '__main__':
    main()