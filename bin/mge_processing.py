#!/usr/bin/env python3

import argparse
import csv

OUT_HEADER = ['sample_id', 'plasmid_id', 'contig_id', 'mge_no', 'mge_name', 
              'mge_type', 'start', 'end', 'ref_identity']


def process_mge_data(infile, outfile, sample_id, plasmid_id):

    # read the input CSV file 
    with open(infile, 'r', newline='') as infile, open(outfile, 'w', newline='') as outfile:
        lines = (line for line in infile if not line.startswith('#'))  # skip comment lines
        reader = csv.DictReader(lines, delimiter=',')
        writer = csv.DictWriter(outfile, fieldnames=OUT_HEADER, delimiter='\t')
        writer.writeheader()

        for row in reader:

            is_cn = row['type'].strip().lower() == 'composite transposon'
            # shift the start position by 1 for cn as mefinder uses 0-based indexing for cn, but 1-based indexing for other types
            start = int(row['start']) + (1 if is_cn else 0)

            # mefinder contig column:
            # NRZ-93617_00004 len=78402 cov=215.0 origname=contig_5_LN:i:78402_RC:i:1605_XC:f:1.000000 polish=racon:1 round(s); sw=dragonflye-flye/1.2.0 date=20251218 circular=Y
            contig = int(row['contig'].strip().split(" ")[0].split("_")[-1])  # contig: 4

            # write the output TSV file
            writer.writerow({
                    'sample_id': sample_id,
                    'plasmid_id': plasmid_id,
                    'contig_id': contig,
                    'mge_no': row['mge_no'],
                    'mge_name': row['name'],
                    'mge_type': row['type'],
                    'start': start,
                    'end': int(row['end']),
                    'ref_identity': row['identity']   
                })



def main():

    parser = argparse.ArgumentParser(description='Processing MGE data from MobileElementFinder.')
    parser.add_argument('--input', type=str, required=True, help='Input CSV file with MGE data.')
    parser.add_argument('--output', type=str, required=True, help='Output TSV file for processed MGE data.')
    parser.add_argument('--sample', type=str, required=True, help='Sample ID from which the MGE data was obtained.')
    parser.add_argument('--plasmid', type=str, required=True, help='Plasmid ID from which the MGE data was obtained.')

    args = parser.parse_args()
    infile = args.input
    outfile = args.output
    sample_id = args.sample
    plasmid_id = args.plasmid

    process_mge_data(infile, outfile, sample_id, plasmid_id)

    # expand processing through filtering or merging cn


if __name__ == '__main__':
    main()