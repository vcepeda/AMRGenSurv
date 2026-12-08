#!/usr/bin/env python3
import argparse
import csv
from collections import defaultdict

# define ranks among MGE associations, to determine a primary MGE association for each AMR hit
ASSOCIATION_RANK = {'inside': 0, 'overlap': 1, 'left_of_mge': 2, 'right_of_mge': 2}
MGE_TYPE_RANK = {'unit transposon': 1, 'composite transposon': 2, 'insertion sequence': 3}
# define columns for MGE information and key columns for grouping AMR hits
MGE_COLUMNS = ['mge_association', 'distance', 'mge_name', 'mge_type',
            'mge_start', 'mge_end', 'mge_ref_identity']
KEY_COLUMNS = ['batch', 'sample_id', 'plasmid_id', 'contig_id',
            'amr_gene', 'amr_start', 'amr_end', 'amr_ref_identity']


def sort_key(row):
    """
    Lower is better: association, then distance, then identity, then MGE type.
    """
    try:
        rank = ASSOCIATION_RANK[row['mge_association']]
    except KeyError:
        raise ValueError(f"Unknown mge_association: {row['mge_association']!r}")
    distance = int(row['distance']) if row['distance'] else 0
    identity = float(row['mge_ref_identity']) if row['mge_ref_identity'] else 0.0
    return (rank, distance, -identity, MGE_TYPE_RANK.get(row['mge_type'], 4)) # default rank 4 for unknown MGE types


def derive_primary_mge(input_file, output_file, mge_types):
    groups = defaultdict(list)  # one group per AMR hit, each new key is initialized with an empty list
    with open(input_file, newline='') as infile:
        reader = csv.DictReader(infile, delimiter='\t') # read input TSV as dictionary
        out_header = reader.fieldnames + ['n_mge_associations']
        for row in reader:
            groups[tuple(row[c] for c in KEY_COLUMNS)].append(row) # one entry per AMR hit -> AMR hit idendticifcation on KEY_COLUMNS

    with open(output_file, 'w', newline='') as outfile:
        writer = csv.DictWriter(outfile, fieldnames=out_header, delimiter='\t')
        writer.writeheader()
        for rows in groups.values():
            candidates = [r for r in rows
                          if r['mge_association'] not in ('', 'none') # AMR has at least one MGE association
                          and (not mge_types or mge_types == "all" or r['mge_type'] in mge_types)] # MGE type is in the list of types to keep, if provided
            if candidates:
                out = dict(min(candidates, key=sort_key))
                out['n_mge_associations'] = len(candidates)
            else:  # keep the AMR hit, without any MGE association
                out = dict(rows[0])
                out.update({c: '' for c in MGE_COLUMNS})
                out['mge_association'] = 'none'
                out['n_mge_associations'] = 0
            writer.writerow(out)


def main():
    parser = argparse.ArgumentParser(description='Derive the primary MGE association for each AMR hit.')
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--types', help='Comma-separated mge_type values to keep, '
                        'e.g. "unit transposon,composite transposon". Default: all.')
    args = parser.parse_args()
    types = [t.strip() for t in args.types.split(',')] if args.types else None
    derive_primary_mge(args.input, args.output, types)


if __name__ == '__main__':
    main()