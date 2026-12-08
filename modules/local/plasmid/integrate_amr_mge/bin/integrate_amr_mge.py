#!/usr/bin/env python3

import argparse
import csv

# there is not yet strand info fo the transposons, therefore strands are left out for now
OUT_HEADER = ['batch', 'sample_id', 'species', 'runtype', 'plasmid_id', 'mobility',
                'contig_id', 'contig_coverage',
                'amr_gene', 'amr_subclass', 'amr_start', 'amr_end', 'amr_ref_identity',
                'mge_association', 'distance', 'mge_name', 'mge_type', 'mge_start', 'mge_end', 'mge_ref_identity']



def integrate_amr_mge(amr_file, mge_file, output_file, mobility_file, sample_id, plasmid_id, batch, species, runtype, max_distance):
    """
    Compare the locations of AMR genes and MGEs on the same contigs of plasmids.
    """

    plasmid_mobility_dict = {sample_id: {plasmid_id: None}}  # Placeholder for mobility information, to be filled in later

    with open(amr_file, newline='') as amr_infile, open(mge_file, newline='') as mge_infile, open(output_file, 'w', newline='') as outfile:
        amr_reader = csv.DictReader(amr_infile, delimiter='\t')
        mge_reader = csv.DictReader(mge_infile, delimiter='\t')
        writer = csv.DictWriter(outfile, fieldnames=OUT_HEADER, delimiter='\t')
        writer.writeheader() # always write header, even if no AMR genes or MGEs are present on that plasmid

        # check if the mobility information was already recieved
        mobility = plasmid_mobility_dict.get(sample_id, {}).get(plasmid_id, None)
        if not mobility:
            mobility = add_mobility(mobility_file, sample_id, plasmid_id)

        # read MGE data into a list for comparison
        mge_data = list(mge_reader)

        for amr_row in amr_reader: # extract all relevant information from the AMR row
            amr_start = int(amr_row['start'])
            amr_end = int(amr_row['end'])
            hits = []

            # find overlapping MGEs
            for mge_row in mge_data:

                if amr_row['contig_id'] != mge_row['contig_id']:
                    continue  # skip if not on the same contig
                association, distance = classify_relationship(amr_start, amr_end, int(mge_row['start']), int(mge_row['end']), max_distance)

                if association:
                    hits.append((mge_row, association, distance))

            if not hits:
                hits = [(None, 'none', '')]

            for mge_row, association, distance in hits:
                writer.writerow({
                    'batch': batch,
                    'sample_id': sample_id,
                    'species': species,
                    'runtype': runtype,
                    'plasmid_id': plasmid_id,
                    'mobility': mobility,
                    'contig_id': amr_row['contig_id'],
                    'contig_coverage': amr_row['contig_coverage'],
                    'amr_gene': amr_row['amr_gene'],
                    'amr_subclass': amr_row['subclass'],
                    'amr_start': amr_start,
                    'amr_end': amr_end,
                    'amr_ref_identity': (amr_row['ref_identity']),
                    'mge_association': association,
                    'distance': distance,
                    'mge_name': mge_row['mge_name'] if mge_row else '',
                    'mge_type': mge_row['mge_type'] if mge_row else '',
                    'mge_start': mge_row['start'] if mge_row else '',
                    'mge_end': mge_row['end'] if mge_row else '',
                    'mge_ref_identity': mge_row['ref_identity'] if mge_row else ''
                    })




def classify_relationship(amr_start, amr_end, mge_start, mge_end, max_distance):

    if mge_start <= amr_start and amr_end <= mge_end: # AMR is inside MGE
        return 'inside', 0
    if amr_start <= mge_end and mge_start <= amr_end: # AMR overlaps with MGE
        return 'overlap', 0
    if amr_end < mge_start: # AMR is to the left of MGE
        d = mge_start - amr_end
        return ('left_of_mge' if d <= max_distance else None), d
    d = amr_start - mge_end # AMR is to the right of MGE
    return ('right_of_mge' if d <= max_distance else None), d




def add_mobility(mobility_file, sample_id, plasmid_id):
    """
    Read the mobility information from the mobility file and return the mobility for the given sample and plasmid.
    """
    with open(mobility_file, newline='') as mobility_infile:
        reader = csv.DictReader(mobility_infile, delimiter='\t')
        for mobility_row in reader:
            mobility_id = sample_id + ":" + plasmid_id
            if mobility_row['sample_id'] == mobility_id:
                return mobility_row['predicted_mobility']
    return None



def main():
    parser = argparse.ArgumentParser(description='Compare the locations of AMR genes and MGEs on plasmids.')
    parser.add_argument('--amr', required=True)
    parser.add_argument('--mge', required=True)
    parser.add_argument('--mobility', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--batch', required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--plasmid', required=True)
    parser.add_argument('--species', required=True)
    parser.add_argument('--runtype', required=True)
    parser.add_argument('--max_distance', type=int, default=52500, help='Maximum distance to consider for proximity (default: 52500).')

    arguments = parser.parse_args()

    amr_file = arguments.amr
    mge_file = arguments.mge
    mobility_file = arguments.mobility
    output_file = arguments.output
    sample_id = arguments.sample
    plasmid_id = arguments.plasmid
    batch = arguments.batch
    species = arguments.species
    runtype = arguments.runtype
    max_distance = arguments.max_distance

    integrate_amr_mge(amr_file, mge_file, output_file, mobility_file, sample_id, plasmid_id, batch, species, runtype, max_distance)


if __name__ == "__main__":
    main()
