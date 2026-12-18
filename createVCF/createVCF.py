#!/bin/python
import csv
import argparse
import pandas as pd 

# Validated drugs list
drugs = "Ethambutol", "Pyrazinamide", "Isoniazid", "Rifampin"

#Unnecessary columns
hide_cols = ["Status", "Note", "WT_aa", "Alt_aa"]

# VCF column names
vcf_cols = ["#CHROM", "POS", "ID","REF", "ALT", "QUAL", "FILTER", "INFO"]

# Arguments
parser = argparse.ArgumentParser(
    prog='Parsing results',
    description=''
)
parser.add_argument('-hc', '--high_confidence', required=True, help= 'high confidence mutations file')
parser.add_argument('-g', '--genomic_loci', required=True, help= 'File with genomic coordinates of drug loci')

args = parser.parse_args()

# read in HC mutations list 
hc_list = pd.read_csv(args.high_confidence, sep="\t")

# read in drug loci file
drug_loci = pd.read_csv(args.genomic_loci, sep="\t", header=None)

# Filter to only validated drugs
filtered = hc_list[hc_list["Antimicrobial"].isin(drugs) ]

# Filter out columns that I don't need: Status, Note, WT_aa, Alt_aa
filtered = filtered.drop(columns=hide_cols)


# Expand the HC list, so that Each NT is its own row, and each Alt NT is parsed accordingly 
#multiAllelic = filtered[filtered["NT"].str.contains(",")]

# Convert string into a list.
filtered['NT'] = filtered['NT'].apply(lambda x: x.split(",") if isinstance(x, str) else x)
filtered['Alt_nt'] = filtered['Alt_nt'].apply(lambda x: x.split(",") if isinstance(x, str) else x)

# Explode
exploded = filtered.explode(['Alt_nt'])
explode_again = exploded.explode(['NT'])

# Keep only alternate codons that differ from WT_nt at the position specified by NT.
explode_again = explode_again[
    explode_again.apply(
        lambda row: (
            len(str(row['WT_nt'])) == len(str(row['Alt_nt']))
            and str(row['WT_nt'])[(int(row['NT']) - 1) % len(str(row['WT_nt']))]
            != str(row['Alt_nt'])[(int(row['NT']) - 1) % len(str(row['WT_nt']))]
        ),
        axis=1,
    )
]

# Generate correct position
loci = pd.read_csv(args.genomic_loci, sep="\t", header=None)
drug_loci = loci[loci[5].isin(drugs) ]

def get_diff_bases(feat):
    wt = str(feat['WT_nt'])
    alt = str(feat['Alt_nt'])

    # NT is the nucleotide position within the gene
    nt = int(feat['NT'])

    # Find the first position of the codon
    codon_start = nt - ((nt - 1) % len(wt))

    variants = []

    for i, (r_base, a_base) in enumerate(zip(wt, alt)):
        if r_base != a_base:
            variants.append({
                'gene_pos': codon_start + i,
                'REF': r_base,
                'ALT': a_base
            })

    return variants

#explode_again[['REF', 'ALT']] = explode_again.apply(get_diff_bases, axis=1)

position_file_counts = {}
for idx, row in explode_again.iterrows():
    # Find the matching drug locus row
    matching_locus = drug_loci[drug_loci[4] == row['Locus']]
    
    if matching_locus.empty:
        continue

    strand = matching_locus.iloc[0, 2]
    variants = get_diff_bases(row)

    for variant in variants:
        gene_pos = variant['gene_pos']
        if strand == "+":
            genomic_pos = matching_locus.iloc[0, 0] + int(row['NT']) - 1
            ref = variant['REF']
            alt = variant['ALT']  
        else:
            genomic_pos = matching_locus.iloc[0, 1] - int(row['NT']) + 1
                # Reverse complement for negative strand
            complement = {
                    'A': 'T',
                    'T': 'A',
                    'C': 'G',
                    'G': 'C'
                }

            ref = complement[variant['REF']]
            alt = complement[variant['ALT']]

    file_count = position_file_counts.get(genomic_pos, 1) 
    position_file_counts[genomic_pos] = file_count + 1
    suffix = f"_{file_count}" if file_count else ""
    filename = f"{genomic_pos}{suffix}.vcf"


    # Need to add      "#fileformat=VCFv4.2" as the column on top of the other columns. 

    towrite = {
        "#CHROM": "NC_000962.3",
        "POS": genomic_pos,
        "ID": ".",
        "REF": ref,
        "ALT": alt,
        "QUAL": ".",
        "FILTER": "PASS",
        "INFO": f"{gene_pos}_{row['Locus']}_{genomic_pos}"
    }
    #  For each line create a vcf file
    with open(filename, "w", newline="", encoding="utf-8") as vcfile:
        vcfile.write("##fileformat=VCFv4.2\n")
        writer = csv.DictWriter(vcfile, fieldnames=vcf_cols, delimiter="\t") # Adding tab delimiter to this vcf file. 
        writer.writeheader()
        writer.writerow(towrite)

# is the position the position of the start position or the middle/where the variant is 
# Maybe write a part of the script where it also writes a Csv with the additional row.. ?