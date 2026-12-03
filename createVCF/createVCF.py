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

# Filter to only validated drugs
filtered = hc_list[hc_list["Antimicrobial"].isin(drugs) ]

# Filter out columns that I don't need: Status, Note, WT_aa, Alt_aa
filtered = filtered.drop(columns=hide_cols)


# Expand the HC list, so that Each NT is its own row, and each Alt NT is parsed accordingly 
#multiAllelic = filtered[filtered["NT"].str.contains(",")]

# Convert string into a list.
filtered['NT'] = filtered['NT'].str.split(",")
filtered['Alt_nt'] = filtered['Alt_nt'].str.split(",")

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
explode_again.to_csv("test_out.csv", sep="\t")

# Generate correct position
loci = pd.read_csv(args.genomic_loci, sep="\t", header=None)
drug_loci = loci[loci[5].isin(drugs) ]

for idx, row in explode_again.iterrows():
    # Find the matching drug locus row
    matching_locus = drug_loci[drug_loci[4] == row['Locus']]
    if not matching_locus.empty:
        strand = matching_locus.iloc[0, 2]
        if strand == "+":
            genomic_pos = matching_locus.iloc[0, 0] + int(row['NT']) -1   
        else:
            genomic_pos = matching_locus.iloc[0, 1] - int(row['NT']) + 1
    else:
        genomic_pos = None  # Or handle missing locus appropriately

    towrite = {
    "#CHROM": "NC_000962.3",
    "POS": genomic_pos,
    "ID": ".",
    "REF": row['WT_nt'],
    "ALT": row['Alt_nt'],
    "QUAL": ".",
    "FILTER": "PASS",
    "INFO": "."}

    vcfnum = genomic_pos


#  For each line create a vcf file
    with open((str(genomic_pos) + ".vcf"), "w", newline="", encoding="utf-8") as vcfile:
        writer = csv.DictWriter(vcfile, fieldnames= vcf_cols)
        writer.writeheader()
        writer.writerow(towrite)

