#!/bin/python
import csv
import sys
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

parser.add_argument('-r', '--reference', required=False, help= 'Reference FASTA (first record is used); when given, loci are chosen and variants are kept only if REF matches the reference')

args = parser.parse_args()

def read_first_fasta_record(path):
    seq = []
    started = False
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if started:
                    break
                started = True
                continue
            seq.append(line.strip())
    return ''.join(seq).upper()

reference = read_first_fasta_record(args.reference) if args.reference else None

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
# Some loci list several drugs separated by "/"
drug_loci = loci[loci[5].apply(lambda d: any(x in drugs for x in str(d).split("/")))]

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

complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}

position_file_counts = {}
written_variants = set()
for idx, row in explode_again.iterrows():
    # Find the matching drug locus rows; a locus name can occur more than once
    matching_loci = drug_loci[drug_loci[4] == row['Locus']]

    if matching_loci.empty:
        continue

    def build_records(locus):
        locus_start = locus.iloc[0]
        locus_end = locus.iloc[1]
        strand = locus.iloc[2]

        def to_genomic(gene_pos):
            if gene_pos < 0:
                # Promoter positions are counted upstream of the gene start (there is no position 0)
                return locus_end + 1 + gene_pos if strand == "+" else locus_start - 1 - gene_pos
            return locus_start + gene_pos - 1 if strand == "+" else locus_end - gene_pos + 1

        # Every differing base of the codon becomes its own record, all kept together in one VCF
        records = []
        for variant in get_diff_bases(row):
            genomic_pos = to_genomic(variant['gene_pos'])
            ref = variant['REF']
            alt = variant['ALT']
            if strand != "+":
                # Reverse complement for negative strand
                ref = complement[ref]
                alt = complement[alt]
            records.append({
                "#CHROM": "NC_000962.3",
                "POS": genomic_pos,
                "ID": ".",
                "REF": ref,
                "ALT": alt,
                "QUAL": ".",
                "FILTER": "PASS",
                "INFO": f"{variant['gene_pos']}_{row['Locus']}_{genomic_pos}"
            })
        records.sort(key=lambda r: r["POS"])
        return records, to_genomic(int(row['NT']))

    chosen = None
    for _, locus in matching_loci.iterrows():
        records, file_pos = build_records(locus)
        if reference is None or all(reference[r["POS"] - 1] == r["REF"] for r in records):
            chosen = (records, file_pos)
            break

    if chosen is None:
        print(f"WARNING: skipping {row['Locus']} NT {row['NT']} {row['WT_nt']}>{row['Alt_nt']}: REF does not match the reference", file=sys.stderr)
        continue
    records, file_pos = chosen

    # The same multi-base change is generated once per NT listed for the codon
    variant_key = tuple((r["POS"], r["REF"], r["ALT"]) for r in records)
    if variant_key in written_variants:
        continue
    written_variants.add(variant_key)

    # The file is named after the position of the NT row
    file_count = position_file_counts.get(file_pos, 1)
    position_file_counts[file_pos] = file_count + 1
    filename = f"{file_pos}_{file_count}.vcf"

    #  For each variant create a vcf file
    with open(filename, "w", newline="", encoding="utf-8") as vcfile:
        vcfile.write("##fileformat=VCFv4.2\n")
        writer = csv.DictWriter(vcfile, fieldnames=vcf_cols, delimiter="\t") # Adding tab delimiter to this vcf file. 
        writer.writeheader()
        writer.writerows(records)

# is the position the position of the start position or the middle/where the variant is 
# Maybe write a part of the script where it also writes a Csv with the additional row.. ?