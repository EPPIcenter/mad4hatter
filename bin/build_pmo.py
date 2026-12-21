#!/usr/bin/env python3
"""
Build a Portable Microhaplotype Object (PMO) from the pipeline outputs and validate it
against the PMO schema using pmotools-python.
"""
import argparse
import re
import sys

import pandas as pd
from pmotools.pmo_builder.merge_to_pmo import merge_to_pmo
from pmotools.pmo_builder.mhap_table_to_pmo import (
    create_minimum_library_specimen_dict_from_mhap_table,
    mhap_table_to_pmo,
)
from pmotools.pmo_builder.panel_information_to_pmo import panel_info_table_to_pmo
from pmotools.pmo_builder.pmo_updater import PMOUpdater
from pmotools.pmo_engine.pmo_checker import PMOChecker
from pmotools.pmo_engine.pmo_writer import PMOWriter

# Must match standardise_sample_name() in workflows/demultiplex_amplicons.nf
SEQUENCER_SUFFIX = re.compile(r"_S\d+(_L\d{3})?$")
# Versioned MAD4HATTER pools such as D1.1 or R1.2. The reaction is the first number.
VERSIONED_POOL = re.compile(r"^[A-Za-z]+\d+\.\d+$")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--allele_data", required=True,
                        help="Allele table produced by the pipeline (allele_data.txt)")
    parser.add_argument("--amplicon_info", required=True,
                        help="Amplicon info table used by the pipeline")
    parser.add_argument("--panel_name", required=True,
                        help="Panel name to use if the amplicon info has no pool column")
    parser.add_argument("--reference", required=True,
                        help="Target reference FASTA used for alignment. Sequence IDs must match target names")
    parser.add_argument("--specimen_key", default=None,
                        help="Optional TSV with library_sample_name and specimen_name columns")
    parser.add_argument("--resmarker_info", default=None,
                        help="Resistance marker table of markers covered by each target")
    parser.add_argument("--marker_haplotypes", default=None,
                        help="Per-haplotype resistance marker calls from the resistance marker module")
    parser.add_argument("--bioinformatics_run_name", default=None,
                        help="Name of the bioinformatics run recorded in the PMO")
    parser.add_argument("--output", default="pmo.json.gz",
                        help="Output PMO path (.json or .json.gz)")
    return parser.parse_args()


def fail(message):
    sys.exit(f"ERROR: {message}")


def read_specimen_key(path, library_sample_names):
    """
    Read and check the library_sample_name -> specimen_name key against the samples in the
    allele table. pmotools only reports the first missing sample and silently keeps the last
    entry for duplicated library sample names, so check everything here first.
    """
    key = pd.read_csv(path, sep="\t", dtype=str)
    key.columns = key.columns.str.strip()

    required_columns = ["library_sample_name", "specimen_name"]
    missing_columns = [col for col in required_columns if col not in key.columns]
    if missing_columns:
        fail(f"Specimen key '{path}' is missing required columns: {missing_columns}. "
             f"Columns found: {list(key.columns)}")

    key = key[required_columns].apply(lambda col: col.str.strip())
    empty_rows = key[key.isna().any(axis=1) | (key == "").any(axis=1)]
    if not empty_rows.empty:
        fail(f"Specimen key '{path}' has empty values on rows: "
             f"{[i + 2 for i in empty_rows.index]}")

    duplicated = sorted(key.loc[key["library_sample_name"].duplicated(), "library_sample_name"].unique())
    if duplicated:
        fail(f"Specimen key '{path}' has duplicated library_sample_name values: {duplicated}")

    key_names = set(key["library_sample_name"])
    missing_from_key = sorted(set(library_sample_names) - key_names)
    if missing_from_key:
        message = (f"{len(missing_from_key)} library sample(s) in the allele table are not in the "
                   f"specimen key '{path}': {missing_from_key}")
        if any(SEQUENCER_SUFFIX.sub("", name) in key_names for name in missing_from_key):
            message += ("\nThe specimen key appears to use sample names without sequencer suffixes "
                        "(e.g. _S1_L001). Rerun with `--standardise_sample_names true`.")
        fail(message)

    not_in_data = sorted(key_names - set(library_sample_names))
    if not_in_data:
        print(f"WARNING: {len(not_in_data)} library sample(s) in the specimen key have no "
              f"microhaplotypes in the allele table and will not be in the PMO: {not_in_data}",
              file=sys.stderr)

    return dict(zip(key["library_sample_name"], key["specimen_name"]))


def reaction_name(pool):
    """
    Versioned pools that share a first number are one reaction, so D1.1 and R1.2
    are both reaction 1. Any other pool name is its own reaction.
    """
    pool = pool.strip()
    if VERSIONED_POOL.match(pool):
        return re.match(r"^[A-Za-z]+(\d+)\.", pool).group(1)
    return pool


def read_reference_fasta(path):
    """
    Read the alignment reference FASTA. The first token of each header is the target name.
    """
    sequences = {}
    name = None
    chunks = []

    def store():
        if name is None:
            return
        if name in sequences:
            fail(f"Reference FASTA '{path}' has duplicated sequence ID '{name}'")
        sequence = "".join(chunks).upper()
        if not sequence:
            fail(f"Reference FASTA '{path}' has an empty sequence for '{name}'")
        sequences[name] = sequence

    with open(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                store()
                name = line[1:].split()[0]
                if not name:
                    fail(f"Reference FASTA '{path}' has an empty header on line {line_number}")
                chunks = []
            elif name is None:
                fail(f"Reference FASTA '{path}' has sequence data before the first header")
            else:
                chunks.append(line)
    store()

    if not sequences:
        fail(f"Reference FASTA '{path}' contains no sequences")
    return sequences


def reference_coordinates(target_name, insert_start, insert_end, sequence):
    """
    Return the 0-based half-open coordinates of a reference sequence.

    Amplicon insert_start and insert_end are 1-based inclusive. The pipeline
    reference FASTA drops one base from each end of that insert. A user FASTA
    may instead contain the full insert. The returned interval covers the
    sequence that was actually aligned.
    """
    insert_start = int(insert_start)
    insert_end = int(insert_end)
    sequence_length = len(sequence)
    trimmed_length = insert_end - insert_start - 2
    full_length = insert_end - insert_start + 1

    if sequence_length == trimmed_length:
        # 1-based inclusive bases insert_start+2 through insert_end-1
        return insert_start + 1, insert_end - 1
    if sequence_length == full_length:
        return insert_start - 1, insert_end

    fail(
        f"Reference sequence for '{target_name}' is {sequence_length} bp, but the amplicon "
        f"insert {insert_start}-{insert_end} is {full_length} bp and the trimmed insert is "
        f"{trimmed_length} bp"
    )


COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
SEQUENCE_PATTERN = re.compile(r"^[A-Za-z-]+$")


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def reference_codon(sequence, codon_start_in_target, strand):
    """
    Return the reference codon using the same target indexing as the resistance marker module.
    Marker start and stop are 0-based half-open genomic coordinates.
    """
    if strand == "-":
        sequence = reverse_complement(sequence)
        relative_start = len(sequence) - int(codon_start_in_target) - 2
    else:
        relative_start = int(codon_start_in_target) - 1
    return sequence[relative_start:relative_start + 3]


def codon_base_changes(marker_start, marker_stop, strand, ref_codon, alt_codon):
    """
    Return forward-strand SNPs within a marker codon.
    Coordinates are 0-based half-open. Coding codons are reverse-complemented back
    to the forward strand before the bases are compared.
    """
    if len(ref_codon) != 3 or len(alt_codon) != 3 or "X" in ref_codon or "X" in alt_codon or "-" in ref_codon or "-" in alt_codon:
        return None

    ref_forward = reverse_complement(ref_codon) if strand == "-" else ref_codon
    alt_forward = reverse_complement(alt_codon) if strand == "-" else alt_codon
    changes = []
    for offset, (ref_base, alt_base) in enumerate(zip(ref_forward, alt_forward)):
        if ref_base != alt_base:
            changes.append({
                "start": int(marker_start) + offset,
                "end": int(marker_start) + offset + 1,
                "ref_seq": ref_base,
                "alt_seq": alt_base,
            })
    return changes


def add_resistance_markers(pmo, resmarker_info_path, marker_haplotypes_path, reference_sequences):
    """
    Record covered resistance markers on each target, and record the amino-acid
    and SNP calls from the resistance marker module on each haplotype.
    """
    if bool(resmarker_info_path) != bool(marker_haplotypes_path):
        fail("Resistance marker locations and haplotype calls must be supplied together")
    if not resmarker_info_path:
        return pmo

    markers = pd.read_csv(resmarker_info_path, sep="\t", dtype={"gene_id": str, "target_name": str})
    required_marker_cols = ["target_name", "gene_id", "gene", "aa_position", "chrom", "start", "stop", "strand", "codon_start_in_target"]
    missing_marker_cols = [col for col in required_marker_cols if col not in markers.columns]
    if missing_marker_cols:
        fail(f"Resistance marker info '{resmarker_info_path}' is missing columns: {missing_marker_cols}")

    calls = pd.read_csv(marker_haplotypes_path, sep="\t", dtype={"gene_id": str, "target_name": str, "asv": str})
    required_call_cols = ["target_name", "asv", "gene_id", "gene", "aa_position", "chrom", "start", "stop",
                          "strand", "ref_codon", "codon", "ref_aa", "aa"]
    missing_call_cols = [col for col in required_call_cols if col not in calls.columns]
    if missing_call_cols:
        fail(f"Resistance marker haplotype table '{marker_haplotypes_path}' is missing columns: {missing_call_cols}")

    marker_rows = []
    for row in markers.itertuples(index=False):
        if row.target_name not in reference_sequences:
            fail(f"Resistance marker target '{row.target_name}' is missing from the reference FASTA")
        ref_codon = reference_codon(reference_sequences[row.target_name], row.codon_start_in_target, row.strand)
        marker_rows.append({
            "target_name": row.target_name,
            "chrom": row.chrom,
            "start": int(row.start),
            "end": int(row.stop),
            "strand": row.strand,
            "ref_seq": ref_codon,
        })
    if marker_rows:
        PMOUpdater.update_target_info_with_markers_of_interest(
            pmo,
            pd.DataFrame(marker_rows),
            strand_col="strand",
            ref_seq_col="ref_seq",
        )

    protein_rows = []
    seq_rows = []
    for row in calls.itertuples(index=False):
        aa_changed = str(row.aa) != str(row.ref_aa) or str(row.aa) == "X"
        if aa_changed and SEQUENCE_PATTERN.match(str(row.ref_aa)) and SEQUENCE_PATTERN.match(str(row.aa)):
            protein_rows.append({
                "target_name": row.target_name,
                "seq": row.asv,
                "transcript": row.gene_id,
                "protein_start": int(row.aa_position) - 1,
                "protein_end": int(row.aa_position),
                "protein_ref_seq": row.ref_aa,
                "protein_alt_seq": row.aa,
                "gene_name": row.gene,
                "codon_chrom": row.chrom,
                "codon_start": int(row.start),
                "codon_end": int(row.stop),
                "codon_strand": row.strand,
                "codon_ref_seq": row.ref_codon,
                "codon_alt_seq": row.codon,
            })

        if str(row.codon) == str(row.ref_codon):
            continue
        base_changes = codon_base_changes(row.start, row.stop, row.strand, str(row.ref_codon), str(row.codon))
        if base_changes is None:
            seq_rows.append({
                "target_name": row.target_name,
                "seq": row.asv,
                "chrom": row.chrom,
                "start": int(row.start),
                "end": int(row.stop),
                "strand": row.strand,
                "ref_seq": row.ref_codon,
                "alt_seq": row.codon,
            })
        else:
            for change in base_changes:
                seq_rows.append({
                    "target_name": row.target_name,
                    "seq": row.asv,
                    "chrom": row.chrom,
                    "start": change["start"],
                    "end": change["end"],
                    "strand": "+",
                    "ref_seq": change["ref_seq"],
                    "alt_seq": change["alt_seq"],
                })

    if protein_rows:
        PMOUpdater.update_representative_microhaplotypes_with_protein_variants(
            pmo,
            pd.DataFrame(protein_rows),
            protein_ref_seq_col="protein_ref_seq",
            protein_alt_seq_col="protein_alt_seq",
            gene_name_col="gene_name",
            codon_chrom_col="codon_chrom",
            codon_start_col="codon_start",
            codon_end_col="codon_end",
            codon_strand_col="codon_strand",
            codon_ref_seq_col="codon_ref_seq",
            codon_alt_seq_col="codon_alt_seq",
        )
    if seq_rows:
        PMOUpdater.update_representative_microhaplotypes_with_seq_variants(
            pmo,
            pd.DataFrame(seq_rows),
            strand_col="strand",
            ref_seq_col="ref_seq",
            alt_seq_col="alt_seq",
        )
    return pmo


def reaction_names(pool_cell):
    reactions = []
    for pool in str(pool_cell).split(","):
        if not pool.strip():
            continue
        reaction = reaction_name(pool)
        if reaction not in reactions:
            reactions.append(reaction)
    return ",".join(reactions)


def main():
    args = parse_args()

    allele_data = pd.read_csv(args.allele_data, sep="\t",
                              dtype={"sample_name": str, "target_name": str})
    amplicon_info = pd.read_csv(args.amplicon_info, sep="\t", dtype={"target_name": str})

    # Pools become the reactions of a single panel.
    # D1.1 and R1.2 share reaction 1; unversioned pool names stay separate reactions.
    reaction_name_col = None
    panel_name = args.panel_name
    if "pool" in amplicon_info.columns:
        reaction_name_col = "reaction"
        amplicon_info[reaction_name_col] = amplicon_info["pool"].map(reaction_names)
        pools = sorted({pool.strip() for pools in amplicon_info["pool"].dropna()
                        for pool in str(pools).split(",")})
        panel_name = "_".join(pools)

    location_cols = ["target_name", "chrom", "insert_start", "insert_end"]
    missing_location = [col for col in location_cols if col not in amplicon_info.columns]
    if missing_location:
        fail(f"Amplicon info is missing columns needed for the PMO reference location: {missing_location}")

    reference_sequences = read_reference_fasta(args.reference)
    amplicon_info = amplicon_info.drop_duplicates("target_name").copy()
    missing_reference = sorted(set(amplicon_info["target_name"]) - set(reference_sequences))
    if missing_reference:
        shown = missing_reference[:10]
        extra = "" if len(missing_reference) <= 10 else f" and {len(missing_reference) - 10} more"
        fail(f"{len(missing_reference)} amplicon info target(s) are missing from the reference FASTA "
             f"'{args.reference}': {shown}{extra}")

    amplicon_info["ref_seq"] = amplicon_info["target_name"].map(reference_sequences)
    coordinates = [
        reference_coordinates(row.target_name, row.insert_start, row.insert_end, row.ref_seq)
        for row in amplicon_info.itertuples(index=False)
    ]
    amplicon_info["pmo_start"] = [start for start, _end in coordinates]
    amplicon_info["pmo_end"] = [end for _start, end in coordinates]

    # The reference FASTA can combine chromosomes from more than one genome.
    # Coordinates below refer to this combined targeted reference.
    genome_info = {
        "name": "targeted_reference",
        "genome_version": "NA",
        "taxon_id": [],
        "url": "NA",
        "chromosomes": sorted(amplicon_info["chrom"].astype(str).unique()),
    }

    panel_target_info = panel_info_table_to_pmo(
        amplicon_info,
        panel_name=panel_name,
        genome_info=genome_info,
        target_name_col="target_name",
        forward_primers_seq_col="fwd_primer",
        reverse_primers_seq_col="rev_primer",
        reaction_name_col=reaction_name_col,
        chrom_col="chrom",
        insert_start_col="pmo_start",
        insert_end_col="pmo_end",
        ref_seq_col="ref_seq",
    )

    # pmotools 1.2 requires a reference location whenever a pseudocigar is recorded.
    allele_data = allele_data.merge(
        amplicon_info[["target_name", "chrom", "pmo_start", "pmo_end", "ref_seq"]],
        on="target_name",
        how="left",
    )
    missing_targets = sorted(allele_data.loc[allele_data["chrom"].isna(), "target_name"].unique())
    if missing_targets:
        fail(f"Allele table targets are missing from the amplicon info: {missing_targets}")

    mhap_info = mhap_table_to_pmo(
        allele_data,
        bioinformatics_run_name=args.bioinformatics_run_name,
        library_sample_name_col="sample_name",
        target_name_col="target_name",
        seq_col="asv",
        reads_col="reads",
        pseudocigar_col="pseudocigar_masked",
        pseudocigar_chrom_col="chrom",
        pseudocigar_start_col="pmo_start",
        pseudocigar_end_col="pmo_end",
        pseudocigar_ref_seq_col="ref_seq",
    )

    specimen_key = None
    if args.specimen_key:
        specimen_key = read_specimen_key(args.specimen_key, allele_data["sample_name"].unique())

    library_specimen_info = create_minimum_library_specimen_dict_from_mhap_table(
        mhap_info["detected_microhaplotypes"],
        panel_name=panel_name,
        library_sample_specimen_key=specimen_key,
    )

    pmo = merge_to_pmo(
        mhap_info=mhap_info,
        panel_target_info=panel_target_info,
        specimen_info=library_specimen_info["specimen_info"],
        library_sample_info=library_specimen_info["library_sample_info"],
    )

    add_resistance_markers(
        pmo,
        args.resmarker_info,
        args.marker_haplotypes,
        reference_sequences,
    )

    PMOChecker().validate_pmo_json(pmo)
    PMOWriter.write_out_pmo(pmo, args.output, overwrite=True)


if __name__ == "__main__":
    main()
