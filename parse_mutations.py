#!/usr/bin/env python3
"""
parse_mutations.py

Given a MAFFT protein MSA for a single AMR gene, extracts resistance-relevant
mutations in every strain relative to the FA-1909 reference sequence.

FA-1909 MUST be the first sequence in the alignment (header contains the
reference strain ID passed via --reference).

Outputs a TSV with one row per (strain, position) of interest.

Usage:
    python3 parse_mutations.py \\
        --alignment gyrA_aligned.faa \\
        --gene      gyrA \\
        --reference GCF_000006845.1 \\
        --qrdr-start 67 --qrdr-end 106 \\
        --output    gyrA_mutations.tsv
"""

import argparse
import sys
from pathlib import Path


# ── Resistance mutation catalogue ────────────────────────────────────────────
# Format: gene -> { ref_position (1-based, FA-1909 aa numbering) :
#                   { 'ref': ref_aa, 'resistance': set_of_resistance_aas,
#                     'label': short description } }
#
# Positions not listed here are still reported if QRDR scanning is on,
# but these are the clinically validated ones.

KNOWN_MUTATIONS = {
    "gyrA": {
        91: {"ref": "S", "resistance": {"F", "Y"},          "label": "GyrA_S91"},
        95: {"ref": "D", "resistance": {"G", "N", "A", "H"},"label": "GyrA_D95"},
    },
    "parC": {
        86: {"ref": "D", "resistance": {"N", "Y"},          "label": "ParC_D86"},
        87: {"ref": "S", "resistance": {"R", "N", "I", "T"},"label": "ParC_S87"},
        91: {"ref": "E", "resistance": {"K", "G"},          "label": "ParC_E91"},
    },
    "penA": {
        # penA mosaic is defined as ≥5 aa substitutions vs reference;
        # individual positions are tracked but the mosaic flag is computed
        # globally at the end.  Key positions from literature:
        345: {"ref": "A", "resistance": {"G"},              "label": "PenA_A345G"},
        346: {"ref": "D", "resistance": {"DD"},             "label": "PenA_D346ins"},   # insertion
        501: {"ref": "A", "resistance": {"V"},              "label": "PenA_A501V"},
        543: {"ref": "G", "resistance": {"S", "D"},         "label": "PenA_G543"},
    },
    "mtrR": {
        39:  {"ref": "A", "resistance": {"T"},              "label": "MtrR_A39T"},
        # promoter -35 deletion is a DNA-level event, handled separately
    },
    "porB": {
        120: {"ref": "G", "resistance": {"D", "K", "N"},   "label": "PorB_G120"},
        121: {"ref": "A", "resistance": {"D", "P", "N"},   "label": "PorB_A121"},
    },
}

# penA mosaic threshold: ≥ this many aa substitutions = mosaic allele
PENA_MOSAIC_THRESHOLD = 5


# ── FASTA parser ─────────────────────────────────────────────────────────────

def parse_fasta(path: Path) -> list[tuple[str, str]]:
    """Return list of (header, sequence) tuples. Sequences are uppercased."""
    seqs = []
    header = None
    chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if header is not None:
                    seqs.append((header, "".join(chunks).upper()))
                header = line[1:].split()[0]   # first token after '>'
                chunks = []
            else:
                chunks.append(line)
    if header is not None:
        seqs.append((header, "".join(chunks).upper()))
    return seqs


# ── Alignment position → reference position mapping ─────────────────────────

def build_ref_pos_map(ref_seq: str) -> dict[int, int]:
    """
    Map alignment column index (0-based) → reference amino acid position (1-based).
    Gap characters ('-') in the reference are skipped (column maps to None).
    """
    col_to_ref = {}
    ref_pos = 0
    for col, aa in enumerate(ref_seq):
        if aa != "-":
            ref_pos += 1
            col_to_ref[col] = ref_pos
        else:
            col_to_ref[col] = None
    return col_to_ref


def build_ref_col_map(ref_seq: str) -> dict[int, int]:
    """
    Map reference position (1-based) → alignment column index (0-based).
    Inverse of build_ref_pos_map.
    """
    ref_col = {}
    ref_pos = 0
    for col, aa in enumerate(ref_seq):
        if aa != "-":
            ref_pos += 1
            ref_col[ref_pos] = col
    return ref_col


# ── Per-gene mutation callers ────────────────────────────────────────────────

def call_known_positions(strain_id, gene, ref_seq, query_seq,
                         ref_col_map, known):
    """
    For each catalogued position in `known`, compare ref vs query amino acid.
    Returns list of result dicts.
    """
    rows = []
    for ref_pos, meta in known.items():
        col = ref_col_map.get(ref_pos)
        if col is None:
            continue
        ref_aa  = ref_seq[col]
        qry_aa  = query_seq[col]
        if qry_aa == "-":
            continue    # gap in query — skip, don't call as mutation
        is_resistance = qry_aa in meta["resistance"]
        rows.append({
            "strain_id":       strain_id,
            "gene":            gene,
            "label":           meta["label"],
            "ref_position":    ref_pos,
            "ref_aa":          ref_aa,
            "alt_aa":          qry_aa,
            "is_known_site":   True,
            "is_resistance":   is_resistance,
            "note":            "",
        })
    return rows


def call_qrdr_scan(strain_id, gene, ref_seq, query_seq,
                   ref_col_map, qrdr_start, qrdr_end, known_positions):
    """
    Scan every position in the QRDR window and report any non-synonymous
    changes not already in the known catalogue (novel variants).
    """
    rows = []
    for ref_pos in range(qrdr_start, qrdr_end + 1):
        if ref_pos in known_positions:
            continue    # already reported by call_known_positions
        col = ref_col_map.get(ref_pos)
        if col is None:
            continue
        ref_aa = ref_seq[col]
        qry_aa = query_seq[col]
        if qry_aa == "-" or qry_aa == ref_aa:
            continue
        rows.append({
            "strain_id":       strain_id,
            "gene":            gene,
            "label":           f"{gene}_{ref_aa}{ref_pos}",
            "ref_position":    ref_pos,
            "ref_aa":          ref_aa,
            "alt_aa":          qry_aa,
            "is_known_site":   False,
            "is_resistance":   False,    # unknown — flag for review
            "note":            "novel_qrdr_variant",
        })
    return rows


def call_pena_mosaic(strain_id, ref_seq, query_seq):
    """
    Count total amino acid substitutions across the full penA alignment.
    If ≥ PENA_MOSAIC_THRESHOLD, flag as mosaic.
    Returns a single summary row.
    """
    substitutions = 0
    for r, q in zip(ref_seq, query_seq):
        if r == "-" or q == "-":
            continue
        if r != q:
            substitutions += 1
    is_mosaic = substitutions >= PENA_MOSAIC_THRESHOLD
    return {
        "strain_id":       strain_id,
        "gene":            "penA",
        "label":           "PenA_mosaic",
        "ref_position":    -1,
        "ref_aa":          "",
        "alt_aa":          "",
        "is_known_site":   True,
        "is_resistance":   is_mosaic,
        "note":            f"aa_substitutions={substitutions}",
    }


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alignment",   required=True,  help="MAFFT MSA (.faa)")
    parser.add_argument("--gene",        required=True,  help="Gene name (gyrA, parC, penA, mtrR, porB)")
    parser.add_argument("--reference",   required=True,  help="Reference strain ID (must be first seq in alignment)")
    parser.add_argument("--qrdr-start",  type=int,       help="QRDR window start (aa position, inclusive)")
    parser.add_argument("--qrdr-end",    type=int,       help="QRDR window end (aa position, inclusive)")
    parser.add_argument("--output",      required=True,  help="Output TSV path")
    args = parser.parse_args()

    gene = args.gene
    aln  = parse_fasta(Path(args.alignment))

    if not aln:
        sys.exit(f"ERROR: Empty alignment file: {args.alignment}")

    # Identify reference sequence — must contain reference strain ID
    ref_header, ref_seq = aln[0]
    if args.reference not in ref_header:
        # Fall back: search all sequences
        ref_candidates = [(h, s) for h, s in aln if args.reference in h]
        if not ref_candidates:
            sys.exit(f"ERROR: Reference strain '{args.reference}' not found in alignment headers")
        ref_header, ref_seq = ref_candidates[0]
        print(f"WARNING: Reference not first sequence; found at header '{ref_header}'",
              file=sys.stderr)

    ref_col_map    = build_ref_col_map(ref_seq)
    known          = KNOWN_MUTATIONS.get(gene, {})
    do_qrdr_scan   = (args.qrdr_start is not None and args.qrdr_end is not None)

    TSV_COLS = ["strain_id", "gene", "label", "ref_position",
                "ref_aa", "alt_aa", "is_known_site", "is_resistance", "note"]

    rows = []

    for header, seq in aln:
        # Skip the reference itself
        if args.reference in header:
            continue

        # strain_id is the part before __ (format: strainID__gene)
        strain_id = header.split("__")[0]

        # Known catalogued positions
        rows.extend(call_known_positions(strain_id, gene, ref_seq, seq,
                                         ref_col_map, known))

        # QRDR full scan (gyrA and parC only)
        if do_qrdr_scan:
            rows.extend(call_qrdr_scan(strain_id, gene, ref_seq, seq,
                                        ref_col_map, args.qrdr_start,
                                        args.qrdr_end, set(known.keys())))

        # penA mosaic flag
        if gene == "penA":
            rows.append(call_pena_mosaic(strain_id, ref_seq, seq))

    # Write output
    with open(args.output, "w") as fh:
        fh.write("\t".join(TSV_COLS) + "\n")
        for row in rows:
            fh.write("\t".join(str(row[c]) for c in TSV_COLS) + "\n")

    print(f"INFO: {gene} — {len(rows)} rows written for "
          f"{len(aln) - 1} strains → {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
