#!/usr/bin/env python3
"""
extract_promoter_refs.py — Extract reference promoter sequences from FA1909.

Uses BioPython for sequence extraction (handles pipe-containing contig names).

Usage:
    python bin/extract_promoter_refs.py \
        --reference ~/n_gonorrhoeae_project/reference/FA1909_reference.fna \
        --proteins  ~/n_gonorrhoeae_project/reference/genes/ \
        --out       ~/n_gonorrhoeae_project/reference/promoters/
"""

import argparse
import os
import subprocess
from pathlib import Path
from Bio import SeqIO

TARGETS = {
    "mtrR": {
        "protein":     "mtrR.faa",
        "upstream_bp": 400,
        "description": "mtrR/mtrC intergenic region (13-bp IR deletion site)",
    },
    "porB": {
        "protein":     "porB.faa",
        "upstream_bp": 300,
        "description": "porB upstream regulatory region",
    },
}


def run(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    return r.stdout.strip()


def load_fasta_index(ref_fna):
    """Load all records from a FASTA into a dict keyed by record.id."""
    return SeqIO.to_dict(SeqIO.parse(ref_fna, "fasta"))


def tblastn_find_gene(protein_faa, db_path):
    """Run tblastn; return (contig_id, start, end, strand) 1-based."""
    out = run(
        f"tblastn -query {protein_faa} -db {db_path} "
        f"-outfmt '6 sseqid sstart send sstrand pident' "
        f"-max_hsps 1 -max_target_seqs 1 -evalue 1e-10"
    )
    if not out:
        return None
    parts = out.split("\t")
    if len(parts) < 4:
        return None
    contig = parts[0]
    s, e   = int(parts[1]), int(parts[2])
    strand = parts[3]
    return contig, min(s, e), max(s, e), strand


def match_contig(records, blast_id):
    """
    Find the right record even if BLAST reformatted the ID.
    e.g. blast returns 'NC_002946' but record.id is 'ref|NC_002946.2|'
    """
    if blast_id in records:
        return records[blast_id]
    for rid, rec in records.items():
        if blast_id in rid or rid in blast_id:
            return rec
    return None


def extract_upstream(records, contig_id, gene_start, gene_end, strand, upstream_bp):
    """Extract upstream region relative to gene orientation."""
    rec = match_contig(records, contig_id)
    if rec is None:
        return None, None
    seq = rec.seq
    n = len(seq)

    if strand == "plus":
        s = max(0, gene_start - 1 - upstream_bp)   # 0-based
        e = gene_start - 1
        subseq = str(seq[s:e]).upper()
        coord = f"{contig_id}:{s+1}-{e}"
    else:
        s = gene_end                                # 0-based, just after gene_end
        e = min(n, gene_end + upstream_bp)
        from Bio.Seq import Seq
        subseq = str(Seq(seq[s:e]).reverse_complement()).upper()
        coord = f"{contig_id}:{s+1}-{e} (rc)"

    return subseq, coord


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--reference", required=True)
    p.add_argument("--proteins",  required=True)
    p.add_argument("--out",       required=True)
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)

    print("Loading FA1909 reference ...")
    records = load_fasta_index(args.reference)
    print(f"  {len(records)} contig(s): {list(records.keys())[:3]}")

    # Build BLAST db (without -parse_seqids to avoid pipe-ID mangling)
    db = os.path.join(args.out, "FA1909_blastdb")
    print("Building BLAST database ...")
    run(f"makeblastdb -in {args.reference} -dbtype nucl -out {db} 2>/dev/null")

    for name, cfg in TARGETS.items():
        protein_path = os.path.join(args.proteins, cfg["protein"])
        if not os.path.exists(protein_path):
            print(f"  SKIP {name}: {protein_path} not found")
            continue

        print(f"\nLocating {name} in FA1909 ...")
        hit = tblastn_find_gene(protein_path, db)
        if not hit:
            print(f"  SKIP {name}: no tblastn hit")
            continue

        contig, gene_start, gene_end, strand = hit
        print(f"  Found on {contig}:{gene_start}-{gene_end} ({strand})")

        subseq, coord = extract_upstream(
            records, contig, gene_start, gene_end, strand, cfg["upstream_bp"]
        )
        if subseq is None:
            print(f"  ERROR: could not match contig {contig!r} in FASTA")
            continue
        if len(subseq) < 50:
            print(f"  WARN: extracted only {len(subseq)} bp — too close to contig edge")

        out_fna = os.path.join(args.out, f"{name}_promoter_ref.fna")
        with open(out_fna, "w") as fh:
            fh.write(f">{name}_promoter_FA1909 {cfg['description']} [{coord}]\n")
            fh.write(subseq + "\n")
        print(f"  Saved {len(subseq)} bp → {out_fna}")
        print(f"  First 60 bp: {subseq[:60]}")

    print("\nDone.")


if __name__ == "__main__":
    main()
