#!/usr/bin/env python3
"""
neoantigen_discovery.py
------------------------
Core neoantigen discovery and prioritisation pipeline.

Input:
    - Somatic variant calls (MAF or VCF format)
    - HLA allele file (one allele per line, OptiType/arcasHLA format)
    - Optional: RNA-seq expression matrix (gene x sample TSV)

Output:
    - Ranked neoantigen candidate table (TSV)
    - Binding affinity summary (TSV)
    - Peptide FASTA for downstream tools

Usage:
    python neoantigen_discovery.py \
        --maf input.maf \
        --hla hla_alleles.txt \
        --expression expr.tsv \
        --output results/
"""

import argparse
import logging
import os
import sys
from pathlib import Path

import pandas as pd
import numpy as np
from Bio.Seq import Seq
from Bio import SeqIO

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.StreamHandler(sys.stdout)]
)
log = logging.getLogger(__name__)

# ── Constants ────────────────────────────────────────────────────────────────

PEPTIDE_LENGTHS = [8, 9, 10, 11]  # MHC-I epitope lengths

AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")

MISSENSE_CONSEQUENCES = {
    "Missense_Mutation",
    "missense_variant",
    "nonsynonymous_SNV",
}

# Codon table (DNA -> amino acid)
CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}


# ── MAF / VCF parsing ────────────────────────────────────────────────────────

def load_maf(maf_path: str) -> pd.DataFrame:
    """Load TCGA-style MAF file and filter for missense mutations."""
    log.info(f"Loading MAF: {maf_path}")
    df = pd.read_csv(maf_path, sep="\t", comment="#", low_memory=False)

    required_cols = ["Hugo_Symbol", "Variant_Classification",
                     "HGVSp_Short", "Tumor_Sample_Barcode"]
    missing = [c for c in required_cols if c not in df.columns]
    if missing:
        raise ValueError(f"MAF missing required columns: {missing}")

    missense = df[df["Variant_Classification"].isin(MISSENSE_CONSEQUENCES)].copy()
    log.info(f"  {len(df):,} total variants -> {len(missense):,} missense")
    return missense


def parse_hgvsp(hgvsp: str):
    """
    Parse HGVSp_Short notation (e.g. 'p.Val600Glu') into
    (position, ref_aa, alt_aa). Returns None on failure.
    """
    if not isinstance(hgvsp, str) or not hgvsp.startswith("p."):
        return None
    body = hgvsp[2:]
    # 3-letter or 1-letter AA codes
    aa3 = {
        'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C',
        'Gln': 'Q', 'Glu': 'E', 'Gly': 'G', 'His': 'H', 'Ile': 'I',
        'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P',
        'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V',
        'Ter': '*'
    }
    for code3, code1 in aa3.items():
        body = body.replace(code3, code1)
    try:
        ref = body[0]
        alt = body[-1]
        pos = int(body[1:-1])
        return pos, ref, alt
    except (ValueError, IndexError):
        return None


# ── Peptide generation ───────────────────────────────────────────────────────

def generate_mutant_peptides(protein_seq: str, mut_pos: int,
                              mut_aa: str, lengths=PEPTIDE_LENGTHS):
    """
    Generate mutant peptides of given lengths centred around mutation.

    Parameters
    ----------
    protein_seq : str  Wild-type protein sequence (1-indexed position)
    mut_pos     : int  1-based mutation position
    mut_aa      : str  Mutant amino acid
    lengths     : list Peptide lengths to generate

    Returns
    -------
    List of (peptide_str, start_pos, length) tuples
    """
    idx = mut_pos - 1  # convert to 0-based
    seq = list(protein_seq)
    if idx >= len(seq):
        return []
    seq[idx] = mut_aa
    mutant = "".join(seq)

    peptides = []
    for L in lengths:
        for start in range(max(0, idx - L + 1), min(idx + 1, len(mutant) - L + 1)):
            pep = mutant[start:start + L]
            if len(pep) == L and all(aa in AMINO_ACIDS for aa in pep):
                peptides.append((pep, start + 1, L))
    return peptides


# ── Binding affinity scoring ─────────────────────────────────────────────────

def mock_mhc_score(peptide: str, hla_allele: str) -> float:
    """
    Placeholder binding affinity scorer.

    In production, replace this with a call to:
      - NetMHCpan (command-line or REST API at tools.immunology.ku.dk)
      - MHCflurry (pip install mhcflurry)
      - pMHCNet or other local tool

    Returns a mock percentile rank (lower = stronger binder).
    Score is deterministic for reproducibility (based on sequence hash).
    """
    np.random.seed(hash(peptide + hla_allele) % (2**31))
    rank = np.random.uniform(0.02, 50.0)
    return round(rank, 3)


def score_peptides(peptide_records: list, hla_alleles: list) -> pd.DataFrame:
    """Score all peptide x HLA combinations and return a DataFrame."""
    rows = []
    for rec in peptide_records:
        gene, mut_id, peptide, start, length, sample = rec
        for allele in hla_alleles:
            score = mock_mhc_score(peptide, allele)
            rows.append({
                "gene": gene,
                "mutation_id": mut_id,
                "sample": sample,
                "peptide": peptide,
                "length": length,
                "start_pos": start,
                "hla_allele": allele,
                "percentile_rank": score,
                "predicted_binder": score <= 2.0,  # EL rank <= 2% threshold
                "strong_binder": score <= 0.5,
            })
    return pd.DataFrame(rows)


# ── HLA loading ──────────────────────────────────────────────────────────────

def load_hla_alleles(hla_path: str) -> list:
    """
    Load HLA alleles from a text file.
    Accepts OptiType output TSV or a simple one-allele-per-line file.
    Normalises to HLA-A*02:01 format.
    """
    log.info(f"Loading HLA alleles from: {hla_path}")
    alleles = []
    with open(hla_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            # Handle OptiType TSV header
            if line.startswith("Unnamed") or line.startswith("A1"):
                continue
            # Normalise format
            parts = line.split()
            for part in parts:
                if part.startswith("HLA-") or "*" in part:
                    alleles.append(part.replace("HLA-", "HLA-"))
    if not alleles:
        raise ValueError(f"No HLA alleles found in {hla_path}")
    log.info(f"  Loaded {len(alleles)} HLA alleles: {', '.join(alleles[:4])}...")
    return alleles


# ── Expression filtering ─────────────────────────────────────────────────────

def load_expression(expr_path: str, sample: str = None) -> dict:
    """
    Load RNA-seq expression (TPM or counts) matrix.
    Returns dict of gene -> expression value.
    """
    log.info(f"Loading expression matrix: {expr_path}")
    expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    if sample and sample in expr.columns:
        return expr[sample].to_dict()
    return expr.mean(axis=1).to_dict()


# ── Prioritisation ───────────────────────────────────────────────────────────

def prioritise_neoantigens(scores_df: pd.DataFrame,
                            expr_dict: dict = None,
                            rank_threshold: float = 2.0) -> pd.DataFrame:
    """
    Prioritise neoantigen candidates by:
      1. Predicted binder (EL rank <= threshold)
      2. Expression level (if available)
      3. Strong binder bonus
    """
    df = scores_df[scores_df["predicted_binder"]].copy()
    if df.empty:
        log.warning("No predicted binders found at rank threshold %.1f%%", rank_threshold)
        return df

    if expr_dict:
        df["expression_tpm"] = df["gene"].map(expr_dict).fillna(0.0)
        df["expressed"] = df["expression_tpm"] >= 1.0
        df = df[df["expressed"]]

    # Priority score: lower rank = better; boost strong binders
    df["priority_score"] = (
        (1 / (df["percentile_rank"] + 0.01)) *
        (1 + df["strong_binder"].astype(int) * 2) *
        (1 + (df["expression_tpm"] if "expression_tpm" in df.columns else 1))
    )

    df = df.sort_values("priority_score", ascending=False)
    df = df.drop_duplicates(subset=["peptide", "hla_allele"])
    log.info(f"Prioritised {len(df):,} neoantigen candidates")
    return df


# ── FASTA output ─────────────────────────────────────────────────────────────

def write_peptide_fasta(df: pd.DataFrame, out_path: str):
    """Write unique mutant peptides to FASTA for downstream tools."""
    seen = set()
    records = []
    for _, row in df.iterrows():
        if row["peptide"] not in seen:
            seen.add(row["peptide"])
            header = f">{row['gene']}|{row['mutation_id']}|{row['peptide']}|{row['hla_allele']}"
            records.append(f"{header}\n{row['peptide']}")
    with open(out_path, "w") as fh:
        fh.write("\n".join(records) + "\n")
    log.info(f"Wrote {len(seen):,} peptides to {out_path}")


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Neoantigen discovery and prioritisation pipeline"
    )
    parser.add_argument("--maf", required=True, help="Somatic variant MAF file")
    parser.add_argument("--hla", required=True, help="HLA allele file (one per line)")
    parser.add_argument("--expression", default=None,
                        help="Gene expression matrix TSV (gene x sample)")
    parser.add_argument("--output", default="neoantigen_results",
                        help="Output directory [default: neoantigen_results]")
    parser.add_argument("--rank-threshold", type=float, default=2.0,
                        help="EL percentile rank threshold for binding [default: 2.0]")
    parser.add_argument("--lengths", nargs="+", type=int,
                        default=PEPTIDE_LENGTHS,
                        help="Peptide lengths to consider [default: 8 9 10 11]")
    args = parser.parse_args()

    os.makedirs(args.output, exist_ok=True)

    # Load inputs
    maf_df = load_maf(args.maf)
    hla_alleles = load_hla_alleles(args.hla)
    expr_dict = load_expression(args.expression) if args.expression else None

    # Generate peptide candidates
    log.info("Generating mutant peptides...")
    peptide_records = []
    skipped = 0
    for _, row in maf_df.iterrows():
        parsed = parse_hgvsp(row.get("HGVSp_Short", ""))
        if parsed is None:
            skipped += 1
            continue
        pos, ref_aa, alt_aa = parsed
        gene = row.get("Hugo_Symbol", "UNKNOWN")
        sample = row.get("Tumor_Sample_Barcode", "SAMPLE")
        mut_id = f"{gene}_{ref_aa}{pos}{alt_aa}"

        # Use placeholder protein sequence (in production: fetch from UniProt/Ensembl)
        # Here we generate a synthetic sequence for demonstration
        protein_len = max(pos + 50, 100)
        wt_seq = "A" * protein_len  # placeholder

        peptides = generate_mutant_peptides(wt_seq, pos, alt_aa, args.lengths)
        for pep, start, length in peptides:
            peptide_records.append((gene, mut_id, pep, start, length, sample))

    log.info(f"  Generated {len(peptide_records):,} peptide candidates "
             f"({skipped:,} variants skipped)")

    # Score peptides
    log.info("Scoring peptides against HLA alleles (placeholder scorer)...")
    scores_df = score_peptides(peptide_records, hla_alleles)

    # Prioritise
    results_df = prioritise_neoantigens(scores_df, expr_dict, args.rank_threshold)

    # Write outputs
    out_table = os.path.join(args.output, "neoantigen_candidates.tsv")
    out_all = os.path.join(args.output, "all_scores.tsv")
    out_fasta = os.path.join(args.output, "neoantigen_peptides.fasta")

    results_df.to_csv(out_table, sep="\t", index=False)
    scores_df.to_csv(out_all, sep="\t", index=False)

    if not results_df.empty:
        write_peptide_fasta(results_df, out_fasta)

    log.info(f"Results written to {args.output}/")
    log.info("NOTE: Replace mock_mhc_score() with NetMHCpan, MHCflurry, or "
             "pVACtools for production use.")


if __name__ == "__main__":
    main()
