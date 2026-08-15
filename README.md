# neoantigen-discovery-toolkit

A Python pipeline for somatic variant–driven neoantigen discovery and prioritisation, integrating HLA typing outputs with MHC-I binding prediction for cancer immunogenomics research.

## Overview

The toolkit takes somatic variant calls (MAF format), HLA allele calls (OptiType/arcasHLA output), and optional RNA-seq expression data, and produces a ranked list of neoantigen peptide candidates.

```
Somatic MAF  ──►  Missense filter  ──►  Mutant peptide generation (8–11 mer)
HLA alleles  ──►  MHC-I binding prediction  ──►  Candidate ranking
RNA-seq TPM  ──►  Expression filter  ──►  Prioritised neoantigen table + FASTA
```

## Features

- MAF parsing with missense mutation filtering
- HGVSp_Short notation parsing (3-letter and 1-letter AA codes)
- Mutant peptide generation across user-defined lengths (default: 8, 9, 10, 11 mer)
- HLA allele loading from OptiType or one-per-line format
- MHC-I binding score integration (plug-in interface for NetMHCpan, MHCflurry, or pVACtools)
- Optional RNA-seq expression filtering (TPM ≥ 1 threshold)
- Prioritisation by binding rank, expression, and strong binder status
- FASTA output for downstream TCR or immunopeptidomics analyses

## Installation

```bash
git clone https://github.com/Nikhila123456/neoantigen-discovery-toolkit.git
cd neoantigen-discovery-toolkit
pip install -r requirements.txt
```

## Usage

```bash
python src/neoantigen_discovery.py \
    --maf data/example/example.maf \
    --hla data/example/hla_alleles.txt \
    --expression data/example/expression.tsv \
    --output results/ \
    --rank-threshold 2.0 \
    --lengths 9 10
```

### Input formats

**MAF** (TCGA-style, tab-separated):
Required columns: `Hugo_Symbol`, `Variant_Classification`, `HGVSp_Short`, `Tumor_Sample_Barcode`

**HLA alleles** (one allele per line):
```
HLA-A*02:01
HLA-A*24:02
HLA-B*07:02
HLA-B*35:01
HLA-C*07:01
HLA-C*04:01
```
OptiType TSV output is also accepted.

**Expression matrix** (optional, gene × sample TSV, TPM or normalised counts):
```
gene    SAMPLE_001  SAMPLE_002
TP53    12.4        8.7
KRAS    45.1        52.3
```

### Output

| File | Description |
|---|---|
| `neoantigen_candidates.tsv` | Prioritised neoantigen candidates (predicted binders only) |
| `all_scores.tsv` | Full binding score table for all peptide × HLA combinations |
| `neoantigen_peptides.fasta` | Unique mutant peptides in FASTA format |

Key columns in `neoantigen_candidates.tsv`:

| Column | Description |
|---|---|
| `gene` | Hugo gene symbol |
| `mutation_id` | Gene_RefAaPosMutAa (e.g. KRAS_G12D) |
| `peptide` | Mutant peptide sequence |
| `hla_allele` | HLA allele for this prediction |
| `percentile_rank` | EL percentile rank (lower = stronger binder) |
| `predicted_binder` | EL rank ≤ 2% |
| `strong_binder` | EL rank ≤ 0.5% |
| `expression_tpm` | Gene expression TPM (if provided) |
| `priority_score` | Composite prioritisation score |

## Replacing the mock scorer

The default scorer (`mock_mhc_score`) is a deterministic placeholder. For production use, replace it with:

**NetMHCpan (command-line):**
```python
import subprocess
def netmhcpan_score(peptide, allele, netmhcpan_path="netMHCpan"):
    result = subprocess.run(
        [netmhcpan_path, "-p", peptide, "-a", allele, "-BA"],
        capture_output=True, text=True
    )
    # Parse EL_Rank from stdout
    ...
```

**MHCflurry (Python):**
```python
from mhcflurry import Class1PresentationPredictor
predictor = Class1PresentationPredictor.load()
result = predictor.predict(peptides=[peptide], alleles=[allele], verbose=0)
```

**pVACtools:**
See [pvactools.readthedocs.io](https://pvactools.readthedocs.io) for full pipeline integration.

## Citation

If you use this toolkit, please cite the associated manuscript (in preparation) and the underlying MHC prediction tool used.

## Author

Nikhila T. Suresh, PhD — [github.com/Nikhila123456](https://github.com/Nikhila123456)
