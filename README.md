# *N. gonorrhoeae* AMR Characterisation Pipeline

A Nextflow DSL2 pipeline for comprehensive antimicrobial resistance profiling, QRDR mutation calling, promoter-variant detection, and core-genome phylogeny across clinical *Neisseria gonorrhoeae* isolates, with an interactive Dash dashboard for clinical interpretation.

---

## Overview

The pipeline runs three parallel streams from annotated assemblies:

1. **AMR Profiling** — AMRFinderPlus detects resistance genes and point mutations; results are aggregated into per-strain and cross-strain summary tables
2. **QRDR Mutation Calling** — a custom BLAST+MAFFT alignment caller screens five key loci (*penA*, *gyrA*, *parC*, *mtrR*, *porB*) for reduced-susceptibility mutations
3. **Core-Genome Phylogeny** — Parsnp builds a SNP-based core-genome alignment; FastTree infers the phylogeny; AMR burden is overlaid per clade

All outputs feed an interactive Dash dashboard with five analytical tabs.

---

## Key Results (283 Clinical Strains, FA1090 Reference)

| Metric | Value |
|--------|-------|
| Input genomes | 283 complete RefSeq assemblies |
| Reference | FA1090 (GCF_000006845.1, NC_002946.2) |
| Resistance elements detected | 54 |
| Drug classes represented | 8 |
| Mean AMR elements per strain | 10.6 |
| Ciprofloxacin resistance (GyrA QRDR) | 60% |
| Reduced cephalosporin susceptibility (mosaic *penA*) | 51% |
| Phylogenetic clades identified | 4 |

---

## Pipeline Architecture

```
283 N. gonorrhoeae Genomes
         │
    Prokka Annotation
    (GFF · protein FASTA)
         │
    ┌────┴─────────────────────┐
    │                          │
① AMR Profiling          ② Core Genome Phylogeny
    │                          │
AMRFinderPlus            Parsnp (SNP alignment)
    │                          │
QRDR Mutation Calling    SNP Distance Matrix
(penA·gyrA·parC·         │
 mtrR·porB,              ML Phylogeny (FastTree)
 BLAST+MAFFT)            │
    │                    Clade Annotation
Promoter Variant         │
Analysis                 AMR Burden Overlay
(mtrR·porB IR)           │
    │                          │
Profile Aggregation            │
    │                          │
    └──────────┬───────────────┘
               │
      Interactive Dash Dashboard
      (5 tabs · AMR · Mutations · Phylogeny · Promoters)
```

---

## Requirements

- Nextflow ≥ 22.10
- Docker (all pipeline modules run in containers)
- Python ≥ 3.9 with `dash`, `pandas`, `biopython`, `plotly`
- ~20 GB disk space per run

### Conda environments

| Environment | Tools |
|-------------|-------|
| `nextflow` | Nextflow 24.10.5 |
| `base` | AMRFinderPlus 4.0.23, Parsnp 2.1.5, Biopython, Dash, pandas |

---

## Quick Start

```bash
# Clone repository
git clone https://github.com/bkhimek/N_gonorrhoeae-diagnostic-pipelineN_gonorrhoeae-diagnostic-pipeline.git
cd N_gonorrhoeae-diagnostic-pipeline

# Run AMR + phylogeny pipeline
conda activate nextflow
nextflow run main.nf \
    -profile docker \
    --input /path/to/genomes/ \
    --outdir results/ \
    --reference reference/FA1090/NC_002946.2.fna

# Resume a failed run
nextflow run main.nf -profile docker --input ... --outdir results/ -resume

# Launch dashboard
conda activate base
python3 dashboard.py \
    --data results/amr/ \
    --tree results/phylogeny/parsnp.tree \
    --promoters results/promoter_summary.tsv
# → http://127.0.0.1:8050
```

---

## Directory Structure

```
.
├── main.nf                         # Pipeline entry point
├── nextflow.config                 # Docker + resource profiles
├── dashboard.py                    # Interactive Dash dashboard
├── conf/
│   └── n_gonorrhoeae.config        # Species-specific parameters
├── modules/
│   └── amr/
│       ├── amrfinderplus.nf        # AMRFinderPlus module
│       ├── qrdr_caller.nf          # Custom BLAST+MAFFT mutation caller
│       ├── promoter_variants.nf    # Promoter IR/mutation detection
│       ├── aggregate_profiles.nf   # Cross-strain summary tables
│       └── parsnp_phylogeny.nf     # Core-genome phylogeny
├── reference/
│   └── genes/                      # QRDR reference sequences
│       ├── penA.fna
│       ├── gyrA.fna
│       ├── parC.fna
│       ├── mtrR.fna
│       └── porB.fna
├── results/                        # Pipeline outputs (gitignored)
│   ├── amr/                        # Per-strain AMRFinderPlus TSVs
│   ├── qrdr/                       # QRDR mutation calls
│   ├── promoters/                  # Promoter variant tables
│   └── phylogeny/                  # Parsnp tree + SNP matrix
└── docs/
    └── case_study_neisseria_gonorrhoeae.md
```

---

## Configuration

### `nextflow.config` profiles

```groovy
profiles {
    docker {
        docker.enabled = true
        docker.runOptions = '-u $(id -u):$(id -g)'
    }
}

executor {
    cpus    = 4
    memory  = '8 GB'
}
```

### Key parameters (`conf/n_gonorrhoeae.config`)

```groovy
params {
    organism            = "Neisseria_gonorrhoeae"   // AMRFinderPlus organism flag
    reference           = "reference/FA1090/NC_002946.2.fna"
    qrdr_genes          = "reference/genes/"
    blast_identity      = 90                        // % identity for QRDR BLAST
    blast_coverage      = 80                        // % query coverage
    parsnp_threads      = 4
    outdir              = "results"
}
```

---

## Container Images

| Module | Container |
|--------|-----------|
| AMRFinderPlus | `ncbi/amr:latest` |
| Prokka | `staphb/prokka:latest` |
| BLAST+MAFFT | custom `Dockerfile.analysis` |
| Parsnp | `staphb/parsnp:latest` |

---

## Outputs

### AMR profiles (`results/amr/`)

Per-strain TSVs from AMRFinderPlus plus a cross-strain summary:

| File | Description |
|------|-------------|
| `<strain>.tsv` | AMRFinderPlus output per strain |
| `amr_summary.tsv` | Gene × strain presence/absence matrix |
| `drug_class_summary.tsv` | Resistance counts by drug class |

### QRDR mutations (`results/qrdr/`)

| File | Description |
|------|-------------|
| `qrdr_mutations.tsv` | Per-strain calls for all 5 loci |
| `qrdr_summary.tsv` | Prevalence table across 283 strains |

Key mutations tracked: GyrA S91F/D95G/D95N (ciprofloxacin), mosaic PenA (cephalosporins), MtrR promoter IR (azithromycin/penicillin), PorB G120K/A121G (penicillin).

### Promoter variants (`results/promoters/`)

| File | Description |
|------|-------------|
| `promoter_summary.tsv` | mtrR and porB promoter variant calls per strain |

### Phylogeny (`results/phylogeny/`)

| File | Description |
|------|-------------|
| `parsnp.tree` | FastTree Newick file |
| `parsnp.snp_matrix.tsv` | Pairwise SNP distances |
| `clade_annotation.tsv` | Per-strain clade assignment |

---

## Dashboard

The Dash dashboard (`dashboard.py`) integrates all outputs into five tabs:

| Tab | Content |
|-----|---------|
| Gene Prevalence | Bar chart of resistance gene frequency across all strains |
| Drug Class Summary | Stacked chart by drug class across 8 categories |
| Strain Heatmap | Gene × strain presence/absence heatmap |
| Phylogeny | Interactive tree annotated with AMR burden per strain |
| Promoter Variants | mtrR · porB promoter variant prevalence and co-occurrence |

```bash
python3 dashboard.py \
    --data results/amr/ \
    --tree results/phylogeny/parsnp.tree \
    --promoters results/promoter_summary.tsv
```

→ Opens at http://127.0.0.1:8050

---

## Drug Classes Detected

| Drug Class | Representative Genes/Mutations |
|------------|-------------------------------|
| BETA-LACTAM | *blaTEM*, *penA* mosaic, *ponA* |
| TETRACYCLINE | *tetM*, *rpsJ* |
| SULFONAMIDE | *folP* |
| QUINOLONE | *gyrA* S91F/D95G, *parC* |
| RIFAMYCIN | *rpoB* |
| AMINOGLYCOSIDE | *rpsE* T24P (spectinomycin) |
| BETA-LACTAM/MACROLIDE/TETRACYCLINE | *mef*, *erm* variants |
| BETA-LACTAM/QUINOLONE/TETRACYCLINE | multi-class resistance elements |

---

## Citation

If you use this pipeline, please cite:

- **Prokka**: Seemann T. (2014) *Bioinformatics* 30:2068–2069
- **AMRFinderPlus**: Feldgarden M. et al. (2021) *Sci Rep* 11:16088
- **Parsnp**: Treangen T.J. et al. (2014) *Genome Biol* 15:524
- **FastTree**: Price M.N. et al. (2010) *PLOS ONE* 5:e9490
- **BLAST+**: Camacho C. et al. (2009) *BMC Bioinformatics* 10:421
- **MAFFT**: Katoh K. & Standley D.M. (2013) *Mol Biol Evol* 30:772–780

---

## Related

- [Diagnostic Target Validation Pipeline](https://github.com/bkhimek/N_gonorrhoeae-diagnostic-pipeline) — species-specific PCR target discovery (Panaroo · BLAST · Primer3), applied to *N. gonorrhoeae* and *S. pyogenes*
- [Case Study](docs/case_study_neisseria_gonorrhoeae.md) — full biological interpretation of AMR findings
