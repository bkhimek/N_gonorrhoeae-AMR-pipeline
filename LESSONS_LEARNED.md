# Lessons Learned — N. gonorrhoeae AMR Pipeline

Issues encountered during the build of the AMR resistance gene detection module, with the fix applied in each case. Full detail (including reproducibility tips for other species) is in `docs/AMR_challenges_and_tips.docx`.

---

## 1. AMRFinderPlus Configuration

**1.1 Wrong organism name**
`--organism Neisseria` raises an error. AMRFinderPlus requires the full binomial: `--organism Neisseria_gonorrhoeae`. Run `amrfinder --list_organisms` to confirm valid names.

**1.2 Database update path**
`amrfinder -u --database /custom/path` fails — the update flag only works on the default path. Run `amrfinder -u` without `--database`. Pin the dated subfolder (e.g., `data/2025-07-16.1`) in production for reproducible results.

**1.3 GFF format incompatibility with Prokka**
Full AMRFinderPlus mode (`--protein --gff --nucleotide`) fails with "GFF file mismatch: Protein FASTA id not in GFF file" when using Prokka annotation. Prokka uses `ID=/locus_tag=` attributes; AMRFinderPlus expects `protein_id=` (GenBank-style). **Fix:** run protein-only mode (`--protein` only). This still detects resistance genes and point mutations via the POINTP method.

**1.4 Rare resistance class found only with `--organism` flag**
`rpsE T24P` (spectinomycin resistance, AMINOGLYCOSIDE class) was detected in 1/283 strains (0.4%). Without `--organism Neisseria_gonorrhoeae`, this organism-specific point mutation is not evaluated and the result would have been 7 drug classes instead of 8. Always use the organism flag, and cross-check `drug_class_summary.tsv` against known mechanisms after each run.

---

## 2. BLAST Gene Extraction

**2.1 Dots in database names cause silent failures**
A dot in the BLAST database filename combined with `-quiet 2>/dev/null` caused `blastp` to return no hits silently. **Fix:** replace dots with underscores (`${sid//./_}`). Never use `-quiet` during development.

**2.2 samtools faidx fails silently without an index**
`samtools faidx $faa "$hit"` produces no output if the `.fai` index is missing. Run `samtools faidx $faa` before any random-access extraction. In Nextflow, include this as part of the process script.

**2.3 `-max_target_seqs 1` does not guarantee the best hit**
Use `-max_target_seqs 5` and filter with `awk` on identity/coverage thresholds. `-max_target_seqs 1` is documented to not guarantee the top-scoring alignment is returned.

---

## 3. Nextflow DSL2

**3.1 `$HOME` not resolved in nextflow.config**
`"$HOME/path"` raises "HOME is not defined" in Nextflow 26.x. Use `System.getenv('HOME') + '/path'` instead.

**3.2 `fromPath` glob for directories needs `type: 'dir'`**
`Channel.fromPath("prokka_output/*/")` returns an empty channel when targeting directories in Nextflow 26. Add `type: 'dir'`. Use `.view()` to verify channel content during development.

**3.3 `projectDir` resolves to the script location, not the project root**
Always run `nextflow run main.nf` from the project root. If processes show `-` (not started) with no error, the first thing to check is whether input paths exist.

**3.4 Collected files cannot be passed as a directory argument**
Nextflow passes `.collect()` output as a space-separated list. If a downstream script expects a directory path, move files into a subdirectory inside the process script:
```bash
mkdir -p mut_dir
for f in *_mutations.tsv; do mv "$f" mut_dir/; done
python3 summarize.py --mutations-dir mut_dir
```

**3.5 Side effects in `.map{}` closures cause silent process drops**
File-writing inside `.map{}` and multi-step `.flatMap/.collect` chains caused processes to silently not run. Move all file-writing into dedicated processes and keep channel operations purely transformational.

**3.6 Duplicate `profiles` block silently drops profiles**
Two separate `profiles { }` blocks in `nextflow.config` causes the second to overwrite the first — any profiles defined in the first block (e.g., `slurm`, `local`) are silently lost. **Fix:** merge all profiles into a single block. Verify with `nextflow config -profile <name>`. Also check `params.reference_strain` and `params.organism` for typos at the same time (e.g., `FA1909` instead of `FA1090`, `Neisseria` instead of `Neisseria_gonorrhoeae`).

---

## 4. Python Scripts

**4.1 Long heredocs fail in WSL terminal**
Pasting heredocs longer than ~50 lines into a WSL terminal truncates the file silently. Use `cat >` for the first ~20 lines, then `cat >>` for subsequent chunks. Better: write the file in VS Code on the Windows side and access via `/mnt/c/...`.

**4.2 `awk` cannot sum `True`/`False` strings**
`awk '{sum += $16}'` on a column containing Python `True`/`False` strings produces 0. Use `if($16=="True") count++` or switch to Python's `csv.DictReader`.

**4.3 Reference sequence not found in alignment**
`parse_mutations.py` raised "ERROR: reference not found" because the reference FASTA header was `>gyrA_FA1090` rather than `>GCF_000006845.1`. Pass `--reference FA1090` (the string actually present in the header). Keep header naming consistent between extraction and mutation-calling steps.

---

## 5. Reference Strain

The standard reference for *N. gonorrhoeae* is **FA1090** (`GCF_000006845.1`, `NC_002946.2`). All parameter files, FASTA headers, and documentation should use `FA1090` — not `FA-1909`, `FA1909`, or any other variant.
