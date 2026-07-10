# Variable_mask

# Variable-fraction k-mer mask (`build_variable_mask.sh`)

Build a **variable-fraction mask** from a set of KMC databases: keep only k-mers
that occur in *fewer* than a chosen fraction of accessions, discarding the
conserved **core** (present in ~all of them).

The idea is conserved k-mers carry no *between-sample* signal, yet at low sequencing
depth they dominate whole-set overlap metrics (Jaccard, containment) and mask real
differences, which was a big issue for the EIAR-USDA comparison. Scoring against the variable set instead recovers discriminating
signal. Originally built for cross-genebank germplasm redundancy detection, but the
operation is generic, it should apply to any collection of KMC databases.

## Requirements

`bash` and `kmc_tools`. 

## Input

A directory of per-accession KMC databases: `<sid>.kmc_pre` / `<sid>.kmc_suf`.

## Usage

```bash
./build_variable_mask.sh --db-dir path/to/kmc_dbs --out-dir path/to/out
```

| option | default | meaning |
|---|---|---|
| `--db-dir DIR` | — | directory of `*.kmc_pre`/`*.kmc_suf` (required) |
| `--out-dir DIR` | — | output directory (required) |
| `--core-freq-frac F` | `0.95` | k-mers in ≥ F of the pool are core → excluded |
| `--mask-pool all\|small\|large` | `all` | which accessions *define* the core/variable split |
| `--mask-pool-cutoff N` | median | k-mer-count cutoff separating small/large |
| `--sizes FILE` | auto | `sample<TAB>n_kmers` TSV (only used for small/large) |
| `--list FILE` | glob db-dir | explicit accession list, one id per line |
| `--par N` | `12` | parallel `kmc_tools` workers |
| `--no-var-sizes` | off | skip per-accession variable sizes |

## Output (in `--out-dir`)

| file | contents |
|---|---|
| `panel_variable.kmc_pre` / `.kmc_suf` | **the mask** — itself a KMC database of the variable k-mers |
| `accession_sizes_var.tsv` | `sample<TAB>n_kmers_var` — \|accession ∩ variable\| per accession |
| `mask_list.txt` | accessions used to define the mask (provenance) |

## Applying the mask

```bash
kmc_tools simple your_sample panel_variable intersect your_sample_var
n_variable=$(kmc_tools transform your_sample_var dump /dev/stdout | wc -l)
```

To compare two samples on the variable fraction, intersect each with the mask and
compute Jaccard / containment on the resulting counts.

## How it works

1. **Pool selection** — pick the accessions that *define* the split (`all`, or the
   low-/high-depth half via `small`/`large`).
2. **Binarise** each pool accession (`set_counts 1`) so every present k-mer counts once.
3. **Sum** the binarised sets (`kmc_tools complex`) → a per-k-mer **occurrence count**
   = how many accessions each k-mer appears in.
4. **Reduce** to occurrence in `[1, core_min−1]`, where `core_min = ⌊n·F⌋`. This is the
   exclusion step: anything at `core_min` or above (the core) is dropped.

## Two things to know before reusing

- **`--core-freq-frac` is depth-dependent.** Over a low- or mixed-depth pool, a truly
  conserved k-mer is only recovered in ~`1 − e^−d − d·e^−d` of samples (~91 % at 4×),
  so `0.95` lets core leak into the variable set. Use ~`0.85–0.90` for low-depth pools,
  or split a bimodal-depth cohort with `--mask-pool` + `--mask-pool-cutoff`.
- **`kmc_tools`' internal counter is uint16** in most builds. The `-cs`/`-cx` caps in
  the script exist for that reason; behaviour is KMC-build-dependent.
- ** These issues were mainly present for the scale of data used in the germplasm
  comparisons so be aware that kmc does seem to have limits which can interfere,
  though this could have been the file limits imposed on my cluster account.
