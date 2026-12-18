# rustar-aligner poster: JOBIM 2027

A0 portrait poster for [JOBIM 2027](https://jobim2027.sciencesconf.org) (Grenoble, 6–9 July 2027). **Draft:** author order and affiliations are not settled yet.

The headline question: can STAR be rewritten without changing a single read? Every number on the poster is measured, with the scripts in this folder, on a full human sample.

## Layout

| Folder | What |
|---|---|
| `poster/` | `make_poster.js` builds the `.pptx` (pptxgenjs) from `results.json` (all poster text) and the PNG figures in `poster/figures/`. `topdf.applescript` exports a PDF through PowerPoint on macOS. |
| `figures/` | R scripts (ggplot2, cowplot, ggtranscript) that draw the figures from the benchmark outputs. |
| `bench/` | Shell scripts that build the indexes and run STAR, rustar-aligner, Cell Ranger, salmon and alevin-fry. |
| `data/` | The measured tables behind the figures, and the reads that still differ from STAR. |

## Rebuilding

```bash
cd poster && npm ci && node make_poster.js poster.pptx
```

The figures:

```bash
Rscript figures/bench_plots.R data            # reads data/bench.csv; FIG_W=9.65 FIG_H=9.6
Rscript figures/determinism_plot.R data
Rscript figures/sc_panel.R <Solo.out/GeneFull> <alevin-fry as10x dir> <cellranger outs> <out dir>
Rscript figures/hero_mirror.R <BAM dir> <genes.gtf> <out dir>
```

The benchmark scripts expect `WORK` to point at a work directory holding the reference, reads and indexes (`$WORK/full/...`, see the top of each script).

## Data and setup

- Reference: 10x Genomics `refdata-gex-GRCh38-2024-A` (GRCh38 + GENCODE), used by every tool.
- Bulk: GEUVADIS ERR188021 (NA20508), 32.5 M read pairs, 2×75 bp. WASP: NA20508 heterozygous SNVs from 1000 Genomes 30×, autosomes.
- Single-cell: 10x Genomics `pbmc_1k_v3`, 66.6 M reads, 3M-february-2018 whitelist.
- Machine: Apple M4 Max, 16 threads, 128 GB. STAR 2.7.11b. The genome index timings come from a Linux container, because Homebrew STAR is built without OpenMP.
- rustar-aligner: `main` plus the pending speed and parity pull requests (see `bench/bench_abc.sh`, build C). Not the v0.1.0 release on crates.io.
