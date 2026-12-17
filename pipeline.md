# GPUV study workflow

[Figure S1a](figures/FigS1_a.pdf) shows the complete study workflow. The [input summary](data/FigS1/data/a_workflow.tsv) records the catalogue thresholds.

## Catalogue construction

1. Public metagenomes and MetaSUB data were quality-controlled and filtered for human reads. Assembly was performed independently for each sample.
2. Viral screening and quality assessment used geNomad, CheckV and supplementary DeepVirFinder evidence. The workflow distinguishes contig length, viral identification and genome quality.
3. Species-level clustering used at least 95% average nucleotide identity and an aligned fraction of at least 85%. Secondary curation considered host similarity, viral hallmark genes and taxonomy.
4. The final catalogue contains 22,494 vOTUs. Individual analyses use the subset with the required annotations and sample metadata.

## Inputs for figure reproduction

Each row of the [figure index](README.md) links the reference PDF, input directory and R source. Figure S1a summarizes the steps preceding these inputs. The scripts in this release reproduce the figures from saved analyses. Raw reads, complete sequence databases and model training are outside the scope of the figure scripts.

[Figure methods](script/METHODS.md) · [Running the scripts](script/README.md)
