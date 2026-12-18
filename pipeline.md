# GPUV study workflow

The study combines public metagenomes and MetaSUB data from 13 urban environments. The six [main figures](README.md#main-figures) use subsets of the catalogue selected for each analysis.

[Figure S1a](img/data_workflow.png) summarizes read processing, viral screening and catalogue curation.

## Catalogue construction

Reads were quality controlled and filtered for human sequences. Each sample was assembled independently. Contigs were then pooled for viral screening and quality assessment with geNomad, CheckV and supplementary DeepVirFinder evidence.

Viral contigs were clustered at 95% average nucleotide identity and an aligned fraction of at least 85%. Secondary curation considered host similarity, viral hallmark genes and taxonomic assignments. The final catalogue comprises 22,494 vOTUs.

## Figure reproduction

The released scripts start with archived plotting tables, phylogenetic annotations, predictions and drawing coordinates. They reproduce the six figures without reprocessing raw sequencing reads or training the classifier. Individual comparisons are described in [figure methods](script/METHODS.md).

1. The [runner](script/build_pdfs.py) copies each figure's inputs into a separate temporary folder.
2. R draws the panels. Figure 2 uses the chord diagram in panel e and the 33-city test scores in panel g.
3. PyMuPDF scales the vector artwork to the publication canvas and renders a 300 dpi JPEG.
4. The runner compares the PDF dimensions and drawing stream with the published PDF, then checks the JPEG against the [reference hashes](data/checks.tsv).

[Plotting inputs](data/README.md) · [Run instructions](script/README.md)
