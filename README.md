# GPUV | Pan-urban DNA viruses

**A Global Atlas of Pan-Urban DNA Viruses Reveals Extensive Viral Diversity and Its Links to Ecology and Public Health**

The catalogue comprises **22,494 viral operational taxonomic units (vOTUs)** from **12,082 sequencing runs** spanning 13 environments, 372 city labels and 85 countries or regions. This repository contains the six main figures and seven supplementary figures, their plotting inputs and the R scripts used to draw them.

## Reproduce the figures

Download or clone the repository. Run these commands from the repository root with R 4.4.3, Cairo graphics and Arial.

```sh
# One figure
Rscript --vanilla script/render.R Fig2

# All 13 figures
Rscript --vanilla script/render.R
```

Each figure produces a vector PDF and a 300 dpi JPEG in `build/`. The default for Figure 2e is the chord diagram. Figure 2g and Figure S3h use the same 33-city evaluation.

[Run instructions](script/README.md) · [Figure methods](script/METHODS.md) · [Workflow](pipeline.md) · [Reproduction checks](checks.tsv)

## Main figures

| Figure | Subject | Files |
| --- | --- | --- |
| [1](img/Fig1.jpg) | Overview of the pan-urban DNA virome | [PDF](figures/Fig1.pdf) · [Data](data/Fig1/) · [R code](script/Fig1/) |
| [2](img/Fig2.jpg) | Viral diversity and sharing across urban environments and geographic regions | [PDF](figures/Fig2.pdf) · [Data](data/Fig2/) · [R code](script/Fig2/) |
| [3](img/Fig3.jpg) | Predicted phage-host associations across urban environments | [PDF](figures/Fig3.pdf) · [Data](data/Fig3/) · [R code](script/Fig3/) |
| [4](img/Fig4.jpg) | TerL phylogeny and genomic features of jumbo phages | [PDF](figures/Fig4.pdf) · [Data](data/Fig4/) · [R code](script/Fig4/) |
| [5](img/Fig5.jpg) | Candidate resistance genes: genomic context and environmental distribution | [PDF](figures/Fig5.pdf) · [Data](data/Fig5/) · [R code](script/Fig5/) |
| [6](img/Fig6.jpg) | Eukaryotic DNA viruses and human-reference-associated sequences in urban environments | [PDF](figures/Fig6.pdf) · [Data](data/Fig6/) · [R code](script/Fig6/) |

## Supplementary figures

| Figure | Subject | Files |
| --- | --- | --- |
| [S1](img/FigS1.jpg) | Study workflow and catalogue characteristics | [PDF](figures/FigS1.pdf) · [Data](data/FigS1/) · [R code](script/FigS1/) |
| [S2](img/FigS2.jpg) | Environmental diversity and viral community composition | [PDF](figures/FigS2.pdf) · [Data](data/FigS2/) · [R code](script/FigS2/) |
| [S3](img/FigS3.jpg) | Geographic variation in the urban DNA virome | [PDF](figures/FigS3.pdf) · [Data](data/FigS3/) · [R code](script/FigS3/) |
| [S4](img/FigS4.jpg) | Host assignment and taxonomic resolution | [PDF](figures/FigS4.pdf) · [Data](data/FigS4/) · [R code](script/FigS4/) |
| [S5](img/FigS5.jpg) | Source representation and taxonomic allocation of TerL branch length | [PDF](figures/FigS5.pdf) · [Data](data/FigS5/) · [R code](script/FigS5/) |
| [S6](img/FigS6.jpg) | Environmental distribution and genomic features of selected jumbo-phage clades | [PDF](figures/FigS6.pdf) · [Data](data/FigS6/) · [R code](script/FigS6/) |
| [S7](img/FigS7.jpg) | Virus-bacterium shared loci and their genomic characteristics | [PDF](figures/FigS7.pdf) · [Data](data/FigS7/) · [R code](script/FigS7/) |

## Study workflow

[![Study workflow, Figure S1a](img/data_workflow.png)](figures/FigS1_a.pdf)

The scripts start with archived plotting tables, model predictions and vector coordinates. The upstream processing of raw sequencing reads is summarized in the [workflow](pipeline.md).
