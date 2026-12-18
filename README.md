# Global Atlas of the Pan-Urban Virome (GPUV)

GPUV profiles the urban DNA virome across **12,082 sequencing runs**, **372 city labels** and **85 countries or regions**. The curated catalogue contains **22,494 viral operational taxonomic units (vOTUs)**.

## Workflow

<p align="center">
  <a href="img/data_workflow.png"><img src="img/data_workflow.png" width="65%" alt="Figure S1a. From urban metagenomes to 22,494 curated vOTUs"></a>
</p>

*Figure S1a. From urban metagenomes to the curated DNA virus catalogue.*

See the [pipeline](pipeline.md) for the study workflow and the [main-figure methods](script/METHODS.md) for the individual comparisons.

## Primary software applications

| Stage | Tools |
| --- | --- |
| Read quality control and human read removal | fastp, Bowtie 2 |
| Metagenome assembly | MEGAHIT, metaSPAdes |
| Viral contig identification and quality assessment | geNomad, DeepVirFinder, CheckV |
| Read mapping and abundance estimation | Bowtie 2, SAMtools, CoverM |
| Host and lifestyle prediction | iPHoP, BACPHLIP |
| Figure drawing and page layout | R, Cairo, Python, PyMuPDF |

## Main figures

| Figure | Content |
| --- | --- |
| [Figure 1](img/Fig_1.png) | Catalogue geography, assembly lengths, accumulation and reference overlap |
| [Figure 2](img/Fig_2.png) | Viral diversity and sharing across environments and cities |
| [Figure 3](img/Fig_3.png) | Predicted phage–host associations and environmental enrichment |
| [Figure 4](img/Fig_4.png) | TerL phylogeny and genomic features of jumbo phages |
| [Figure 5](img/Fig_5.png) | Candidate resistance genes, genomic context and environmental distribution |
| [Figure 6](img/Fig_6.png) | Eukaryotic DNA viruses and human reference associations |

## Reproduce the figures

- [`data/`](data/) — Plotting tables and [vector PDFs](data/masters/).
- [`script/`](script/) — R scripts, PDF export and [run instructions](script/README.md).
- [`img/`](img/) — Main figure previews and the study workflow.
