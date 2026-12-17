# Global Atlas of the Pan-Urban Virome (GPUV)

GPUV profiles the urban DNA virome across **12,082 sequencing runs**, **372 city labels** and **85 countries or regions**. The curated catalogue contains **22,494 viral operational taxonomic units (vOTUs)**.

## Workflow

```mermaid
flowchart TD
    A["Public metagenomes"] --> C["Read quality control and human read removal"]
    B["MetaSUB metagenomes"] --> C
    C --> D["Independent assembly by sample"]
    D --> E["Viral contig identification and quality assessment"]
    E --> F["Species-level clustering and curation"]
    F --> G["22,494 urban DNA virus vOTUs"]
    G --> H["Diversity and geographic distribution"]
    G --> I["Host associations and phage phylogeny"]
    G --> J["Gene annotations and environmental detection"]
    classDef result fill:#0c7279,color:#fff,stroke:#0c7279
    classDef stage fill:#eaf5f4,color:#143c48,stroke:#53969a
    class A,B,C,D,E,F,H,I,J stage
    class G result
```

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

- [`data/`](data/) contains the plotting inputs and [publication PDFs](data/masters/) for Figures 1–6.
- [`script/`](script/) contains the R scripts, the Python layout script and [run instructions](script/README.md).
- [`img/`](img/) contains the six previews linked above.
