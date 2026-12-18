# Reproduce Figures 1–6

Run the following commands from the root of the downloaded repository. The reference environment was Windows, R 4.4.3 with Cairo, Arial Regular and Bold, and Python with PyMuPDF 1.27.2. The plotting scripts use the packages distributed with R.

```sh
python -m pip install -r script/requirements.txt
python script/build_pdfs.py
```

To rebuild just one figure, use `python script/build_pdfs.py --fig 2`. For multiple figures, use `--fig 1 2 3`. If Rscript is outside the system path, add `--rscript "path/to/Rscript.exe"`.

## Script directory

| Path | Contents |
| --- | --- |
| [`Fig_1/`](Fig_1/) | Urban catalogue and reference overlap |
| [`Fig_2/`](Fig_2/) | Diversity and viral sharing |
| [`Fig_3/`](Fig_3/) | Predicted host associations |
| [`Fig_4/`](Fig_4/) | TerL phylogeny and jumbo phages |
| [`Fig_5/`](Fig_5/) | Candidate resistance genes |
| [`Fig_6/`](Fig_6/) | Eukaryotic DNA viruses |
| [`build_pdfs.py`](build_pdfs.py) | Run R, size the PDFs and export JPEGs |
| [`requirements.txt`](requirements.txt) | Python dependency for PDF layout |
| [`METHODS.md`](METHODS.md) | Analysis notes for each main figure |

## Outputs

Each figure produces a vector PDF and a 300 dpi JPEG in `build/`. The script tests the PDF drawing stream and page size, then checks the JPEG SHA-256 digest. Add `--check` to report a nonzero exit status for any mismatch. Font substitution and different rendering libraries can change the output.

## R source files

The runner stages each set of inputs under `data/` in a temporary working directory. To run the R step manually, copy the contents of `script/Fig_1/` into a new directory, copy `data/Fig_1/` into that directory as `data/`, and run `Rscript --vanilla Fig1.R` there. Use the matching number for the other figures. Figure 2 uses `Fig2_chord.pdf` as its intermediate file.

The R output is the intermediate artwork. The Python layout step applies the final page dimensions and exports the JPEG. The [PDF masters](../data/masters/) are used only for verification.

[Input index](../data/README.md) · [Figure methods](METHODS.md)
