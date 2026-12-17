# Running the GPUV figure scripts

Use Windows with R 4.4.3, Cairo graphics and Arial Regular and Bold to match the reference output. The figure runner uses packages distributed with R. No network connection is needed after downloading the repository.

From the project root, choose one command.

```sh
Rscript --vanilla script/render.R
Rscript --vanilla script/render.R Fig2 FigS3
Rscript --vanilla script/render.R FigS7
```

The runner copies the chosen figure's scripts and inputs to a temporary directory and invokes a fresh R session. Each run replaces only the corresponding outputs in `build/`. Use `Fig1` to `Fig6` or `FigS1` to `FigS7` as identifiers. For Figure S7 the wrapper invokes `render_fixed.R` to reproduce the original sorting order.

## Inspect or modify one figure

Copy the **contents** of `script/Fig1/` and `data/Fig1/` into one empty working folder. The folder should contain `Fig1.R` and the subdirectory `data/`. In that folder run `Rscript --vanilla Fig1.R`. Other figures follow the same layout. Keep any helper scripts and the supplementary `source/` directory together with the inputs.

Standalone Figure 2 writes `Fig2_chord.pdf` and `Fig2_chord_300dpi.jpg`. The runner renames those files to `Fig2.pdf` and `Fig2_300dpi.jpg`. The three optional checks in Fig3, FigS5 and FigS6 write summary tables in their working folders. Use a copy if running them separately.

## Verification

The [comparison table](../checks.tsv) records comparisons with the archived figures. PDF comparison uses the decompressed drawing stream and page dimensions. JPEG comparison uses the SHA-256 digest of the 300 dpi output. Fonts, locale, graphics libraries and R versions can affect text metrics and JPEG encoding. The images in `img/` are for preview. Use the files in `figures/` for the original vector output.

[Return to the figure index](../README.md)
