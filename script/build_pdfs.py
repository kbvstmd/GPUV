"""Reproduce the six GPUV main figures using R and the publication canvas sizes."""
from pathlib import Path
import argparse
import csv
import hashlib
import os
import shutil
import subprocess
import tempfile

import pymupdf as fitz

ROOT = Path(__file__).resolve().parents[1]
# Word insertion widths, in points. Scale the 22 pt text to 5.5 pt in print.
WIDTH = {1: 451.9, 2: 451.9, 3: 451.9, 4: 451.9, 5: 397.0, 6: 451.9}


def finish(source, out, n):
    """Apply the same PDF transform as the release layout script, then rasterize."""
    name = f"Fig{n}"
    with fitz.open(source) as doc:
        page = doc[0]
        w, h = page.rect.width, page.rect.height
        scale = WIDTH[n] * 22 / 5.5 / w
        data = page.read_contents()
        ref = page.get_contents()[0]
        page.set_mediabox(fitz.Rect(0, 0, w * scale, h * scale))
        prefix = ("q %.10f 0 0 %.10f %.10f %.10f cm\n" %
                  (scale, scale, 0, 0)).encode()
        doc.update_stream(ref, prefix + data + b"\nQ\n")
        page.set_contents(ref)
        doc.reload_page(page)
        doc.set_metadata({"title": name, "subject": "DNA Virome | Arial"})
        doc.save(out / (name + ".pdf"), garbage=1, deflate=True)
    with fitz.open(out / (name + ".pdf")) as doc:
        pix = doc[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
        pix.set_dpi(300, 300)
        pix.save(out / (name + ".jpg"), jpg_quality=97)


def render(n, rscript, out):
    name = f"Fig{n}"
    group = f"Fig_{n}"
    out.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(prefix="gpuv-") as tmp:
        work = Path(tmp)
        shutil.copytree(ROOT / "data" / group, work / "data",
                        ignore=shutil.ignore_patterns("README.md"))
        for r in (ROOT / "script" / group).glob("*.R"):
            shutil.copyfile(r, work / r.name)
        env = {k: v for k, v in os.environ.items() if not k.startswith("LC_")}
        env["LANG"] = "en"
        subprocess.run([rscript, "--vanilla", name + ".R"], cwd=work, env=env, check=True)
        pdf = "Fig2_chord.pdf" if n == 2 else name + ".pdf"
        finish(work / pdf, out, n)
    with fitz.open(ROOT / "data" / "masters" / (group + "_CNS.pdf")) as ref, \
            fitz.open(out / (name + ".pdf")) as result:
        pdf_ok = ref[0].rect == result[0].rect and ref[0].read_contents() == result[0].read_contents()
    digest = hashlib.sha256((out / (name + ".jpg")).read_bytes()).hexdigest()
    with (ROOT / "data" / "checks.tsv").open(encoding="utf8") as f:
        expected = {row["figure"]: row["jpeg_sha256"] for row in csv.DictReader(f, delimiter="\t")}
    jpg_ok = digest == expected[name]
    print(f"{name}: PDF content match = {pdf_ok}, JPEG SHA-256 match = {jpg_ok}", flush=True)
    return pdf_ok and jpg_ok


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rscript", default="Rscript", help="Rscript executable")
    parser.add_argument("--fig", type=int, choices=list(WIDTH), nargs="+", default=list(WIDTH))
    parser.add_argument("--check", action="store_true", help="Exit with an error on a reference mismatch")
    args = parser.parse_args()
    matches = [render(i, args.rscript, ROOT / "build") for i in dict.fromkeys(args.fig)]
    if args.check and not all(matches):
        raise SystemExit("Reference mismatch. Check the R, Cairo, Arial and PyMuPDF versions.")
