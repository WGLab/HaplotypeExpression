"""Assemble Fig. 2 as vector PDF: a, b, then c/d with their shared legend."""
from pathlib import Path
import shutil
import subprocess
import sys
from pypdf import PdfReader, PdfWriter, Transformation

out = Path(__file__).resolve().parent
subprocess.run(["Rscript", str(out / "figure2bcdef.R")], check=True)
subprocess.run([sys.executable, str(out / 'figure2a.py')], check=True)
a = PdfReader(out / "figure2a.pdf").pages[0]
bcd = PdfReader(out / "figure2bcdef.pdf").pages[0]
width = float(bcd.mediabox.width)
margin = .25 * 72
scale = (width - 2 * margin) / float(a.mediabox.width)
a_height = float(a.mediabox.height) * scale
bcd_height = float(bcd.mediabox.height)
gap = .08 * 72
writer = PdfWriter()
page = writer.add_blank_page(width=width, height=bcd_height + gap + a_height + margin)
page.merge_page(bcd)
page.merge_transformed_page(a, Transformation().scale(scale).translate(margin, bcd_height + gap))
with (out / "figure2.pdf").open("wb") as handle:
    writer.write(handle)
renderer = shutil.which("pdftoppm") or "pdftoppm"
subprocess.run([renderer, "-png", "-singlefile", "-r", "150", str(out / "figure2.pdf"), str(out / "figure2")], check=True)
print("Saved figure2.pdf (vector) and figure2.png.")
