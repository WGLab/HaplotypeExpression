"""Build gain panels and assemble Figure 1 from vector PDFs.
Run with the analysis Python environment; Rscript and pdftoppm must be on PATH.
Panel d/e sources remain figure1de.R.
"""
from pathlib import Path
import subprocess
import sys
import shutil
from pypdf import PdfReader, PdfWriter, Transformation
out=Path(__file__).resolve().parent
for script in ['figure1a.py','figure1_lr_gain.py','figure1_sr_gain.py','figure1_gain_rows.py']:
    subprocess.run([sys.executable,str(out/script)],check=True)
subprocess.run(['Rscript',str(out/'figure1de.R')],check=True)
width=16*72

def assemble(names,destination):
    pages=[PdfReader(out/name).pages[0] for name in names]
    heights=[float(p.mediabox.height)*width/float(p.mediabox.width) for p in pages]
    writer=PdfWriter(); page=writer.add_blank_page(width=width,height=sum(heights))
    y=sum(heights)
    for p,h in zip(pages,heights):
        y-=h
        scale=width/float(p.mediabox.width)
        page.merge_transformed_page(p,Transformation().scale(scale).translate(0,y))
    with (out/destination).open('wb') as handle: writer.write(handle)
assemble(['figure1bc_gain.pdf','figure1de.pdf'],'figure1bcde.pdf')
assemble(['figure1a.pdf','figure1bc_gain.pdf','figure1de.pdf'],'figure1.pdf')
renderer=shutil.which('pdftoppm') or 'pdftoppm'
subprocess.run([renderer,'-png','-singlefile','-r','100',str(out/'figure1.pdf'),str(out/'figure1')],check=True)
print('Saved Figure 1.')
