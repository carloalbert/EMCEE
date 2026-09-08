#!/usr/bin/env python3
"""Render the actual vector PDF for visual review (requires pypdfium2)."""
import argparse
from pathlib import Path
import pypdfium2
p=argparse.ArgumentParser()
p.add_argument('directory',nargs='?',type=Path,default=Path('outputs/figure1_20260907'))
a=p.parse_args()
with pypdfium2.PdfDocument(a.directory/'figure1.pdf') as doc:
    doc[0].render(scale=3).to_pil().save(a.directory/'figure1.png')
