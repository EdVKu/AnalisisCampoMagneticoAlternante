#!/bin/bash
rm -f TesisUNAM.aux TesisUNAM.bbl TesisUNAM.blg TesisUNAM.log TesisUNAM.out TesisUNAM.toc TesisUNAM.lof TesisUNAM.lot TesisUNAM.pdf
pdflatex TesisUNAM.tex
bibtex TesisUNAM.aux
pdflatex TesisUNAM.tex
pdflatex TesisUNAM.tex
