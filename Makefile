texwfiles=$(wildcard *.texw)
pyfiles=$(patsubst %.texw,%.py,$(texwfiles))
pdffiles=$(patsubst %.texw,%.pdf,$(texwfiles)) design.pdf

all: pdfs pys

pys: $(pyfiles)

pdfs: $(pdffiles)

.PHONY: all pys pdfs writeup test audit
writeup: design.pdf

design.pdf: design.tex
	pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error $<
	pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error $<
	pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error $<

test: pys
	sage -python -m unittest discover -s tests -v

audit: pys
	sage -python audit/reproduce.py
	sage -python audit/local_bounds.py

%.py: %.texw
	ptangle $<

%.tex: %.texw
	pweave -f texminted $<

%.pdf: %.tex
	pdflatex -shell-escape $<
	pdflatex -shell-escape $<

