all: writeup

.PHONY: all writeup test audit
writeup: design.pdf

design.pdf: design.tex
	pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error $<
	pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error $<
	pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error $<

test:
	sage -python -m unittest discover -s tests -v

audit:
	sage -python audit/reproduce.py
	sage -python audit/local_bounds.py

