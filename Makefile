all: test

.PHONY: all test audit

test:
	sage -python -m unittest discover -s tests -v

audit:
	sage -python audit/reproduce.py
	sage -python audit/local_bounds.py

