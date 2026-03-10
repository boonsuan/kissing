PYTHON ?= python3

.PHONY: verify data paper all clean

verify:
	$(PYTHON) code/verify_k19.py

data:
	$(PYTHON) code/verify_k19.py --write-data

paper:
	cd paper && pdflatex -interaction=nonstopmode improved_kissing_number_19d.tex >/dev/null
	cd paper && pdflatex -interaction=nonstopmode improved_kissing_number_19d.tex >/dev/null

all: verify paper

clean:
	rm -f paper/*.aux paper/*.log paper/*.out paper/*.toc
