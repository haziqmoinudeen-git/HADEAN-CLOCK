export PYTHONPATH := src
export PYTHONDONTWRITEBYTECODE := 1
export OPENBLAS_NUM_THREADS := 1
export OMP_NUM_THREADS := 1
INPUTS ?= local-inputs
.PHONY: verify reproduce-tables reproduce-figures research-check
verify:
	sha256sum --quiet -c provenance/SHA256SUMS
	python workflows/results.py --check
	python -m unittest discover -s tests
	cd figures && python test_figures.py
reproduce-tables:
	mkdir -p build
	python workflows/historical/ledger/calculate.py
	python workflows/results.py
	python workflows/check_tables.py
reproduce-figures:
	cd figures && mkdir -p build && python draw.py
research-check:
	python workflows/inputs.py "$(INPUTS)"
