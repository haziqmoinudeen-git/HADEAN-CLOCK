export MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
.PHONY: validate results figures supplement manuscript all verify release
results:
	python analysis.py
validate: results
	python validate.py
	sha256sum -c --quiet 08_REPRODUCIBILITY/INPUTS.sha256
figures: results
	python publish_figures.py
supplement: results
	python supplement.py
	python claims.py
manuscript: figures
	python publication.py
	libreoffice -env:UserInstallation=file:///tmp/HC_article_$$PPID --headless --convert-to pdf --outdir 07_MANUSCRIPT 07_MANUSCRIPT/Article.docx 07_MANUSCRIPT/Cover.docx
	libreoffice -env:UserInstallation=file:///tmp/HC_supp_$$PPID --headless --convert-to pdf --outdir 06_SUPPLEMENTARY 06_SUPPLEMENTARY/Supplement.docx
all: supplement manuscript
	python validate.py --publication
verify:
	sha256sum -c --quiet 08_REPRODUCIBILITY/FINAL.sha256
release: all
	python package.py

.PHONY: site-check audit-grid
site-check:
	python exact_prediction.py
audit-grid:
	python check_grids.py
