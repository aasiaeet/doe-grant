# =============================================================================
# Makefile for DOE Genesis Mission Phase I Proposal
# Targets: proposal, summary, all, clean
# =============================================================================

LATEXMK := latexmk -pdf -interaction=nonstopmode -halt-on-error

.PHONY: all proposal summary clean

all: proposal summary

proposal:
	$(LATEXMK) proposal.tex

summary:
	$(LATEXMK) project_summary.tex

clean:
	rm -f *.aux *.log *.bbl *.blg *.toc *.out *.fls *.fdb_latexmk *.synctex.gz
	rm -f appendices/*.aux appendices/*.log
