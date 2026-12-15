PYTHON ?= python3
PDFLATEX ?= pdflatex
SHELL := /bin/sh

.PHONY: all verify checks figures paper
all: verify

verify: checks figures paper

checks:
	$(PYTHON) -B checks/fields.py
	$(PYTHON) -B checks/moments.py
	$(PYTHON) -B checks/triangle.py

figures:
	@set -eu; tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; \
	cp paper/figures/geometry.py "$$tmp/"; \
	$(PYTHON) -B "$$tmp/geometry.py"; \
	cmp "$$tmp/paths.tex" paper/figures/paths.tex

paper:
	@set -eu; mkdir -p build; tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; \
	cp -R paper/. "$$tmp/"; \
	(cd "$$tmp"; export SOURCE_DATE_EPOCH=1797292303 TZ=Asia/Tokyo; \
	for pass in 1 2 3; do \
	    $(PDFLATEX) -interaction=nonstopmode -halt-on-error -file-line-error core.tex > "pass-$$pass.log" || { cat "pass-$$pass.log"; exit 1; }; \
	done); \
	cp "$$tmp/core.pdf" build/core.pdf; \
	cp "$$tmp/core.log" build/core.log; \
	printf '%s\n' 'Built build/core.pdf'
