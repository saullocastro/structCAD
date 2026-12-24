# Documentation: "make html" builds it in build/html. The project builds it with SPHINXOPTS=-W (warnings are errors).
SPHINXOPTS    =
SPHINXBUILD   = sphinx-build
BUILDDIR      = build

.PHONY: help clean html latexpdf linkcheck check

help:
	@echo "Please use \`make <target>' where <target> is one of"
	@echo "  html       to make standalone HTML files"
	@echo "  latexpdf   to make LaTeX files and run them through pdflatex"
	@echo "  linkcheck  to check all external links for integrity"
	@echo "  check      to check the docstrings and run their examples"
	@echo "  clean      to delete the built files"

clean:
	rm -rf $(BUILDDIR)/*

html linkcheck:
	$(SPHINXBUILD) -b $@ -d $(BUILDDIR)/doctrees $(SPHINXOPTS) source $(BUILDDIR)/$@

latexpdf:
	$(SPHINXBUILD) -M latexpdf source $(BUILDDIR) $(SPHINXOPTS)

check:
	python check_docs.py
