CROSS_CC ?= aarch64-linux-gnu-gcc
QEMU     ?= qemu-aarch64-static
CFLAGS  = -march=armv8.5-a+memtag -O2 -static

all: build run analyze tables

build: mte_lab
mte_lab: src/mte_lab.c
	$(CROSS_CC) $(CFLAGS) $< -o $@

run: mte_lab
	QEMU=$(QEMU) python3 src/run_experiments.py

analyze:
	python3 src/analyze.py

tables:
	python3 src/make_tables.py

report: tables
	cd report && pdflatex -interaction=nonstopmode report.tex && pdflatex -interaction=nonstopmode report.tex

clean:
	rm -f mte_lab
	rm -rf results/raw

.PHONY: all build run analyze tables report clean
