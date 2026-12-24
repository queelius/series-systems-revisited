# make         figures and tables from the saved 2023 data and the saved rerun (about 10 seconds, base R only)
# make check   fast seeded checks of the simulation code (about 10 seconds, needs a C compiler)
# make full    the whole rerun, then the figures (about 2.5 hours on 3 cores; CORES=8 make full uses 8)

RSCRIPT ?= Rscript
CORES   ?= 3
export CORES
export OPENBLAS_NUM_THREADS = 1
export OMP_NUM_THREADS = 1

.PHONY: all check full code clean
all:
	mkdir -p figures
	$(RSCRIPT) analysis/saved.R
	$(RSCRIPT) analysis/rerun.R
	$(RSCRIPT) analysis/figures.R

code:
	cd simulate && R CMD SHLIB weibull_series.c

check: code
	$(RSCRIPT) simulate/check.R

# Output goes to work/ in one file per setting; a file that exists is not computed again.
full: code
	$(RSCRIPT) simulate/study.R fits 1 2000
	$(RSCRIPT) simulate/study.R starts 1 1000 4,6,7,10,14
	$(RSCRIPT) simulate/study.R intervals 1 500
	$(RSCRIPT) simulate/study.R intervals 501 1000 4,5,6,10,14
	$(RSCRIPT) simulate/collect.R
	$(RSCRIPT) simulate/example.R
	$(RSCRIPT) simulate/claims.R
	$(MAKE) all

clean:
	rm -f simulate/*.o simulate/*.so simulate/*.dll
