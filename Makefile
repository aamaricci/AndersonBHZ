EXE=Abhz_2d
FC=mpif90
PLAT=gnu
DIREXE=$(HOME)/.bin
SPECTRUM_SCRIPT=python/merge_spectrum_stats.py

#NO NEED TO CHANGE DOWN HERE, only expert mode.
#########################################################################
foo_ := $(shell pkg-config --exists scifor && echo yes || echo no)
ifneq ($(foo_),yes)
$(error ERROR: scifor is not installed or loaded)
endif
foo_ := $(shell pkg-config --exists dmft_tools && echo yes || echo no)
ifneq ($(foo_),yes)
$(error ERROR: dmft_tools is not installed or loaded)
endif
#foo_ := $(shell pkg-config --exists edipack && echo yes || echo no)
#ifneq ($(foo_),yes)
#$(error ERROR: edipack is not installed or loaded)
#endif

GLOB_INC+=$(shell pkg-config --cflags dmft_tools scifor)
GLOB_LIB+=$(shell pkg-config --libs   dmft_tools scifor)
#SCALAPACK_BLACS_LIB?=
LCM_LIBS=${GLOB_LIB}
#ifneq ($(strip $(SCALAPACK_BLACS_LIB)),)
#LCM_LIBS=$(filter-out -lmkl_blacs_intelmpi_lp64,${GLOB_LIB}) $(SCALAPACK_BLACS_LIB)
#endif


ifeq ($(PLAT),intel)
FFLAG=-O3 -ftz
DFLAG=-p -O0 -g
AFLAG=-p -O0 -g -fpe0 -warn -warn errors -debug extended -traceback -check all,noarg_temp_created
endif

ifeq ($(PLAT),gnu)
FFLAG = -ffree-line-length-none -w  -fallow-argument-mismatch -O2
OFLAG = -O3 -ffast-math -march=native -funroll-loops -ffree-line-length-none
DFLAG = -w -O0 -p -g -fimplicit-none -Wsurprising  -Waliasing -fwhole-file -fcheck=all -pedantic -fbacktrace -ffree-line-length-none
AFLAG = -w -O0 -p -g  -fbacktrace -fwhole-file -fcheck=all -fbounds-check -fsanitize=address -fdebug-aux-vars -Wall -Waliasing -Wsurprising -Wampersand -Warray-bounds -Wc-binding-type -Wcharacter-truncation -Wconversion -Wdo-subscript -Wfunction-elimination -Wimplicit-interface -Wimplicit-procedure -Wintrinsic-shadow -Wintrinsics-std -Wno-align-commons -Wno-overwrite-recursive -Wno-tabs -Wreal-q-constant -Wunderflow -Wunused-parameter -Wrealloc-lhs -Wrealloc-lhs-all -Wfrontend-loop-interchange -Wtarget-lifetime
endif


##$ REVISION SOFTWARE VARIABLES
REV=$(shell git rev-parse HEAD)
VER = 'character(len=41),parameter :: revision = "$(REV)"' > revision.inc

ifeq ($(BRANCH),_master)
BRANCH=
endif

TB_OBJS = COMMON.o TB_BUILD.o TB_SOLVE.o TB_LOCALIZER.o TB_LCM.o TB_DRIVERS.o
OBJS = $(TB_OBJS) BHZ_SPECTRA.o


F2PY=f2py

##$ Extends the implicit support of the Makefile to .f90 files
.SUFFIXES: .f90

define colorecho
	@tput setaf $2
	@tput bold
	@echo $1
	@tput sgr0
endef



all: FLAG:=${FFLAG}
all: ${OBJS}
all: compile


debug: FLAG:=${DFLAG}
debug: ${OBJS}
debug: compile





compile: tb tb_km mf spectrum lcm lcm_km born
	@echo ""
	@echo "Done"
	@echo ""

# Model-specific entry points share both driver procedures.
.PHONY: tb tb_km km lcm lcm_km lcm-postprocess test_km
km: tb_km
lcm-postprocess: lcm
tb tb_km lcm lcm_km test_km: FLAG:=$(FFLAG)

tb: $(TB_OBJS)
	$(FC) $(TB_OBJS) $(FLAG) drivers/$(EXE).f90 -o $(DIREXE)/$(EXE) $(GLOB_INC) $(GLOB_LIB)

tb_km: $(TB_OBJS)
	$(FC) $(TB_OBJS) $(FLAG) drivers/km_2d.f90 -o $(DIREXE)/km_2d $(GLOB_INC) $(GLOB_LIB)

lcm: $(TB_OBJS)
	$(FC) $(TB_OBJS) $(FLAG) drivers/lcm_$(EXE).f90 -o $(DIREXE)/lcm_$(EXE) $(GLOB_INC) $(LCM_LIBS)

lcm_km: $(TB_OBJS)
	$(FC) $(TB_OBJS) $(FLAG) drivers/lcm_km_2d.f90 -o $(DIREXE)/lcm_km_2d $(GLOB_INC) $(LCM_LIBS)

test_km: $(TB_OBJS)
	$(FC) $(TB_OBJS) $(FLAG) drivers/test_km.f90 -o $(DIREXE)/test_km_Abhz_2d $(GLOB_INC) $(LCM_LIBS)

mf:FLAG:=${FFLAG}
mf: ${OBJS}
mf:
	@echo ""
	$(call colorecho,"compiling mf_$(EXE).f90 ", 3)
	$(FC) ${OBJS} $(FLAG) drivers/mf_$(EXE).f90 -o $(DIREXE)/mf_$(EXE) ${GLOB_INC} ${GLOB_LIB}
	$(call colorecho,"created mf_$(EXE) in  $(DIREXE)", 1)

spectrum:FLAG:=${FFLAG}
spectrum: ${OBJS}
spectrum:
	@echo ""
	$(call colorecho,"compiling spectrum_$(EXE).f90 ", 3)
	$(FC) ${OBJS} $(FLAG) drivers/spectrum_$(EXE).f90 -o $(DIREXE)/spectrum_$(EXE) ${GLOB_INC} ${GLOB_LIB}
	$(call colorecho,"created spectrum_$(EXE) in  $(DIREXE)", 1)
	install -m 755 $(SPECTRUM_SCRIPT) $(DIREXE)/merge_spectrum_stats.py
	$(call colorecho,"installed merge_spectrum_stats.py in $(DIREXE)", 1)


# Lattice Born, self-consistent Born, and single-site CPA driver.
born:FLAG:=${FFLAG}
born: ${OBJS} BHZ_BORN.o
born:
	@echo ""
	$(call colorecho,"compiling born_$(EXE).f90 ", 3)
	$(FC) ${OBJS} BHZ_BORN.o $(FLAG) drivers/born_$(EXE).f90 -o $(DIREXE)/born_$(EXE) ${GLOB_INC} ${GLOB_LIB}
	$(call colorecho,"created born_$(EXE) in $(DIREXE)", 1)

dmft:FLAG:=${FFLAG}
dmft: ${OBJS}
dmft:
	@echo ""
	$(call colorecho,"compiling dmft_$(EXE).f90 ", 3)
	$(FC) ${OBJS} $(FLAG) drivers/dmft_$(EXE).f90 -o $(DIREXE)/dmft_$(EXE) ${GLOB_INC} ${GLOB_LIB}
	$(call colorecho,"created dmft_$(EXE) in  $(DIREXE)", 1)





data:FLAG:=${FFLAG}
data: ${OBJS}
	@echo ""
	$(call colorecho,"compiling data_analysis codes", 3)
	$(FC) ${OBJS} $(FLAG) post-process/get_data_$(EXE).f90 -o $(DIREXE)/get_data_$(EXE) ${GLOB_INC} ${GLOB_LIB}
	$(FC) ${OBJS} $(FLAG) post-process/get_gf_$(EXE).f90 -o $(DIREXE)/get_gf_$(EXE) ${GLOB_INC} ${GLOB_LIB}
	$(call colorecho,"created data analysis codes in  $(DIREXE)", 1)

clean:
	@echo "Cleaning:"
	@rm -f *.mod *.o *~
#	@rm -fv  $(DIREXE)/*$(EXE)

.f90.o:
	$(FC) $(FLAG) -c $< ${GLOB_INC}

TB_BUILD.o: COMMON.o
TB_SOLVE.o: COMMON.o
BHZ_SPECTRA.o: COMMON.o TB_BUILD.o
TB_LOCALIZER.o: COMMON.o
TB_DRIVERS.o: TB_BUILD.o TB_SOLVE.o TB_LCM.o TB_LOCALIZER.o
TB_LCM.o: COMMON.o TB_BUILD.o TB_SOLVE.o
BHZ_BORN.o: COMMON.o

version:
	@echo $(VER)


#########################################################################
