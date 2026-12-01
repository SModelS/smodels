## Makefile for the CalcHEP interface (calchep2slha).
## CalcHEP is fetched and built automatically in calchep_<version>/
## (version in 'calchepversion'), as for pythia8.
## To use another, already compiled, CalcHEP installation:
##     make CALCHEP=/path/to/calchep

CALCHEPVER    := $(shell ./installer.py -v)
LOCAL_CALCHEP := $(CURDIR)/calchep_$(CALCHEPVER)
CALCHEP       ?= $(LOCAL_CALCHEP)
CALCHEP       := $(abspath $(CALCHEP))

CLIB = $(CALCHEP)/lib
LIBS = $(CLIB)/dynamic_me.a $(CLIB)/dynamic_vp.a $(CLIB)/libSLHAplus.a $(CLIB)/num_c.a \
       $(CLIB)/serv.a $(CLIB)/ntools.a $(CLIB)/dummy.a $(CLIB)/sqme_aux.so
INC  = -I$(CALCHEP)/c_source -I$(CALCHEP)/include -I.
SRC  = calchep2slha.c hadronXsec.c

all: calchep2slha

version:
	@echo $(CALCHEPVER)

install_calchep:
ifeq ($(CALCHEP),$(LOCAL_CALCHEP))
	./installer.py
else
	@echo "using external CalcHEP in $(CALCHEP)"
endif

## compiler and flags are taken from the CalcHEP installation (FlagsForSh)
calchep2slha: $(SRC) hadronXsec.h install_calchep .PHONY
	. $(CALCHEP)/FlagsForSh && $$CC $$CFLAGS -O2 $(INC) -o $@ $(SRC) $(LIBS) $$LX11 $$lDL -lm -lpthread

run:
	./calchep2slha -m $(CALCHEP)/models -n 4 -p examples/IDM_params.dat -o IDM.slha

help:
	./calchep2slha -h

clean:
	rm -rf calchep2slha calchep_$(CALCHEPVER) calchep_*.tgz calchep2slha_work IDM.slha

.PHONY:
