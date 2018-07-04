ARCH    :=
ROOTDIR := $(PWD)
CONFIGFILE := $(ROOTDIR)/config/config.$(ARCH)

include $(CONFIGFILE)

TARGETS := RadarDAbyFA VC4LETKF 

default: info $(TARGETS)

info:
	@echo "Building targets: $(TARGETS)"

GENLIBS := modules operabufr io raddec qc mpi odb geotr obop cls fldalgn util nr ver greenf jbsrc

$(TARGETS): ./$(ARCH)/bin $(GENLIBS)
	test -d $(ARCH)/main || $(MKDIR) $(ARCH)/main
	cp main/Makefile $(ARCH)/main/
	cp main/$@.* $(ARCH)/main/
	$(MAKE) -C $(ARCH)/main ARCH=$(ARCH) ROOTDIR=$(ROOTDIR) CONFIGFILE=$(CONFIGFILE) $@

$(GENLIBS): ./$(ARCH)/lib ./$(ARCH)/mod
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	cp -r $@/* $(ARCH)/$@/
	rm -f ./$(ARCH)/mpi/DistributeSPFields.F90 ./$(ARCH)/mpi/GatherSPFields.f90 ./$(ARCH)/mpi/GatherFields.f90 
	rm -f ./$(ARCH)/io/ReadPseudoOB.f90 ./$(ARCH)/io/ReadPseudoOB.f90.old
	rm -f ./$(ARCH)/jbsrc/gslw2fftAutoCov.c
	$(MAKE) -C $(ARCH)/$@ ARCH=$(ARCH) ROOTDIR=$(ROOTDIR) CONFIGFILE=$(CONFIGFILE) default


.PHONY: $(GENLIBS)

./$(ARCH):
	test -d $@ || $(MKDIR) $@

./$(ARCH)/lib: ./$(ARCH)
	test -d $@ || $(MKDIR) $@

./$(ARCH)/mod: ./$(ARCH)
	test -d $@ || $(MKDIR) $@

./$(ARCH)/bin: ./$(ARCH)
	test -d $@ || $(MKDIR) $@

