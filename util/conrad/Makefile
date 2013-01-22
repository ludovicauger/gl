ARCH    := linuxgfortran.rc
ROOTDIR := $(PWD)

export ARCH ROOTDIR

DEFAULTTARGETS := conrad_main conrad_mfbufr_readwrite conrad_dummy conrad_custom conrad_patterns conrad_hotpixelwriter_cartesian_Z

ifneq (,$(findstring CONRAD_RC,$(CENTREFLAGS)))
DEFAULTTARGETS := conrad_main
endif

include $(ROOTDIR)/config/config.$(ARCH)

.DELETE_ON_ERROR:

GENLINK := mod

ifneq (,$(findstring METIE,$(CENTREFLAGS)))
   GENLINK    := conrad-metie $(GENLINK)
endif

ifneq (,$(findstring USE_HDF5,$(CENTREFLAGS)))
   GENLINK    := hdf5 $(GENLINK)
endif

ifneq (,$(findstring CONRAD_RC,$(CENTREFLAGS)))
   GENLINK    := conrad_rc $(GENLINK)
endif


LIBSGEN   := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GENLINK))


default: info $(DEFAULTTARGETS) $(MYDEFAULTTARGETS)

info:
	@echo "Building targets: $(DEFAULTTARGETS) $(MYDEFAULTTARGETS)"

clean:
	-$(RM) -rf $(ARCH)

GENLIBS   := mod
ifneq (,$(findstring METIE,$(CENTREFLAGS)))
   GENLIBS    := $(GENLIBS) conrad-metie
endif

ifneq (,$(findstring USE_HDF5,$(CENTREFLAGS)))
   GENLIBS    := $(GENLIBS) hdf5
endif

ifneq (,$(findstring CONRAD_RC,$(CENTREFLAGS)))
   GENLIBS    := $(GENLIBS) conrad_rc 
   LIBSGEN   :=
endif

$(GENLIBS): depf90mod.x ./$(ARCH)/lib 
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makecon.mk ARCH=$(ARCH) TOROOT=.. $@

prg : depf90mod.x ./$(ARCH)/lib mod
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makecon.mk ARCH=$(ARCH) TOROOT=.. $@

.PHONY : $(GENLIBS) prg
.PHONY: doc TAGS tags

conrad_main: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

conrad_mfbufr_readwrite: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

conrad_mfbufrpol_readwrite: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

conrad_patterns: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

conrad_custom: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

conrad_dummy: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

conrad_hotpixelwriter_cartesian_Z: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

prorad2bufrcart512: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

prorad2prorad: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

proradpol2bufrpol: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

minimalistic: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@


hdf2prorad: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

aemetconrad: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

conrad_testdatetime: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

testreshape: $(GENLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGEN) $(EXTLIBS)" LD="$(LD)" DEPS="$+" $@

doc: 
	doxygen build-doc/conrad.doxygen
	$(MAKE) -C doc-built/latex
	cp doc-built/latex/refman.pdf doc/conrad-refman.pdf

tags: TAGS
TAGS:
	find mod/  hdf5/ conrad_rc/ prg/ -iname '*.f90' |ctags --fortran-kinds=+i -e -L- 

# MISC tasks
./$(ARCH):
	test -d $@ || $(MKDIR) $@

./$(ARCH)/bin: ./$(ARCH)
	test -d $@ || $(MKDIR) $@

./$(ARCH)/lib: ./$(ARCH)
	test -d $@ || $(MKDIR) $@

./$(ARCH)/prg: ./$(ARCH) ./$(ARCH)/bin prg
	test -d $@ || $(MKDIR) $@

depf90mod.x: ./$(ARCH)/bin
	$(MAKE) -C tools -f Makefile ARCH=$(ARCH) ROOTDIR=$(ROOTDIR) $(ROOTDIR)/$(ARCH)/bin/depf90mod.x

