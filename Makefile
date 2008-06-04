#ARCH   := ibmecmwf

.DELETE_ON_ERROR:

ROOTDIR := $(PWD)

include $(ROOTDIR)/config/config.$(ARCH)

ifeq ($(ALADINFLAG),-DALADIN)
   GLLINK := flm sal acadfa flu xtr ala grb mod
   GLLINK_ACADFA := acadfa 
else
   GLLINK := sal xtr grb mod
endif

LIBSGL := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GLLINK))
LIBSACAD := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GLLINK_ACADFA))

ifeq ($(ALADINFLAG),-DALADIN)
   default: gl fldextr obsextr promelange domain_prop xtool
else
   default: gl fldextr obsextr domain_prop xtool
endif

gl          : $(ROOTDIR)/$(ARCH)/bin/gl
fldextr     : $(ROOTDIR)/$(ARCH)/bin/fldextr
obsextr     : $(ROOTDIR)/$(ARCH)/bin/obsextr
promelange  : $(ROOTDIR)/$(ARCH)/bin/promelange
acadfa      : $(ROOTDIR)/$(ARCH)/bin/acadfa
filediff    : $(ROOTDIR)/$(ARCH)/bin/filediff
xtool       : $(ROOTDIR)/$(ARCH)/bin/xtool     
dumpfld     : $(ROOTDIR)/$(ARCH)/bin/dumpfld
domain_prop : $(ROOTDIR)/$(ARCH)/bin/domain_prop
htbextr     : $(ROOTDIR)/$(ARCH)/bin/htbextr

clean: clean_gl allclean clean_arch

cleanwrk: cleanobj_gl cleanpp_gl

allclean: 
	$(MAKE) -C tools clean ARCH=$(ARCH) ROOTDIR=$(ROOTDIR)
	-$(RM) ./$(ARCH)/bin/*
	-$(RMDIR) ./$(ARCH)/bin
	-$(RM) ./$(ARCH)/lib/*
	-$(RMDIR) ./$(ARCH)/lib

clean_arch:
	-$(RMDIR) ./$(ARCH)

ifeq ($(ALADINFLAG),-DALADIN)
   GLDIRS := mod grb ala xtr flu acadfa sal flm prg
else
   GLDIRS := mod grb xtr sal prg
endif
GLLIBS := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GLDIRS))

$(GLLIBS): $(ROOTDIR)/$(ARCH)/bin/depf90mod.x ./$(ARCH)/lib 
	-$(MKDIR)  $(ARCH)/$(patsubst $(ROOTDIR)/$(ARCH)/lib/%.a,%,$@)
	$(MAKE) -C $(ARCH)/$(patsubst $(ROOTDIR)/$(ARCH)/lib/%.a,%,$@) -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

.PHONY : $(GLLIBS)

$(ROOTDIR)/$(ARCH)/bin/gl: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/gl.o $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/fldextr: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/fldextr.o $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/htbextr: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/htbextr.o $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/obsextr: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/obsextr.o $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(LDFLAGS) -o $@

ifeq ($(ALADINFLAG),-DALADIN)
$(ROOTDIR)/$(ARCH)/bin/acadfa: $(ARCH) $(GLLIBS_ACADFA) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/acadfa.o $(LIBSACAD) $(FALIB) $(LIBSACAD) $(MPILIB) $(EMOSLIB) $(LDFLAGS) -o $@
endif

$(ROOTDIR)/$(ARCH)/bin/xtool: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/xtool.o $(LIBSGL) $(FALIB) $(LIBSGL) $(FALIB) $(MPILIB) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/filediff: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/filediff.o $(LIBSGL) $(FALIB) $(LIBSGL) $(FALIB) $(MPILIB) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/domain_prop: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/domain_prop.o $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(LDFLAGS) $(FALIB) $(LIBSGL) $(EMOSLIB) -o $@

$(ROOTDIR)/$(ARCH)/bin/dumpfld: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/dumpfld.o $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/promelange: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/promelange.o $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(LDFLAGS) -o $@

clean_gl: cleanobj_gl cleanpp_gl
	-for dir in $(GLDIRS) ; do \
	$(RM) -rf $(ARCH)/$$dir ; \
	done ;

cleanobj_gl:
	-for dir in $(GLDIRS) ; do \
	$(RM) $(ARCH)/$$dir/*.o ; \
	done ;

cleanpp_gl:
	-for dir in $(GLDIRS) ; do \
	$(RM) $(ARCH)/$$dir/*_pp.* ; \
	done ;

# MISC tasks

./$(ARCH):
	-$(MKDIR) ./$(ARCH)
	-$(MKDIR) ./$(ARCH)/bin
	-$(MKDIR) ./$(ARCH)/lib

./$(ARCH)/bin: ./$(ARCH)
	-$(MKDIR) ./$(ARCH)/bin

./$(ARCH)/lib: ./$(ARCH)
	-$(MKDIR) ./$(ARCH)/lib

$(ROOTDIR)/$(ARCH)/bin/depf90mod.x: ./$(ARCH)
	$(MAKE) -C tools -f Makefile ARCH=$(ARCH) ROOTDIR=$(ROOTDIR) $(ROOTDIR)/$(ARCH)/bin/depf90mod.x
