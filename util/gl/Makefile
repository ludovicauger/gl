#ARCH   := ibmecmwf

.DELETE_ON_ERROR:

ROOTDIR := $(PWD)

include $(ROOTDIR)/config/config.$(ARCH)

ifeq ($(ALADINFLAG),-DALADIN)
   GENLINK   := ala grb mod
ifeq ($(FLUXFLAG),-DFLUX)
   GLLINK    := flu xtr $(GENLINK)
else
   GLLINK    := xtr $(GENLINK)
endif
   ACADLINK  := acadfa ala
else
   GENLINK   := grb mod
   GLLINK    := xtr $(GENLINK)
endif

XTRLINK   := xtr $(GENLINK)
XTOOLLINK := sal $(GENLINK)

LIBSGEN   := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GENLINK))
LIBSGL    := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GLLINK))
LIBSACAD  := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(ACADLINK))
LIBSXTR   := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(XTRLINK))
LIBSXTOOL := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(XTOOLLINK))

default: gl fldextr obsextr domain_prop xtool

gl          : $(ROOTDIR)/$(ARCH)/bin/gl
fldextr     : $(ROOTDIR)/$(ARCH)/bin/fldextr
obsextr     : $(ROOTDIR)/$(ARCH)/bin/obsextr
acadfa      : $(ROOTDIR)/$(ARCH)/bin/acadfa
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
   GENDIRS :=  mod grb ala 
ifeq ($(FLUXFLAG),-DFLUX)
   GLDIRS := $(GENDIRS) flu xtr prg
else
   GLDIRS := $(GENDIRS) xtr prg
endif
    ACADDIRS := acadfa ala
else
   GENDIRS :=  mod grb
    GLDIRS := $(GENDIRS) xtr prg
endif
XTRDIRS    := $(GENDIRS) xtr prg
XTOOLDIRS  := $(GENDIRS) sal prg

GLLIBS    := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GLDIRS))
ACADLIBS  := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(ACADDIRS))
XTRLIBS   := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(XTRDIRS))
XTOOLLIBS := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(XTOOLDIRS))

$(GLLIBS): $(ROOTDIR)/$(ARCH)/bin/depf90mod.x ./$(ARCH)/lib 
	-$(MKDIR)  $(ARCH)/$(patsubst $(ROOTDIR)/$(ARCH)/lib/%.a,%,$@)
	$(MAKE) -C $(ARCH)/$(patsubst $(ROOTDIR)/$(ARCH)/lib/%.a,%,$@) -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

$(ACADLIBS): $(ROOTDIR)/$(ARCH)/bin/depf90mod.x ./$(ARCH)/lib 
	-$(MKDIR)  $(ARCH)/$(patsubst $(ROOTDIR)/$(ARCH)/lib/%.a,%,$@)
	$(MAKE) -C $(ARCH)/$(patsubst $(ROOTDIR)/$(ARCH)/lib/%.a,%,$@) -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

$(XTRLIBS): $(ROOTDIR)/$(ARCH)/bin/depf90mod.x ./$(ARCH)/lib 
	-$(MKDIR)  $(ARCH)/$(patsubst $(ROOTDIR)/$(ARCH)/lib/%.a,%,$@)
	$(MAKE) -C $(ARCH)/$(patsubst $(ROOTDIR)/$(ARCH)/lib/%.a,%,$@) -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

$(XTOOLLIBS): $(ROOTDIR)/$(ARCH)/bin/depf90mod.x ./$(ARCH)/lib 
	-$(MKDIR)  $(ARCH)/$(patsubst $(ROOTDIR)/$(ARCH)/lib/%.a,%,$@)
	$(MAKE) -C $(ARCH)/$(patsubst $(ROOTDIR)/$(ARCH)/lib/%.a,%,$@) -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

.PHONY : $(GLLIBS) $(ACADLIBS) $(XTRLIBS) $(XTOOLLIBS)

$(ROOTDIR)/$(ARCH)/bin/gl: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/gl.o $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/fldextr: $(ARCH) $(XTRLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/fldextr.o $(LIBSXTR) $(FALIB) $(LIBSXTR) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/htbextr: $(ARCH) $(XTRLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/htbextr.o $(LIBSXTR) $(FALIB) $(LIBSXTR) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/obsextr: $(ARCH) $(XTRLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/obsextr.o $(LIBSXTR) $(FALIB) $(LIBSXTR) $(EMOSLIB) $(LDFLAGS) -o $@

ifeq ($(ALADINFLAG),-DALADIN)
$(ROOTDIR)/$(ARCH)/bin/acadfa: $(ARCH) $(ACADLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/acadfa.o $(LIBSACAD) $(FALIB) $(LIBSACAD) $(EMOSLIB) $(LDFLAGS) -o $@
endif

$(ROOTDIR)/$(ARCH)/bin/xtool: $(ARCH) $(XTOOLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/xtool.o $(LIBSXTOOL) $(FALIB) $(LIBSXTOOL) $(FALIB) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/domain_prop: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/domain_prop.o $(LIBSGL) $(FALIB) $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(LDFLAGS) -o $@

$(ROOTDIR)/$(ARCH)/bin/dumpfld: $(ARCH) $(GLLIBS)
	$(LD) $(ROOTDIR)/$(ARCH)/prg/dumpfld.o $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(LDFLAGS) -o $@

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
