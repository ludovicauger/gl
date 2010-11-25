ARCH    := ecgate
ROOTDIR := $(PWD)

export ARCH ROOTDIR

include $(ROOTDIR)/config/config.$(ARCH)

.DELETE_ON_ERROR:

ifeq ($(ALADINFLAG),-DALADIN)
   GENLINK   := ala grb mod
ifeq ($(FLUXFLAG),-DFLUX)
   GLLINK    := flu xtr $(GENLINK)
else
   GLLINK    := xtr $(GENLINK)
endif
   ACADLINK  := aca ala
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

all: default htbextr acadfa2d acadfa3d dumpfld

clean:
	-$(RM) -rf $(ARCH)

GENLIBS   := mod grb 
XTRLIBS   := xtr
ifeq ($(ALADINFLAG),-DALADIN)
ifeq ($(FLUXFLAG),-DFLUX)
   GLLIBS := flu ala xtr
else
   GLLIBS := ala xtr
   XTOOLLIBS  := sal ala
endif
else
   GLLIBS := xtr
   XTOOLLIBS  := sal 
endif

ACADLIBS   := aca

$(GENLIBS): depf90mod.x ./$(ARCH)/lib 
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

$(GLLIBS): depf90mod.x ./$(ARCH)/lib $(GENLIBS)
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

$(ACADLIBS): depf90mod.x ./$(ARCH)/lib $(GENLIBS)
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

$(XTRLIBS): depf90mod.x ./$(ARCH)/lib $(GENLIBS)
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

$(XTOOLLIBS): depf90mod.x ./$(ARCH)/lib $(GENLIBS)
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

.PHONY : $(GENLIBS) $(GLLIBS) $(ACADLIBS) $(XTRLIBS) $(XTOOLLIBS)

gl: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

fldextr: $(GENLIBS) $(XTRLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSXTR) $(FALIB) $(LIBSXTR) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

htbextr: $(GENLIBS) $(XTRLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

obsextr: $(GENLIBS) $(XTRLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSXTR) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

ifeq ($(ALADINFLAG),-DALADIN)
acadfa2d: $(ACADLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSACAD) $(FALIB) $(LIBSACAD) $(FALIB) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

acadfa3d: $(ACADLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSACAD) $(FALIB) $(LIBSACAD) $(FALIB) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@
endif

xtool: $(GENLIBS) $(XTOOLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSXTOOL) $(FALIB) $(LIBSXTOOL) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

domain_prop: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(FALIB) $(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

dumpfld: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

# MISC tasks
./$(ARCH):
	test -d $@ || $(MKDIR) $@

./$(ARCH)/bin: ./$(ARCH)
	test -d $@ || $(MKDIR) $@

./$(ARCH)/lib: ./$(ARCH)
	test -d $@ || $(MKDIR) $@

./$(ARCH)/prg: ./$(ARCH) ./$(ARCH)/bin
	test -d $@ || $(MKDIR) $@

depf90mod.x: ./$(ARCH)/bin
	$(MAKE) -C tools -f Makefile ARCH=$(ARCH) ROOTDIR=$(ROOTDIR) $(ROOTDIR)/$(ARCH)/bin/depf90mod.x
