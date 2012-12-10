ARCH    := linuxgfortran
ROOTDIR := $(PWD)
export ARCH ROOTDIR

include $(ROOTDIR)/config/config.$(ARCH)

.DELETE_ON_ERROR:

ifeq ($(NETCDFFLAG),-DUSE_NETCDF)
   GENLINK   := netcdf 
   ACADLINK  := netcdf
else
   GENLINK   := 
   ACADLINK  := 
endif


ifeq ($(ALADINFLAG),-DALADIN)
   GENLINK   := ala $(GENLINK) grb mod
   GLLINK    := xtr $(GENLINK)
   ACADLINK  := aca $(ACADLINK) ala
else
   GENLINK   := $(GENLINK) grb mod
   GLLINK    := xtr $(GENLINK)
endif

OBSXLINK  := xtr grb
XTOOLLINK := sal $(GENLINK)

LIBSGEN   := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GENLINK))
LIBSGL    := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GLLINK))
LIBSACAD  := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(ACADLINK))
LIBSOBSX  := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(OBSXLINK))
LIBSXTOOL := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(XTOOLLINK))

ifeq ($(ALADINFLAG),-DALADIN)
default: gl fldextr obsextr domain_prop xtool create_forcing 
else
default: gl fldextr obsextr domain_prop xtool
endif

all: default htbextr acadfa2d acadfa3d dumpfld

clean:
	-$(RM) -rf $(ARCH)

GENLIBS   := mod grb 
OBSXLIBS  := xtr grb

ifeq ($(NETCDFFLAG),-DUSE_NETCDF)
   GLLIBS := netcdf xtr
else
   GLLIBS := xtr
endif
ifeq ($(ALADINFLAG),-DALADIN)
   GLLIBS := ala $(GLLIBS)
   XTOOLLIBS  := sal ala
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

$(XTOOLLIBS): depf90mod.x ./$(ARCH)/lib $(GENLIBS)
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

prg : depf90mod.x ./$(ARCH)/lib mod
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@


.PHONY : $(GENLIBS) $(GLLIBS) $(ACADLIBS) $(XTOOLLIBS) prg

gl: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(NCLIB)" LD="$(LD)" DEPS="$+" $@

ifeq ($(ALADINFLAG),-DALADIN)
create_forcing: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB) $(NCLIB)" LD="$(LD)" DEPS="$+" $@
endif

fldextr: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

htbextr: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(FALIB) $(LIBSGL) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

obsextr: $(OBSXLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSOBSX) $(EMOSLIB)" LD="$(LD)" DEPS="$+" $@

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

./$(ARCH)/prg: ./$(ARCH) ./$(ARCH)/bin prg
	test -d $@ || $(MKDIR) $@

depf90mod.x: ./$(ARCH)/bin
	$(MAKE) -C tools -f Makefile ARCH=$(ARCH) ROOTDIR=$(ROOTDIR) $(ROOTDIR)/$(ARCH)/bin/depf90mod.x
