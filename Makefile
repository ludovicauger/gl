# Allow definition of 'ARCH' from env var 'MYARCH'
ifneq ($(strip $(MYARCH)),)
  ARCH    := $(MYARCH)
else
  ARCH    := linuxgfortran
endif

# Allow definition of 'default:' target from env var 'MYDEFAULTAPPS'
DEFAULTAPPS := gl domain_prop fldextr xtool obsextr cluster tot_energy jbconv bufr2vobs
ifneq ($(strip $(MYDEFAULTAPPS)),)
  DEFAULTAPPS    := $(MYDEFAULTAPPS)
endif

ROOTDIR := $(PWD)

export ARCH ROOTDIR

include $(ROOTDIR)/config/config.$(ARCH)

.DELETE_ON_ERROR:

ifeq ($(NETCDFFLAG),-DUSE_NETCDF)
   GENLINK   := netcdf 
else
   GENLINK   := 
endif

ifeq ($(ALADINFLAG),-DALADIN)
   GENLINK   := ala $(GENLINK) grb mod
   GLLINK    := xtr $(GENLINK)
else
   GENLINK   := $(GENLINK) grb mod
   GLLINK    := xtr $(GENLINK)
endif

OBSXLINK  := xtr grb mod
XTOOLLINK := sal $(GENLINK)
CLULINK   := clu

LIBSGEN   := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GENLINK))
LIBSGL    := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GLLINK))
LIBSOBSX  := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(OBSXLINK))
LIBSXTOOL := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(XTOOLLINK))
LIBSCLU := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(CLULINK))

default: $(DEFAULTAPPS)

all: default

obs: obsextr bufr2vobs


clean:
	-$(RM) -rf $(ARCH)

GENLIBS   := mod grb 
OBSXLIBS  := mod xtr grb
CLULIBS   := clu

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

$(CLULIBS) $(GENLIBS): depf90mod.x ./$(ARCH)/lib 
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

$(GLLIBS): depf90mod.x ./$(ARCH)/lib $(GENLIBS)
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

$(XTOOLLIBS): depf90mod.x ./$(ARCH)/lib $(GENLIBS)
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@

prg : depf90mod.x ./$(ARCH)/lib mod
	test -d $(ARCH)/$@ || $(MKDIR) $(ARCH)/$@
	$(MAKE) -C $(ARCH)/$@ -f $(ROOTDIR)/makegl.mk ARCH=$(ARCH) TOROOT=.. $@


.PHONY : $(CLULIBS) $(GENLIBS) $(GLLIBS) $(XTOOLLIBS) prg

gl: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(FALIB) $(LIBSGL) $(GRIBLIB)" LD="$(LD)" DEPS="$+" $@

fldextr: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(LIBSXTR) $(FALIB) $(LIBSGL) $(GRIBLIB)" LD="$(LD)" DEPS="$+" $@

bufr2vobs: $(OBSXLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSOBSX) $(FALIB) $(GRIBLIB)" LD="$(LD)" DEPS="$+" $@

obsextr: $(OBSXLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSOBSX) $(FALIB) $(GRIBLIB)" LD="$(LD)" DEPS="$+" $@

xtool: $(GENLIBS) $(XTOOLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSXTOOL) $(FALIB) $(LIBSXTOOL) $(GRIBLIB)" LD="$(LD)" DEPS="$+" $@

domain_prop: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSGL) $(FALIB) $(LIBSGL) $(FALIB) $(LIBSGL) $(GRIBLIB)" LD="$(LD)" DEPS="$+" $@

cluster: $(CLULIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSCLU) $(GRIBLIB)" LD="$(LD)" DEPS="$+" $@

tot_energy: ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(GRIBLIB)" LD="$(LD)" DEPS="$+" $@

jbconv: ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(GRIBLIB)" LD="$(LD)" DEPS="$+" $@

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
