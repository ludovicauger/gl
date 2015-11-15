ARCHu    := linuxgfortran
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

#OBSXLINK  := xtr grb mod
#XTOOLLINK := sal $(GENLINK)

#LIBSGEN   := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(GENLINK))
LIBSCLINFO := $(ROOTDIR)/$(ARCH)/lib.a
#LIBSOBSX  := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(OBSXLINK))
#LIBSXTOOL := $(patsubst %,$(ROOTDIR)/$(ARCH)/lib/%.a,$(XTOOLLINK))

#default: gl fldextr obsextr domain_prop xtool
default: getcloudinfo

all: default

clean:
	-$(RM) -rf $(ARCH)

GENLIBS   := mod grb 
OBSXLIBS  := mod xtr grb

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

.PHONY : $(GENLIBS) $(GLLIBS) $(XTOOLLIBS) prg

getcloudinfo: $(GENLIBS) $(GLLIBS) ./$(ARCH)/prg
	$(MAKE) -C $(ARCH)/prg -f $(ROOTDIR)/makeexe.mk LIBS="$(LIBSCLINFO) $(FALIB) $(LIBSCLINFO) $(GRIBLIB)" LD="$(LD)" DEPS="$+" $@

# MISC tasks
./$(ARCH):
	test -d $@ || $(MKDIR) $@

./$(ARCH)/bin: ./$(ARCH)
	test -d $@ || $(MKDIR) $@

./$(ARCH)/lib: ./$(ARCH)
	test -d $@ || $(MKDIR) $@

./$(ARCH)/prg: ./$(ARCH) ./$(ARCH)/bin prg
	test -d $@ || $(MKDIR) $@
