.DEFAULT:
.SUFFIXES: .F .F90 .f90
.PHONY: depend

# ROOTDIR is where the first make is started
ROOTDIR := $(PWD)

# SRCDIR should be CURDIR without the ARCH part
SRCDIR := $(ROOTDIR)/$(MAKECMDGOALS)

VPATH := .:$(SRCDIR)

include $(ROOTDIR)/config/config.$(ARCH)

ifneq (,$(findstring conrad_rc,$(SRCDIR)))
SRCSCXX   := $(notdir $(wildcard $(SRCDIR)/*.cpp))
OBJSCXX   := $(addsuffix .o, $(basename $(SRCSCXX)))
else
SRCSCXX   := 
OBJSCXX   := 
endif

SRCSC   := $(notdir $(wildcard $(SRCDIR)/*.c))
SRCSF   := $(notdir $(wildcard $(SRCDIR)/*.F $(SRCDIR)/*.f))
SRCSF90 := $(notdir $(wildcard $(SRCDIR)/*.F90 $(SRCDIR)/*.f90))

OBJSC   := $(addsuffix .o, $(basename $(SRCSC)))
OBJSF   := $(addsuffix .o, $(basename $(SRCSF)))
OBJSF90 := $(addsuffix .o, $(basename $(SRCSF90)))

ifneq (,$(findstring conrad_rc,$(SRCDIR)))
OBJS :=  $(OBJSF90) $(OBJSF) $(OBJSC) $(OBJSCXX)
SRCS := $(SRCSF90) $(SRCSF) 
else
OBJS := $(OBJSF90) $(OBJSF) $(OBJSC) 
SRCS := $(SRCSF90) $(SRCSF) $(SRCSC) 
endif

TARGET := $(ROOTDIR)/$(ARCH)/lib/$(MAKECMDGOALS).a

$(MAKECMDGOALS): $(TARGET)
	

$(TARGET): $(OBJS)
	$(AR) $(ARFLAGS) $@ $?


ifneq (,$(findstring conrad_rc,$(SRCDIR)))
#    CXX=g++

%.o:  $(SRCDIR)/%.cpp
	$(CPP) $(CXXFLAGS)  $< $(*F)_pp.cpp
	${CXX}  $(CXXFLAGS) -c $<
endif

ifneq (,$(findstring conrad_rc,$(SRCDIR)))
%.o: %.c
	$(CC) $(CCFLAGS) -c $<
else
%.o: %.c
	$(CPP) $(CPPFLAGS)  $< $(*F)_pp.c
	$(CC) $(CCFLAGS) $(FREE) -c $(*F)_pp.c
	$(MV) $(*F)_pp.o $(*F).o
endif

%.o: %.F90
	$(CPP) $(CPPFLAGS) $< $(*F)_pp.f90
	$(FC) $(FCFLAGS) $(FREE) -c $(*F)_pp.f90
	$(MV) $(*F)_pp.o $(*F).o

%.o: %.f90
	$(CPP) $(CPPFLAGS) $< $(*F)_pp.f90
	$(FC) $(FCFLAGS) $(FREE) -c $(*F)_pp.f90
	$(MV) $(*F)_pp.o $(*F).o

%.o: %.F
	$(CPP) $(CPPFLAGS) $< $(*F)_pp.f
	$(FC) $(FCFLAGS) $(FIXED) -c $(*F)_pp.f
	$(MV) $(*F)_pp.o $(*F).o

%.o: %.f
	$(CPP) $(CPPFLAGS) $< $(*F)_pp.f
	$(FC) $(FCFLAGS) $(FIXED) -c $(*F)_pp.f
	$(MV) $(*F)_pp.o $(*F).o

depend dependencies.inc: $(SRCS)
	cd $(SRCDIR) ; $(ROOTDIR)/$(ARCH)/bin/depf90mod.x $(MODEXTS) -M . -M $(TOROOT)/mod -I $(TOROOT)/inc $(SRCS)
	$(MV) $(SRCDIR)/dependencies.inc .

-include dependencies.inc

# Extra dependencies for CONRAD-RC

ifneq (,$(findstring conrad_rc,$(SRCDIR)))
F_1 =$(SRCDIR)/insert/RadarSweepGeometry.cpp.h
F_2 =$(SRCDIR)/insert/RadarDataType.cpp.h
F_3 =$(SRCDIR)/insert/RadarData.cpp.h $(SRCDIR)/insert/Data_Data.cpp.h
F_4 =$(SRCDIR)/insert/RadarSweep.cpp.h $(SRCDIR)/insert/__ppi2hppi.cpp.h $(SRCDIR)/insert/Sweep_Data.cpp.h $(SRCDIR)/insert/Sweep_Sweep.cpp.h
F_5 =$(SRCDIR)/insert/RadarVolScan.cpp.h $(SRCDIR)/insert/VolScan_VolScan.cpp.h $(SRCDIR)/insert/VolScan_Sweep.cpp.h
F_6 =$(SRCDIR)/insert/RadarDataOutput.cpp.h $(SRCDIR)/insert/RadarDataOutput_VolScan.cpp.h
F_7 =$(SRCDIR)/insert/clssGnuPlot.cpp.h  $(SRCDIR)/insert/clssConrad.cpp.h
F_8 =$(SRCDIR)/insert/clssHorizontalProjection.cpp.h
F_9 =$(SRCDIR)/RadarClasses.h

$(SRCDIR)/RadarClasses.cpp: ${F_1} ${F_2} ${F_3} ${F_4} ${F_5} ${F_6} ${F_7} ${F_8} ${F_9}
	@touch $@

CPPH   :=  $(wildcard $(SRCDIR)/format/*.cpp.h)

$(SRCDIR)/readRD.cpp: $(CPPH) $(SRCDIR)/formattype.h $(SRCDIR)/formatname.h $(SRCDIR)/formatcase.h
	@touch  $@

endif

-include $(SRCDIR)/Makefile.qrk

