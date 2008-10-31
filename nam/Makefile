.DELETE_ON_ERROR:

# Makefile for Harmonie namelists

# Possible dynamics options
DYNAMICS_OPTIONS = h nh
PHYSICS_OPTIONS  = aladin hirald alaro arome
SURFACE_OPTIONS  = old_surface surfex
    DFI_OPTIONS  = yes no

# Set flags depending on environment variables
ifeq ($(DFI),yes)
MDFI := dfi
else
MDFI := nodfi
endif

ifeq ($(DYNAMICS),nh)
 E927_DYNAMICS := e927_nh
 PP_DYNAMICS   := pp_nh
else
 E927_DYNAMICS :=
 PP_DYNAMICS   :=
endif


default : forecast e927 postpp canari minimization screening climate e927_surfex


# Task rules

forecast     : namelist_forecast_$(DYNAMICS)_$(MDFI)_$(PHYSICS)_$(SURFACE)
e927         : namelist_e927_$(DYNAMICS)_$(PHYSICS)
postpp       : namelist_pp_${DYNAMICS}_${PHYSICS}
canari       : namelist_canari
minimization : namelist_minimization
screening    : namelist_screening
climate      : namelist_climate
e927_surfex  : namelist_e927_surfex


# Namelist rules

namelist_forecast_$(DYNAMICS)_$(MDFI)_$(PHYSICS)_$(SURFACE) : empty.pm harmonie_namelists.pm
	./gen_namelist.pl host_specific mpp file dynamics $(DYNAMICS) $(MDFI) $(PHYSICS) $(SURFACE) > $@

namelist_e927_$(DYNAMICS)_$(PHYSICS) : empty.pm harmonie_namelists.pm
	./gen_namelist.pl host_specific mpp file fullpos $(E927_DYNAMICS) e927_${PHYSICS} > $@

namelist_pp_$(DYNAMICS)_$(PHYSICS) : empty.pm harmonie_namelists.pm
	./gen_namelist.pl host_specific mpp fullpos pp_default $(PP_DYNAMICS) pp_$(PHYSICS) -r NAMFPC > $@

namelist_e927_surfex : empty.pm harmonie_namelists.pm
	./gen_namelist.pl host_specific mpp file fullpos $(E927_DYNAMICS) e927_surfex > $@

namelist_canari : empty.pm harmonie_namelists.pm
	./gen_namelist.pl host_specific mpp canari > $@
	
namelist_screening : empty.pm harmonie_namelists.pm
	./gen_namelist.pl host_specific mpp screening > $@
	
namelist_minimization : empty.pm harmonie_namelists.pm
	./gen_namelist.pl host_specific mpp minimization > $@
	
namelist_climate : empty.pm harmonie_namelists.pm
	./gen_namelist.pl host_specific mpp climate > $@
	

all :
	for H in $(DYNAMICS_OPTIONS) ; do \
	for A in $(PHYSICS_OPTIONS)  ; do \
	for R in $(SURFACE_OPTIONS)  ; do \
	for M in $(DFI_OPTIONS)      ; do \
	$(MAKE) DYNAMICS=$$H PHYSICS=$$A SURFACE=$$R DFI=$$M default ; \
	done ; \
	done ; \
	done ; \
	done ; \


# Generate names

forecast_name     :
	echo namelist_forecast_$(DYNAMICS)_$(MDFI)_$(PHYSICS)_$(SURFACE)

e927_name         :
	echo namelist_e927_$(DYNAMICS)_$(PHYSICS)

Postpp_name       :
	echo namelist_pp_$(DYNAMICS)_$(PHYSICS)

e927_surfex_name  :
	echo namelist_e927_surfex

canari_name : 
	echo namelist_canari
	
screening_name : 
	echo namelist_screening
	
minimization_name : 
	echo namelist_minimization
	
climate_name : 
	echo namelist_climate
	

# Cleaning

allclean :
	for H in $(DYNAMICS_OPTIONS) ; do \
	for A in $(PHYSICS_OPTIONS)  ; do \
	for R in $(SURFACE_OPTIONS)  ; do \
	for M in $(DFI_OPTIONS)      ; do \
	$(MAKE) DYNAMICS=$$H PHYSICS=$$A SURFACE=$$R DFI=$$M clean ; \
	done ; \
	done ; \
	done ; \
	done ; \


clean :
	-rm -f namelist_forecast_$(DYNAMICS)_$(MDFI)_$(PHYSICS)_$(SURFACE)
	-rm -f namelist_e927_$(DYNAMICS)_$(PHYSICS)
	-rm -f namelist_pp_$(DYNAMICS)_$(PHYSICS)
	-rm -f namelist_e927_surfex
	-rm -f namelist_canari
	-rm -f namelist_screening
	-rm -f namelist_minimization
	-rm -f namelist_climate
