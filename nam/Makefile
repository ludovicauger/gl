.DELETE_ON_ERROR:

#
# Makefile for Harmonie namelists
# 
# Note that some variables in the namelists are still
# added/changed/removed in the scripts themselves
#

# Set flags depending on environment variables

ifeq ($(DYNAMICS),nh)
 E927_DYNAMICS := e927_nh
 PP_DYNAMICS   := pp_nh
else
 E927_DYNAMICS :=
 PP_DYNAMICS   :=
endif

ifeq ($(SURFACE),surfex)
 PP_SURFACE   := pp_surfex
else
 PP_SURFACE   :=
endif

ifeq ($(PHYSICS),arome)
 PHYSICS_OPTIONS   := $(PHYSICS) $(MASS_FLUX_SCHEME)
else
 PHYSICS_OPTIONS   := $(PHYSICS)
endif

# Misc

ifeq ($(PHYSICS),aladin)
ifeq ($(DYNAMICS),h)
 EXTRA_FORECAST_OPTIONS := vfe
endif
endif

default : forecast e927 postpp canari minimization screening screening_coldstart climate e927_surfex dfi minim4d screen4d traj4d e401 e501 oulan


# Task rules

dfi              : namelist_dfi
forecast         : namelist_forecast
e927             : namelist_e927
postpp           : namelist_pp
oulan            : namelist_oulan
canari           : namelist_canari
minimization     : namelist_minimization
screening        : namelist_screening
screening_coldstart   : namelist_screening_coldstart
climate          : namelist_climate
e927_surfex      : namelist_e927_surfex
minim4d          : namelist_minim4d 
screen4d         : namelist_screen4d 
traj4d           : namelist_traj4d
e501             : namelist_e501
e401             : namelist_e401

# Namelist rules
# The order of aruments is important!

namelist_dfi : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file dynamics $(DYNAMICS) $(PHYSICS_OPTIONS) $(SURFACE) $(EXTRA_FORECAST_OPTIONS) dfi > $@

namelist_forecast : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file dynamics $(DYNAMICS) $(PHYSICS_OPTIONS) $(SURFACE) $(EXTRA_FORECAST_OPTIONS) > $@

namelist_e927 : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file fullpos e927 $(E927_DYNAMICS) e927_${PHYSICS} > $@

namelist_e401 : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file TLAD_tests e401 > $@

namelist_e501 : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file TLAD_tests > $@

namelist_pp : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp fullpos pp_default $(PP_DYNAMICS) $(PP_SURFACE) pp_$(PHYSICS) -r NAMFPC > $@

namelist_e927_surfex : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file fullpos e927 $(E927_DYNAMICS) e927_surfex > $@

namelist_oulan : harmonie_namelists.pm
	./gen_namelist.pl oulan > $@

namelist_canari : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file canari $(PHYSICS)_canari $(EXTRA_FORECAST_OPTIONS) > $@

namelist_screening : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file screening varbc $(PHYSICS)_screening $(EXTRA_FORECAST_OPTIONS) > $@

namelist_screening_coldstart : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file screening varbc_coldstart  $(PHYSICS)_screening $(EXTRA_FORECAST_OPTIONS) > $@ 

namelist_minimization : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file varbc minimization $(PHYSICS)_minimization $(EXTRA_FORECAST_OPTIONS) > $@

namelist_climate : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp climate > $@

namelist_screen4d : empty.pm harmonie_namelists.pm 
	./gen_namelist.pl global host_specific mpp file varbc screening dynamics $(DYNAMICS) $(PHYSICS)_screening $(EXTRA_FORECAST_OPTIONS) screen4d > $@

namelist_minim4d : empty.pm harmonie_namelists.pm
	./gen_namelist.pl global host_specific mpp file varbc minimization dynamics $(DYNAMICS) $(PHYSICS)_minimization $(EXTRA_FORECAST_OPTIONS) minim4d > $@

namelist_traj4d : empty.pm harmonie_namelists.pm   
	./gen_namelist.pl global host_specific mpp file varbc dynamics $(DYNAMICS) $(PHYSICS_OPTIONS) $(SURFACE) $(EXTRA_FORECAST_OPTIONS) traj4d > $@  

# Cleaning

clean :
	-rm -f namelist_dfi
	-rm -f namelist_forecast
	-rm -f namelist_e927
	-rm -f namelist_pp
	-rm -f namelist_e927_surfex
	-rm -f namelist_canari
	-rm -f namelist_oulan
	-rm -f namelist_screening
	-rm -f namelist_screening_coldstart
	-rm -f namelist_minimization
	-rm -f namelist_climate
	-rm -f namelist_screen4d 
	-rm -f namelist_minim4d 
	-rm -f namelist_traj4d
	-rm -f namelist_e401
	-rm -f namelist_e501 
