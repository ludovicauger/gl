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

ifeq ($(SURFEXOUTPUT),small)
 EXTRA_SFX_OPTIONS := sfx_output_small
else
 EXTRA_SFX_OPTIONS := 
endif

ifeq ($(CISBA),2-L)
 ISBA_TYPE := 2L
endif
ifeq ($(CISBA),3-L)
 ISBA_TYPE := 3L
endif

# MUSC
ifeq ($(DOMAIN),MUSC)
 EXTRA_FORECAST_OPTIONS := $(EXTRA_FORECAST_OPTIONS) musc
endif

default : forecast e927 postpp canari minimization screening screening_coldstart climate e927_surfex dfi minim4d screen4d traj4d e401 e501 oulan sfx_pgd sfx_prep sfx_dfi sfx_forecast sfx_oi_main sfx_ekf_main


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
sfx_pgd          : namelist_sfx_pgd
sfx_prep         : namelist_sfx_prep
sfx_dfi          : namelist_sfx_dfi
sfx_forecast     : namelist_sfx_forecast
sfx_oi_main      : namelist_sfx_oi_main
sfx_ekf_main     : namelist_sfx_ekf_main

# Namelist rules
# The order of aruments is important!

namelist_dfi : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file dynamics $(DYNAMICS) $(PHYSICS_OPTIONS) $(SURFACE) $(EXTRA_FORECAST_OPTIONS) dfi > $@

namelist_forecast : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file dynamics $(DYNAMICS) $(PHYSICS_OPTIONS) $(SURFACE) $(EXTRA_FORECAST_OPTIONS) > $@

namelist_e927 : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file fullpos e927 $(E927_DYNAMICS) e927_${PHYSICS} > $@

namelist_e401 : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file TLAD_tests e401 > $@

namelist_e501 : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file TLAD_tests > $@

namelist_pp : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp fullpos pp_default $(PP_DYNAMICS) $(PP_SURFACE) pp_$(PHYSICS) -r NAMFPC > $@

namelist_e927_surfex : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file fullpos e927 $(E927_DYNAMICS) e927_surfex > $@

namelist_oulan : harmonie_namelists.pm
	./gen_namelist.pl -n harmonie_namelists.pm oulan > $@

namelist_canari : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file canari $(PHYSICS)_canari $(EXTRA_FORECAST_OPTIONS) > $@

namelist_screening : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file screening varbc $(PHYSICS)_screening $(EXTRA_FORECAST_OPTIONS) > $@

namelist_screening_coldstart : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file screening varbc_coldstart  $(PHYSICS)_screening $(EXTRA_FORECAST_OPTIONS) > $@ 

namelist_minimization : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file varbc minimization $(PHYSICS)_minimization $(EXTRA_FORECAST_OPTIONS) > $@

namelist_climate : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp climate > $@

namelist_screen4d : empty.pm harmonie_namelists.pm 
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file varbc screening dynamics $(DYNAMICS) $(PHYSICS_OPTIONS) $(PHYSICS)_screening $(SURFACE) $(EXTRA_FORECAST_OPTIONS) screen4d > $@

namelist_minim4d : empty.pm harmonie_namelists.pm
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file varbc minimization dynamics $(DYNAMICS) $(PHYSICS_OPTIONS) $(PHYSICS)_minimization $(SURFACE) $(EXTRA_FORECAST_OPTIONS) minim4d > $@

namelist_traj4d : empty.pm harmonie_namelists.pm   
	./gen_namelist.pl -n empty.pm -n harmonie_namelists.pm global host_specific mpp file varbc dynamics $(DYNAMICS) $(PHYSICS_OPTIONS) $(SURFACE) $(EXTRA_FORECAST_OPTIONS) traj4d > $@  

namelist_sfx_pgd : surfex_namelists.pm
	./gen_namelist.pl -n surfex_namelists.pm isba_$(ISBA_TYPE) isba_pgd pgd $(PHYSICS)_pgd > $@

namelist_sfx_prep : surfex_namelists.pm
	./gen_namelist.pl -n surfex_namelists.pm isba_prep prep $(PHYSICS)_prep > $@

namelist_sfx_dfi : surfex_namelists.pm
	./gen_namelist.pl -n surfex_namelists.pm isba_forecast forecast $(PHYSICS)_forecast $(EXTRA_SFX_OPTIONS) > $@

namelist_sfx_forecast : surfex_namelists.pm
	./gen_namelist.pl -n surfex_namelists.pm isba_forecast forecast $(PHYSICS)_forecast $(EXTRA_SFX_OPTIONS) > $@

namelist_sfx_oi_main : surfex_namelists.pm
	./gen_namelist.pl -n surfex_namelists.pm oi_main > $@

namelist_sfx_ekf_main : surfex_namelists.pm
	./gen_namelist.pl -n surfex_namelists.pm isba isba_$(ISBA_TYPE) isba_forecast forecast ekf_main > $@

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
	-rm -f namelist_sfx_pgd
	-rm -f namelist_sfx_prep
	-rm -f namelist_sfx_dfi
	-rm -f namelist_sfx_forecast
	-rm -f namelist_sfx_ekf_main
	-rm -f namelist_sfx_oi_main
