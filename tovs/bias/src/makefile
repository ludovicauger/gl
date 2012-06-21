# Make file for tov bias codes.
#
ABS = $(SCRATCH)/bin
OBJ = $(SCRATCH)/lib/$(ARCH)

all:        biasprep newrt biassele biasscan biascor combine calcf2 \
            colour_pltrad analysis ctrend biasconv radstat radstat_1dvar obscount \
            new_biassele new_biasscan new_biascor new_biasconv new_ctrend

biasprep:	$(OBJ)/mod_rad_bias.o $(OBJ)/biasprep.o
			epcf90 -o $(ABS)/biasprep $(OBJ)/biasprep.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/biasprep.o:	mod_rad_bias.f90 biasprep.f90
			epcf90 -c biasprep.f90
			mv biasprep.o $(OBJ)

cycle_cort:	$(OBJ)/mod_rad_bias.o $(OBJ)/cycle_cort.o
			epcf90 -o $(ABS)/cycle_cort $(OBJ)/cycle_cort.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/cycle_cort.o:	mod_rad_bias.f90 cycle_cort.f90
			epcf90 -c cycle_cort.f90
			mv cycle_cort.o $(OBJ)

biasprep_anal:	$(OBJ)/mod_rad_bias.o $(OBJ)/biasprep_anal.o
			epcf90 -o $(ABS)/biasprep_anal $(OBJ)/biasprep_anal.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/biasprep_anal.o:	mod_rad_bias.f90 biasprep_anal.f90
			epcf90 -c biasprep_anal.f90
			mv biasprep_anal.o $(OBJ)

$(OBJ)/mod_rad_bias.o:	mod_rad_bias.f90
			epcf90 -c mod_rad_bias.f90
			mv mod_rad_bias.o $(OBJ)

newrt:		$(OBJ)/mod_rad_bias.o $(OBJ)/newrt.o $(OBJ)/rttov.o
			epcf90 -o $(ABS)/newrt $(OBJ)/newrt.o $(OBJ)/rttov.o $(OBJ)/mod_rad_bias.o \
					$(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/newrt.o:	newrt.f90
			epcf90 -c newrt.f90
			mv newrt.o $(OBJ)

newrt_132:		$(OBJ)/mod_rad_bias.o $(OBJ)/newrt_132.o $(OBJ)/rttov40.o
			epcf90 -o $(ABS)/newrt_132 $(OBJ)/newrt_132.o $(OBJ)/rttov40.o $(OBJ)/mod_rad_bias.o \
					$(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/newrt_132.o:	newrt_132.f90
			epcf90 -c newrt_132.f90
			mv newrt_132.o $(OBJ)

newrt_meto:		$(OBJ)/mod_rad_bias.o $(OBJ)/newrt_meto.o $(OBJ)/rttov.o
			epcf90 -o $(ABS)/newrt_meto $(OBJ)/newrt_meto.o $(OBJ)/rttov.o $(OBJ)/mod_rad_bias.o \
					$(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/newrt_meto.o:	newrt_meto.f90
			epcf90 -c newrt_meto.f90
			mv newrt_meto.o $(OBJ)

newrt_meto_132:		$(OBJ)/mod_rad_bias.o $(OBJ)/newrt_meto_132.o $(OBJ)/rttov40.o
			epcf90 -o $(ABS)/newrt_meto_132 $(OBJ)/newrt_meto_132.o $(OBJ)/rttov40.o $(OBJ)/mod_rad_bias.o \
					$(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/newrt_meto_132.o:	newrt_meto_132.f90
			epcf90 -c newrt_meto_132.f90
			mv newrt_meto_132.o $(OBJ)

$(OBJ)/rttov.o:	rttov.F
			epcf90 -c -r8 -i4 rttov.F
			mv rttov.o $(OBJ)

$(OBJ)/rttov40.o:	rttov40.F
			epcf90 -c -r8 -i4 rttov40.F
			mv rttov40.o $(OBJ)

radstat_1dvar:	$(OBJ)/mod_rad_bias.o $(OBJ)/radstat_1dvar.o
			epcf90 -o $(ABS)/radstat_1dvar $(OBJ)/radstat_1dvar.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/radstat_1dvar.o:	mod_rad_bias.f90 radstat_1dvar.f90
			epcf90 -c radstat_1dvar.f90
			mv radstat_1dvar.o $(OBJ)

merge_bias:	$(OBJ)/mod_rad_bias.o $(OBJ)/merge_bias.o
			epcf90 -o $(ABS)/merge_bias $(OBJ)/merge_bias.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/merge_bias.o:	mod_rad_bias.f90 merge_bias.f90
			epcf90 -c merge_bias.f90
			mv merge_bias.o $(OBJ)

biasdump:	$(OBJ)/mod_rad_bias.o $(OBJ)/biasdump.o
			epcf90 -o $(ABS)/biasdump $(OBJ)/biasdump.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/biasdump.o:	mod_rad_bias.f90 biasdump.f90
			epcf90 -c biasdump.f90
			mv biasdump.o $(OBJ)

merge_two:	$(OBJ)/mod_rad_bias.o $(OBJ)/merge_two.o
			epcf90 -o $(ABS)/merge_two $(OBJ)/merge_two.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/merge_two.o:	mod_rad_bias.f90 merge_two.f90
			epcf90 -c merge_two.f90
			mv merge_two.o $(OBJ)

merge_sel:	$(OBJ)/mod_rad_bias.o $(OBJ)/merge_sel.o
			epcf90 -o $(ABS)/merge_sel $(OBJ)/merge_sel.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/merge_sel.o:	mod_rad_bias.f90 merge_sel.f90
			epcf90 -c merge_sel.f90
			mv merge_sel.o $(OBJ)

merge_raddep:	$(OBJ)/merge_raddep.o
			epcf90 -o $(ABS)/merge_raddep $(OBJ)/merge_raddep.o  -lX11 -lm -F77

$(OBJ)/merge_raddep.o:	merge_raddep.f90
			epcf90 -c merge_raddep.f90
			mv merge_raddep.o $(OBJ)

sel_raddep:	$(OBJ)/sel_raddep.o
			epcf90 -o $(ABS)/sel_raddep $(OBJ)/sel_raddep.o  -lX11 -lm -F77

$(OBJ)/sel_raddep.o:	sel_raddep.f90
			epcf90 -c sel_raddep.f90
			mv sel_raddep.o $(OBJ)

biassele:	$(OBJ)/mod_rad_bias.o $(OBJ)/biassele.o
			epcf90 -o $(ABS)/biassele $(OBJ)/biassele.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/biassele.o:	mod_rad_bias.f90 biassele.f90
			epcf90 -c biassele.f90
			mv biassele.o $(OBJ)

new_biassele:	$(OBJ)/mod_rad_bias.o $(OBJ)/new_biassele.o
			epcf90 -o $(ABS)/new_biassele $(OBJ)/new_biassele.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/new_biassele.o:	mod_rad_bias.f90 new_biassele.f90
			epcf90 -c new_biassele.f90
			mv new_biassele.o $(OBJ)

biasscan:	$(OBJ)/mod_rad_bias.o $(OBJ)/biasscan.o
			epcf90 -o $(ABS)/biasscan $(OBJ)/biasscan.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/biasscan.o:	mod_rad_bias.f90 biasscan.f90
			epcf90 -c biasscan.f90
			mv biasscan.o $(OBJ)

new_biasscan:	$(OBJ)/mod_rad_bias.o $(OBJ)/new_biasscan.o
			epcf90 -o $(ABS)/new_biasscan $(OBJ)/new_biasscan.o $(OBJ)/mod_rad_bias.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/new_biasscan.o:	mod_rad_bias.f90 new_biasscan.f90
			epcf90 -c new_biasscan.f90
			mv new_biasscan.o $(OBJ)

biascor:	$(OBJ)/mod_rad_bias.o $(OBJ)/biascor.o $(OBJ)/calcf2.o
			epcf90 -o $(ABS)/biascor $(OBJ)/biascor.o $(OBJ)/mod_rad_bias.o \
                      $(OBJ)/calcf2.o $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/biascor.o:	mod_rad_bias.f90 biascor.f90
			epcf90 -c biascor.f90
			mv biascor.o $(OBJ)

new_biascor:	$(OBJ)/mod_rad_bias.o $(OBJ)/new_biascor.o $(OBJ)/regress_one.o $(OBJ)/pred_conv.o
			epcf90 -o $(ABS)/new_biascor $(OBJ)/new_biascor.o $(OBJ)/mod_rad_bias.o \
                      $(OBJ)/regress_one.o $(OBJ)/pred_conv.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77 -lnag

$(OBJ)/new_biascor.o:	mod_rad_bias.f90 new_biascor.f90
			epcf90 -c new_biascor.f90
			mv new_biascor.o $(OBJ)

combine:	$(OBJ)/combine.o $(OBJ)/calcf2.o
			epcf90 -o $(ABS)/combine $(OBJ)/combine.o $(OBJ)/calcf2.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/combine.o:	combine.f90
			epcf90 -c -r8 -i4 combine.f90
			mv combine.o $(OBJ)

$(OBJ)/calcf2.o:	calcf2.f
			epcf90 -c -r8 -i4 calcf2.f
			mv calcf2.o $(OBJ)

$(OBJ)/pred_conv.o:	pred_conv.f90
			epcf90 -c pred_conv.f90
			mv pred_conv.o $(OBJ)

$(OBJ)/regress_one.o:	regress_one.f90
			epcf90 -c -r8 -i4 regress_one.f90
			mv regress_one.o $(OBJ)

pltrad:		$(OBJ)/mod_rad_bias.o $(OBJ)/pltrad.o $(OBJ)/analysis.o
			epcf90 -o $(ABS)/pltrad $(OBJ)/pltrad.o $(OBJ)/mod_rad_bias.o \
                   $(OBJ)/analysis.o $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/pltrad.o:	mod_rad_bias.f90 pltrad.f90
			epcf90 -c pltrad.f90
			mv pltrad.o $(OBJ)

colour_pltrad:		$(OBJ)/mod_rad_bias.o $(OBJ)/colour_pltrad.o $(OBJ)/analysis.o
			epcf90 -o $(ABS)/colour_pltrad $(OBJ)/colour_pltrad.o $(OBJ)/mod_rad_bias.o \
                   $(OBJ)/analysis.o $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/colour_pltrad.o:	mod_rad_bias.f90 colour_pltrad.f90
			epcf90 -c colour_pltrad.f90
			mv colour_pltrad.o $(OBJ)

geostat_pltrad:		$(OBJ)/mod_rad_bias.o $(OBJ)/geostat_pltrad.o $(OBJ)/analysis.o
			epcf90 -o $(ABS)/geostat_pltrad $(OBJ)/geostat_pltrad.o $(OBJ)/mod_rad_bias.o \
                   $(OBJ)/analysis.o $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/geostat_pltrad.o:	mod_rad_bias.f90 geostat_pltrad.f90
			epcf90 -c geostat_pltrad.f90
			mv geostat_pltrad.o $(OBJ)

goes_pltrad:		$(OBJ)/mod_rad_bias.o $(OBJ)/goes_pltrad.o $(OBJ)/analysis.o
			epcf90 -o $(ABS)/goes_pltrad $(OBJ)/goes_pltrad.o $(OBJ)/mod_rad_bias.o \
                   $(OBJ)/analysis.o $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/goes_pltrad.o:	mod_rad_bias.f90 goes_pltrad.f90
			epcf90 -c goes_pltrad.f90
			mv goes_pltrad.o $(OBJ)

$(OBJ)/analysis.o:	analysis.f
			f77 -c -r8 -i4 analysis.f
			mv analysis.o $(OBJ)

ctrend:		$(OBJ)/ctrend.o
			f77 -o $(ABS)/ctrend $(OBJ)/ctrend.o \
                   $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm

$(OBJ)/ctrend.o:	ctrend.f
			f77 -c ctrend.f
			mv ctrend.o $(OBJ)

new_ctrend:		$(OBJ)/new_ctrend.o
			epcf90 -o $(ABS)/new_ctrend $(OBJ)/new_ctrend.o \
                   $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -F77

$(OBJ)/new_ctrend.o:	new_ctrend.f90
			epcf90 -c new_ctrend.f90
			mv new_ctrend.o $(OBJ)

biasconv:	$(OBJ)/biasconv.o
			epcf90 -o $(ABS)/biasconv $(OBJ)/biasconv.o \
                   $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm

$(OBJ)/biasconv.o:	biasconv.f90
			epcf90 -c -r8 -i4 biasconv.f90
			mv biasconv.o $(OBJ)

new_biasconv:	$(OBJ)/new_biasconv.o
			epcf90 -o $(ABS)/new_biasconv $(OBJ)/new_biasconv.o \
                   $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm

$(OBJ)/goes_biasconv.o:	goes_biasconv.f90
			epcf90 -c -r8 -i4 goes_biasconv.f90
			mv goes_biasconv.o $(OBJ)

goes_biasconv:	$(OBJ)/goes_biasconv.o
			epcf90 -o $(ABS)/goes_biasconv $(OBJ)/goes_biasconv.o \
                   $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm

$(OBJ)/new_biasconv.o:	new_biasconv.f90
			epcf90 -c -r8 -i4 new_biasconv.f90
			mv new_biasconv.o $(OBJ)

radstat:	$(OBJ)/radstat.o
			epcf90 -o $(ABS)/radstat $(OBJ)/radstat.o

$(OBJ)/radstat.o:	radstat.f90
			epcf90 -c radstat.f90
			mv radstat.o $(OBJ)

obscount:	$(OBJ)/obscount.o
			epcf90 -o $(ABS)/obscount $(OBJ)/obscount.o

$(OBJ)/obscount.o:	obscount.f90
			epcf90 -c obscount.f90
			mv obscount.o $(OBJ)

clean:		
			\rm $(OBJ)/*.o
