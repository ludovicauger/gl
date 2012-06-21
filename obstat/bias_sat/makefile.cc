# Make file for NOAA/DMSP/METEOSAT bias codes.
#
ABS = $(SCRATCH)/bin
OBJ = $(SCRATCH)/lib/$(ARCH)
f90 = f90

all:		cycle_biasprep_1c   cycle_biasprep_ssmi cycle_biasprep_meteo \
            cycle_biassele_1c \
            cycle_scan_1c add_scan_1c calc_scan_1c \
            cycle_bias_1c add_bias_1c calc_bias_1c \
            biasconv_1c  \
            getplt merge_two colour_plt 

$(OBJ)/mod_rad_bias_1c.o:	mod_rad_bias_1c.f90
			$(f90) -g -c mod_rad_bias_1c.f90
			mv mod_rad_bias_1c.o $(OBJ)

#---------------

cycle_biasprep_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/cycle_biasprep_1c.o
	$(f90) -o $(ABS)/cycle_biasprep_1c $(OBJ)/cycle_biasprep_1c.o $(OBJ)/mod_rad_bias_1c.o \
	$(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -lec

$(OBJ)/cycle_biasprep_1c.o:	 cycle_biasprep_1c.f90 mod_rad_bias_1c.f90
	$(f90) -c cycle_biasprep_1c.f90 
	mv cycle_biasprep_1c.o $(OBJ)
	
#---------------

cycle_biasprep_ssmi:  $(OBJ)/mod_rad_bias_1c.o $(OBJ)/cycle_biasprep_ssmi.o 
	$(f90) -o $(ABS)/cycle_biasprep_ssmi $(OBJ)/cycle_biasprep_ssmi.o  $(OBJ)/mod_rad_bias_1c.o \
$(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -lec
	
$(OBJ)/cycle_biasprep_ssmi.o:  cycle_biasprep_ssmi.f90 mod_rad_bias_1c.f90
	$(f90) -c cycle_biasprep_ssmi.f90
	mv cycle_biasprep_ssmi.o $(OBJ)

#---------------

cycle_biasprep_meteo: $(OBJ)/mod_rad_bias_1c.o  $(OBJ)/cycle_biasprep_meteo.o
	$(f90) -o $(ABS)/cycle_biasprep_meteo $(OBJ)/cycle_biasprep_meteo.o  $(OBJ)/mod_rad_bias_1c.o \
	$(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -lec
	
$(OBJ)/cycle_biasprep_meteo.o:  cycle_biasprep_meteo.f90 mod_rad_bias_1c.f90
	$(f90) -c cycle_biasprep_meteo.f90 
	mv cycle_biasprep_meteo.o $(OBJ)
	
#---------------

merge_two:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/merge_two.o
			$(f90) -o $(ABS)/merge_two $(OBJ)/merge_two.o $(OBJ)/mod_rad_bias_1c.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -lec

$(OBJ)/merge_two.o:	mod_rad_bias_1c.f90 merge_two.f90
			$(f90) -c merge_two.f90
			mv merge_two.o $(OBJ)

#---------------

cycle_biassele_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/cycle_biassele_1c.o
			$(f90) -o $(ABS)/cycle_biassele_1c $(OBJ)/cycle_biassele_1c.o $(OBJ)/mod_rad_bias_1c.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -lec

$(OBJ)/cycle_biassele_1c.o:	mod_rad_bias_1c.f90 cycle_biassele_1c.f90
			$(f90) -c cycle_biassele_1c.f90
			mv cycle_biassele_1c.o $(OBJ)

#---------------
cycle_scan_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/cycle_scan_1c.o
			$(f90) -o $(ABS)/cycle_scan_1c $(OBJ)/cycle_scan_1c.o $(OBJ)/mod_rad_bias_1c.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -lec

$(OBJ)/cycle_scan_1c.o:	mod_rad_bias_1c.f90 cycle_scan_1c.f90
			$(f90) -c cycle_scan_1c.f90
			mv cycle_scan_1c.o $(OBJ)

#---------------
add_scan_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/add_scan_1c.o
			$(f90) -o $(ABS)/add_scan_1c $(OBJ)/add_scan_1c.o $(OBJ)/mod_rad_bias_1c.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -lec

$(OBJ)/add_scan_1c.o:	mod_rad_bias_1c.f90 add_scan_1c.f90
			$(f90) -c add_scan_1c.f90
			mv add_scan_1c.o $(OBJ)

#---------------
calc_scan_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/calc_scan_1c.o
			$(f90) -o $(ABS)/calc_scan_1c $(OBJ)/calc_scan_1c.o $(OBJ)/mod_rad_bias_1c.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm -lec

$(OBJ)/calc_scan_1c.o:	mod_rad_bias_1c.f90 calc_scan_1c.f90
			$(f90) -c calc_scan_1c.f90
			mv calc_scan_1c.o $(OBJ)

#---------------
cycle_bias_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/cycle_bias_1c.o $(OBJ)/regress_one.o $(OBJ)/pred_conv.o
			$(f90) -g -o $(ABS)/cycle_bias_1c $(OBJ)/cycle_bias_1c.o $(OBJ)/mod_rad_bias_1c.o \
                      $(OBJ)/regress_one.o $(OBJ)/pred_conv.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm  -lnag     

$(OBJ)/cycle_bias_1c.o:	mod_rad_bias_1c.f90 cycle_bias_1c.f90
			$(f90) -g -c cycle_bias_1c.f90
			mv cycle_bias_1c.o $(OBJ)

#---------------
add_bias_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/add_bias_1c.o $(OBJ)/regress_one.o $(OBJ)/pred_conv.o
			$(f90) -g -o $(ABS)/add_bias_1c $(OBJ)/add_bias_1c.o $(OBJ)/mod_rad_bias_1c.o \
                      $(OBJ)/regress_one.o $(OBJ)/pred_conv.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm  -lnag     

$(OBJ)/add_bias_1c.o:	mod_rad_bias_1c.f90 add_bias_1c.f90
			$(f90) -g -c add_bias_1c.f90
			mv add_bias_1c.o $(OBJ)

#---------------
calc_bias_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/calc_bias_1c.o $(OBJ)/regress_one.o $(OBJ)/pred_conv.o
			$(f90) -g -o $(ABS)/calc_bias_1c $(OBJ)/calc_bias_1c.o $(OBJ)/mod_rad_bias_1c.o \
                      $(OBJ)/regress_one.o $(OBJ)/pred_conv.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm  -lnag     

$(OBJ)/calc_bias_1c.o:	mod_rad_bias_1c.f90 calc_bias_1c.f90
			$(f90) -g -c calc_bias_1c.f90
			mv calc_bias_1c.o $(OBJ)

$(OBJ)/pred_conv.o:	pred_conv.f90
			$(f90) -c pred_conv.f90
			mv pred_conv.o $(OBJ)

$(OBJ)/regress_one.o:	regress_one.f90
			$(f90) -c -r8 -i4 regress_one.f90
			mv regress_one.o $(OBJ)

#---------------
biasconv_1c:	$(OBJ)/biasconv_1c.o
			$(f90) -o $(ABS)/biasconv_1c $(OBJ)/biasconv_1c.o \
                   $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm

$(OBJ)/biasconv_1c.o:	biasconv_1c.f90
			$(f90) -c -r8 -i4 biasconv_1c.f90
			mv biasconv_1c.o $(OBJ)

#---------------
colour_plt:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/colour_plt.o $(OBJ)/analysis.o 
			$(f90) -g -o $(ABS)/colour_plt $(OBJ)/colour_plt.o $(OBJ)/mod_rad_bias_1c.o $(OBJ)/analysis.o \
                      $(MAGLIB) $(ECLIB) $(EMOSLIB) -lX11 -lm      
$(OBJ)/analysis.o:	analysis.f
			$(f90) -c -r8 -i4 analysis.f
			mv analysis.o $(OBJ)

$(OBJ)/colour_plt.o:	mod_rad_bias_1c.f90 colour_plt.f90
			$(f90) -g -c colour_plt.f90
			mv colour_plt.o $(OBJ)

#---------------
getplt:		getplt.f90
			$(f90) -o $(ABS)/getplt getplt.f90

clean:		
			\rm $(OBJ)/*_1c.o
