# Make file for NOAA/DMSP/METEOSAT bias codes.
#
ABS = $(SCRATCH)/bin/$(ARCH)
OBJ = $(SCRATCH)/lib/$(ARCH)
f90 = f90
#ibm FFLAGS= -g  -O3 -qstrict   -qmaxmem=8192 -qflttrap=overflow:zerodivide:enable -qsuffix=cpp=f90 -qfree=f90
FFLAGS= -g  

all:		cycle_biasprep_1c   cycle_biasprep_ssmi \
            biasprep_fbcrack_geos \
            cycle_biassele_1c \
            cycle_scan_1c add_scan_core_1c calc_scan_1c \
            cycle_bias_1c add_bias_core_1c calc_bias_1c \
            calc_bias_1c_geo_3p \
            biasconv_1c  

$(OBJ)/mod_rad_bias_1c.o:	mod_rad_bias_1c.f90
			echo $(ABS) $(OBJ)
			$(f90) $(FFLAGS) -c mod_rad_bias_1c.f90
			mv mod_rad_bias_1c.o $(OBJ)

$(OBJ)/mod_bias_qc.o:	mod_bias_qc.f90
			$(f90) $(FFLAGS)  -c mod_bias_qc.f90
			mv mod_bias_qc.o $(OBJ)

#---------------

cycle_biasprep_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/cycle_biasprep_1c.o
	$(f90) $(FFLAGS) -o $(ABS)/cycle_biasprep_1c $(OBJ)/cycle_biasprep_1c.o $(OBJ)/mod_rad_bias_1c.o \
	$(ECLIB) $(EMOSLIB) -lX11 -lm 

$(OBJ)/cycle_biasprep_1c.o:	 cycle_biasprep_1c.f90 mod_rad_bias_1c.f90
	$(f90) $(FFLAGS) -c cycle_biasprep_1c.f90 
	mv cycle_biasprep_1c.o $(OBJ)
	
#---------------

cycle_biasprep_ssmi:  $(OBJ)/mod_rad_bias_1c.o $(OBJ)/cycle_biasprep_ssmi.o 
	$(f90) $(FFLAGS) -o $(ABS)/cycle_biasprep_ssmi $(OBJ)/cycle_biasprep_ssmi.o  $(OBJ)/mod_rad_bias_1c.o \
 $(ECLIB) $(EMOSLIB) -lX11 -lm 
	
$(OBJ)/cycle_biasprep_ssmi.o:  cycle_biasprep_ssmi.f90 mod_rad_bias_1c.f90
	$(f90) $(FFLAGS) -c cycle_biasprep_ssmi.f90
	mv cycle_biasprep_ssmi.o $(OBJ)

#---------------

biasprep_fbcrack_geos: $(OBJ)/mod_rad_bias_1c.o  $(OBJ)/biasprep_fbcrack_geos.o
	$(f90) $(FFLAGS) -o $(ABS)/biasprep_fbcrack_geos $(OBJ)/biasprep_fbcrack_geos.o  $(OBJ)/mod_rad_bias_1c.o \
	 $(ECLIB) $(EMOSLIB) -lX11 -lm 
	
$(OBJ)/biasprep_fbcrack_geos.o:  biasprep_fbcrack_geos.f90 mod_rad_bias_1c.f90
	$(f90) $(FFLAGS) -c biasprep_fbcrack_geos.f90 
	mv biasprep_fbcrack_geos.o $(OBJ)
	
#---------------

merge_two:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/merge_two.o
			$(f90) $(FFLAGS) -o $(ABS)/merge_two $(OBJ)/merge_two.o $(OBJ)/mod_rad_bias_1c.o \
                       $(ECLIB) $(EMOSLIB) -lX11 -lm 

$(OBJ)/merge_two.o:	mod_rad_bias_1c.f90 merge_two.f90
			$(f90) $(FFLAGS) -c merge_two.f90
			mv merge_two.o $(OBJ)

#---------------

cycle_biassele_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/cycle_biassele_1c.o
			$(f90) $(FFLAGS) -o $(ABS)/cycle_biassele_1c $(OBJ)/cycle_biassele_1c.o $(OBJ)/mod_rad_bias_1c.o \
                       $(ECLIB) $(EMOSLIB) -lX11 -lm 

$(OBJ)/cycle_biassele_1c.o:	mod_rad_bias_1c.f90 cycle_biassele_1c.f90
			$(f90) $(FFLAGS) -c cycle_biassele_1c.f90
			mv cycle_biassele_1c.o $(OBJ)

#---------------
cycle_scan_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/cycle_scan_1c.o
			$(f90) $(FFLAGS) -o $(ABS)/cycle_scan_1c $(OBJ)/cycle_scan_1c.o $(OBJ)/mod_rad_bias_1c.o \
                       $(ECLIB) $(EMOSLIB) -lX11 -lm 

$(OBJ)/cycle_scan_1c.o:	mod_rad_bias_1c.f90 cycle_scan_1c.f90
			$(f90) $(FFLAGS) -c cycle_scan_1c.f90
			mv cycle_scan_1c.o $(OBJ)

#---------------
add_scan_core_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/add_scan_core_1c.o
			$(f90) $(FFLAGS) -o $(ABS)/add_scan_core_1c $(OBJ)/add_scan_core_1c.o $(OBJ)/mod_rad_bias_1c.o \
                       $(ECLIB) $(EMOSLIB) -lX11 -lm 

$(OBJ)/add_scan_core_1c.o:	mod_rad_bias_1c.f90 add_scan_core_1c.f90
			$(f90) $(FFLAGS) -c add_scan_core_1c.f90
			mv add_scan_core_1c.o $(OBJ)

#---------------
calc_scan_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/calc_scan_1c.o
			$(f90) $(FFLAGS) -o $(ABS)/calc_scan_1c $(OBJ)/calc_scan_1c.o $(OBJ)/mod_rad_bias_1c.o \
                       $(ECLIB) $(EMOSLIB) -lX11 -lm 

$(OBJ)/calc_scan_1c.o:	mod_rad_bias_1c.f90 calc_scan_1c.f90
			$(f90) $(FFLAGS) -c calc_scan_1c.f90
			mv calc_scan_1c.o $(OBJ)

#---------------
cycle_bias_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/mod_bias_qc.o \
                $(OBJ)/cycle_bias_1c.o $(OBJ)/pred_conv.o
			$(f90) $(FFLAGS) -o $(ABS)/cycle_bias_1c $(OBJ)/cycle_bias_1c.o $(OBJ)/mod_rad_bias_1c.o \
                         $(OBJ)/mod_bias_qc.o $(OBJ)/pred_conv.o \
                       $(ECLIB) $(EMOSLIB) -lX11 -lm       

$(OBJ)/cycle_bias_1c.o:	mod_rad_bias_1c.f90 mod_bias_qc.f90 cycle_bias_1c.f90
			$(f90) $(FFLAGS) -c cycle_bias_1c.f90
			mv cycle_bias_1c.o $(OBJ)

#---------------
add_bias_core_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/add_bias_core_1c.o 
			$(f90) $(FFLAGS) -o $(ABS)/add_bias_core_1c $(OBJ)/add_bias_core_1c.o $(OBJ)/mod_rad_bias_1c.o \
                       $(ECLIB) $(EMOSLIB) -lX11 -lm       

$(OBJ)/add_bias_core_1c.o:	mod_rad_bias_1c.f90 add_bias_core_1c.f90
			$(f90) $(FFLAGS) -c add_bias_core_1c.f90
			mv add_bias_core_1c.o $(OBJ)

#---------------
calc_bias_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/mod_bias_qc.o \
                $(OBJ)/calc_bias_1c.o $(OBJ)/regress_one.o $(OBJ)/pred_conv.o
			$(f90) $(FFLAGS)  -o $(ABS)/calc_bias_1c $(OBJ)/calc_bias_1c.o $(OBJ)/mod_rad_bias_1c.o \
                      $(OBJ)/mod_bias_qc.o $(OBJ)/regress_one.o $(OBJ)/pred_conv.o \
                       $(ECLIB) $(EMOSLIB) -lX11 -lm $(NAGLIB)

calc_bias_1c_geo_3p:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/mod_bias_qc.o \
                $(OBJ)/calc_bias_1c_geo_3p.o $(OBJ)/regress_one.o $(OBJ)/pred_conv.o
			$(f90) $(FFLAGS) -o $(ABS)/calc_bias_1c_geo_3p $(OBJ)/calc_bias_1c_geo_3p.o $(OBJ)/mod_rad_bias_1c.o \
                      $(OBJ)/mod_bias_qc.o $(OBJ)/regress_one.o $(OBJ)/pred_conv.o \
                       $(ECLIB) $(EMOSLIB) -lX11 -lm $(NAGLIB)

$(OBJ)/calc_bias_1c.o:	mod_rad_bias_1c.f90 mod_bias_qc.f90 calc_bias_1c.f90
			$(f90) $(FFLAGS) -c calc_bias_1c.f90
			mv calc_bias_1c.o $(OBJ)

$(OBJ)/calc_bias_1c_geo_3p.o:	mod_rad_bias_1c.f90 mod_bias_qc.f90 calc_bias_1c_geo_3p.f90
			$(f90) $(FFLAGS) -c calc_bias_1c_geo_3p.f90
			mv calc_bias_1c_geo_3p.o $(OBJ)

$(OBJ)/pred_conv.o:	pred_conv.f90
			$(f90) $(FFLAGS) -c pred_conv.f90
			mv pred_conv.o $(OBJ)

$(OBJ)/regress_one.o:	regress_one.f90 mod_rad_bias_1c.f90
			$(f90) $(FFLAGS) -c regress_one.f90
			mv regress_one.o $(OBJ)

#---------------
biasconv_1c:	$(OBJ)/mod_rad_bias_1c.o $(OBJ)/biasconv_1c.o
			$(f90) $(FFLAGS) -o $(ABS)/biasconv_1c $(OBJ)/biasconv_1c.o $(OBJ)/mod_rad_bias_1c.o\
                    $(ECLIB) $(EMOSLIB) -lX11 -lm

$(OBJ)/biasconv_1c.o:	mod_rad_bias_1c.f90 biasconv_1c.f90
			$(f90) $(FFLAGS) -c biasconv_1c.f90
			mv biasconv_1c.o $(OBJ)

#---------------

clean:		
			\rm $(OBJ)/*_1c.o
