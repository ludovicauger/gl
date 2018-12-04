
include $(CONFIGFILE)

# executables
#

BogusRadarData : BogusRadarData.o
	chmod +x $(ODBSCRIPTS)/create*
	$(ODBSCRIPTS)/create_odbglue ECMA
	$(CC) $(CFLAGS) -c _odb_glue.c
	$(LD) $(LDFLAGS) $(PRESEARCH) ./BogusRadarData.o ./_odb_glue.o $(LIBS) $(POSTSEARCH) $(SYSLIBS) -o ../bin/$@

VerifyWithRadar : VerifyWithRadar.o
	chmod +x $(ODBSCRIPTS)/create*
	$(ODBSCRIPTS)/create_odbglue ECMA
	$(CC) $(CFLAGS) -c _odb_glue.c
	$(LD) $(LDFLAGS) $(PRESEARCH) ./VerifyWithRadar.o ./_odb_glue.o $(LIBS) $(POSTSEARCH) $(SYSLIBS) -o ../bin/$@

test_jb : test_jb.o
	$(LD) $(LDFLAGS) $(PRESEARCH) ./test_jb.o $(LIBS) $(POSTSEARCH) $(SYSLIBS) -o ../bin/$@

VC4LETKF : VC4LETKF.o
	$(LD) $(LDFLAGS) $(PRESEARCH) ./VC4LETKF.o $(LIBS) $(POSTSEARCH) $(SYSLIBS) -o ../bin/$@

TestWind : TestWind.o
	$(LD) $(LDFLAGS) $(PRESEARCH) ./TestWind.o $(LIBS) $(POSTSEARCH) $(SYSLIBS) -o ../bin/$@

Blend4Upscl : Blend4Upscl.o
	$(LD) $(LDFLAGS) $(PRESEARCH) ./Blend4Upscl.o $(LIBS) $(POSTSEARCH) $(SYSLIBS) -o ../bin/$@ 

FADiffHydroPlot : FADiffHydroPlot.o
	$(LD) $(LDFLAGS) $(PRESEARCH) ./FADiffHydroPlot.o $(LIBS) $(POSTSEARCH) $(SYSLIBS) -o ../bin/$@

FADiffDynPlot : FADiffDynPlot.o
	$(LD) $(LDFLAGS) $(PRESEARCH) ./FADiffDynPlot.o $(LIBS) $(POSTSEARCH) $(SYSLIBS) -o ../bin/$@

RadarDAbyFAGF : RadarDAbyFAGF.o
	chmod +x $(ODBSCRIPTS)/create*
	$(ODBSCRIPTS)/create_odbglue CCMA ECMA
	$(CC) $(CFLAGS) -c _odb_glue.c
	$(LD) $(LDFLAGS) $(PRESEARCH) ./RadarDAbyFAGF.o _odb_glue.o $(LIBS) $(POSTSEARCH) $(SYSLIBS) -o ../bin/$@


RadarDAbyFA: RadarDAbyFA.o
	chmod +x $(ODBSCRIPTS)/create*
	$(ODBSCRIPTS)/create_odbglue CCMA ECMA
	$(CC) $(CFLAGS) -c _odb_glue.c
	$(LD) $(LDFLAGS) $(PRESEARCH) ./RadarDAbyFA.o _odb_glue.o $(LIBS) $(POSTSEARCH) $(SYSLIBS) -o ../bin/$@ 

# note the change in order between FA libs and Harmonie libs (not checked january-2017)

test_glmpi: test_glmpi.o
	chmod +x $(ODBSCRIPTS)/create*
	$(ODBSCRIPTS)/create_odbglue ECMA
	$(CC) $(CFLAGS) -c _odb_glue.c
	$(LD) $(LDFLAGS) $(PRESEARCH) ./test_glmpi.o _odb_glue.o $(LIBGL) -L../lib/ -lFA $(LIBS) $(LIBOPERABUFR) $(POSTSEARCH) -o ../bin/$@ > load.map

test_odbmpi: test_odbmpi.o
	chmod +x $(ODBSCRIPTS)/create*
	$(ODBSCRIPTS)/create_odbglue CCMA ECMA 
	$(CC) $(CFLAGS) -c _odb_glue.c
	$(LD) $(LDFLAGS) $(PRESEARCH) ./test_odbmpi.o _odb_glue.o $(LIBGL) -L../lib/ -lFA $(LIBS) $(POSTSEARCH) -o ../bin/$@ > load.map 

clean :
	@echo cleaning main
	-rm -f *.o *.i

# ---------------------------------------------
# suffix rules
#
.SUFFIXES : .o .c .f90 .F90

.c.o : 
	$(CC) -P $(CFLAGS) -c $<
	$(CC) $(CFLAGS) -c $*.i -o $*.o 

.f90.o :
	$(FC) $(FFLAGS) -I../mod/ -I$(INCODB) $(INCGL) -c $<

.F90.o :
	$(FC) $(FFLAGS) -I$(ROOTDIR)/include -I../mod/ -I$(INCODB) $(INCGL) -c $<
