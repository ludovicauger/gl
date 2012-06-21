      MODULE YOMCT0

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Control variables for the job - constant within job

!========== TECHNICAL SWITCHES ======================

! LMLTSK  : .T. = with multitasking
! LFDBOP  : .T. = fields data base utilized
! LGRBOP  : .T. = output in GRIB (not ARPEGE)
! LFBDAP  : .T. = diagnostics written on trajectory files
! LCOORD  : .T. = model coordinates written on trajectory files
! LNF     : .T. = start, .F. = restart
! LNOR    : .T. = change of orography
! LMPLOT  : .T. = plotting requested
! LOUTPUT : .T. = diagnostic output requested on this PE
! LMPDIAG : .T. = extensive message passing diagnostic output requested
! LRETC   : .T. = reading transmission coefficients on file
!                 for simplified physics.
! LWRTC   : .T. = writing transmission coefficients on file.
! NFRPLT  : plotting frequency
! LARPEGEF: use ARPEGE files
! LSMSSIG : .T. = send signals to SMS (ECMWF supervisor)
! LFPOS   : .T. = use of Full-POS rather than POS
! CFPNCF  : name of Full-POS control file (configuration 927)
! LAGHIS  : .T. = lagged physics output on history files
! LFPART2 : .T. = second part of interpolations for changing geometry
!                  (configuration 927)
! LCRAYPVP: .T. = running on CRAY PVP system (C90,YMP..)
! LALLOPR : .T. = print information about all allocations/deallocations
! NPRINTLEV:  0 = "basic prints', 1 = "more prints",2 = "debug prints"
! LOPDIS  : .T. = calls OPDIS
! NCONF   : configuration of the job

!     0-99  : INTEGRATION JOB
!   100-199 : VARIATIONAL JOB
!   200-299 : 2-D INTEGRATION JOB
!   300-399 : KALMAN FILTER OR PREDICTABILITY MODEL
!   400-499 : TEST OF THE ADJOINT
!   500-599 : TEST OF THE TANGENT LINEAR MODEL
!   600-699 : EIGENVALUE/VECTOR SOLVERS (TO BE ADDED)
!   700-799 : OPTIMAL INTERPOLATION     (TO BE ADDED)
!   900-999 : PREPARATION OF INITIAL CONDITION

!      1 : 3-D PRIMITIVE EQUATION MODEL

!    101 : 4-D VAR WITH 3-D P.E. MODEL
!    111 : 4-D VAR WITH 3-D P.E. TANGENT-LINEAR MODEL
!    121 : 4-D VAR WITH SHALLOW-WATER MODEL
!    122 : 4-D VAR WITH VORTICITY EQUATION MODEL
!    123 : 4-D VAR WITH LINEAR GRAVITY WAVE MODEL
!    131 : INCREMENTAL 4-D VAR
!    151 : 3-D VAR

!    201 : SHALLOW-WATER MODEL
!    202 : VORTICITY EQUATION MODEL
!    203 : LINEAR GRAVITY WAVE MODEL

!    301 : KALMAN FILTER WITH 3-D P.E. MODEL
!    321 : KALMAN FILTER WITH SHALLOW-WATER MODEL
!    322 : KALMAN FILTER WITH VORTICITY EQUATION MODEL
!    323 : KALMAN FILTER WITH LINEAR GRAVITY WAVE MODEL
!    351 : LOCAL PREDICTABILITY WITH 3-D P.E. MODEL
!    371 : LOCAL PREDICTABILITY WITH SHALLOW-WATER MODEL
!    372 : LOCAL PREDICTABILITY WITH VORTICITY EQUATION MODEL
!    373 : LOCAL PREDICTABILITY WITH LINEAR GRAVITY WAVE MODEL

!    401 : TEST OF ADJOINT WITH 3-D P.E. MODEL
!    421 : TEST OF ADJOINT WITH SHALLOW-WATER MODEL
!    422 : TEST OF ADJOINT WITH VORTICITY EQUATION MODEL
!    423 : TEST OF ADJOINT WITH LINEAR GRAVITY WAVE MODEL

!    501 : TEST OF TANGENT LINEAR WITH 3-D P.E. MODEL
!    521 : TEST OF TANGENT LINEAR WITH SHALLOW-WATER MODEL
!    522 : TEST OF TANGENT LINEAR WITH VORTICITY EQUATION MODEL
!    523 : TEST OF TANGENT LINEAR WITH LINEAR GRAVITY WAVE MODEL

!    6xx : EIGENVALUE/VECTOR SOLVER (currently 601,621,622,623).

!    701 : OPTIMAL INTERPOLATION WITH *CANARI*

!    801 : SENSITIVITY WITH 3-D P.E. MODEL
!    821 : SENSITIVITY WITH SHALLOW-WATER MODEL

!    9xx : SET UP INITIAL CONDITIONS (CPREP1, currently 901,902,921,922).
!    911 : INITIALISATION OF DILATATION MATRIXES FOR SPECTRAL TRANSFORMATIONS.
!    912 : INITIALISATION OF ROTATION MATRIXES FOR SPECTRAL TRANSFORMATIONS.
!    923 : INITIALISATION OF CLIMATICAL FIELDS
!    926 : CHANGE OF GEOMETRY
!    927 : CHANGE OF GEOMETRY USING FULL-POS.
!    951 : DIFFERENCE BETWEEN 2 MODEL STATES (CPREP2)
!    952 : COMPUTE WIND AND GRIDPOINT FIELDS (CPREP3)
!    953 : COMPUTE GRIDPOINT GRADIENT FIELDS (CPREPAD)

! NTASKS  : number of tasks for multitasking
! NSPACE  : memory manager space for the model (NO LONGER USED!!)
! NTRALO  : changes from 0 to 1 when trajectory is allocated.
! NCYCLE  : cycle identifier
! NFFTCR  : 1=USE OF ECLIB FFT (FFT991), 2=USE OF CRAY FFT (RFFTMLT).
! LNEWFFT : true = use new routine FFT992 instead of FFT991
! CNMEXP  : name of the experiment
!           An experiment is identified by its name (16 characters)
!           and its cycle (typically same experiment but without a bug)
! CFCLASS  : class for use by FDB
! CTYPE    : type for use by FDB
! CFDIRLST : path of postprocessing listing file
! CNPPATH  : directory of postprocessing namelist files
! CNDISPP  : directory of display files
! LIOLPOL  : .TRUE. IF IO ON LEGENDRE POLONMIALS
! LIOFOU1  : .TRUE. IF IO FOR FIRST/SECOND SCAN FOURIER DATA
! LIOFOU15 : .TRUE. IF IO FOR FIRST/SECOND SCAN FOURIER DATA (TRAJECTORY)
! LIOFOU2  : .TRUE. IF IO FOR SECOND/THIRD SCAN FOURIER DATA
! LIOTMDT  : .TRUE. IF IO FOR T-DT GRID-POINT DATA
! LIODTND  : .TRUE. IF IO FOR DIABATIC TENDENCIES IN NMI
! LIOGPP   : .TRUE. IF IO FOR SURFACE FIELDS
! LIOGP5   : .TRUE. IF IO FOR SURFACE FIELDS (TRAJECTORY)
! LIOCFU   : .TRUE. IF IO FOR CUM. DIAGNOSTICS
! LIOXFU   : .TRUE. IF IO FOR INST. DIAGNOSTICS
! LIOHOU   : .TRUE. IF IO FOR EXPL. NMI FILES
! LIOPIN   : .TRUE. IF IO FOR IMPLICIT NMI HELP ARRAYS
! LIOGAUX  : .TRUE. IF IO FOR UNFITED Full-POS DATA
! LIOGPUA  : .TRUE. IF IO FOR UPPER AIR GRID-POINT FIELDS
! LIOSPEC  : .TRUE. IF IO FOR SPECTRAL ARRAYS
! LIOSPBUF : .TRUE. IF IO FOR SPECTRAL ARRAYS (INCR.VAR.)

!========== MODEL     SWITCHES ======================

! LSEPPH  : .TRUE. = physics to be done in separate step
! LFROG   : .TRUE. = leap-frog (otherwise Matsuno)
! LSLAG   : .TRUE. = semi-lagrangian on
! LTWOTL  : .TRUE. if two-time-level semi-Lagrangian scheme will be used
! LRFRIC  : .TRUE. = Rayleigh friction in zonal wind (for p < 1.1hPa)
! LAPRXPK : APPROXIMATE DEFINITION OF FULL LEVELS, FOR CHEAPER GPPRE
!           IF TRUE, FULL LEVELS ARE CALCULATED PK=(PK+1/2 + PK-1/2)*0.5
!           IF FALSE (DEFAULT), PK IS CALC CONSISTENT WITH ALPHA IN GEOP. COMP.
! NSTART  : first timestep of model
! NSTOP   : last timestep of model
! NTSPL   : time-splits (1 if leap-frog, 2 if Matsuno)
! NQUAD   : 1 ====> GAUSS, 2 ====> LOBATTO as quadrature
! L2DVE   : .T. if 2-D vorticity equation model (internal)
! L2DGW   : .T. if 2-D linear gravity wave model (internal)
! L2DSW   : .T. if 2-D shallow-water model (internal)
! N2DINI  : 1 initialization for 2D with Haurwitz wave
!         : 2 initialization for 2D with real fields
! N3DINI  : 1 initialization for 3D with standard atmosphere
!           (not available with cycles 12 and 13)
!         : 0 initialization for 3D with real fields
! NSPPR   : 0 no spectrum printed in spnorm
!         : 1 spectrum are printed  (spectrum with respect to n)
!         : 2 zonal spectrum are printed (spectrum with respect to m)
!         : 3 both spectrum and zonal spectrum are printed
! LMDYPP  : .T. = modern dynamical meteorology post-processing active
! NFRPOS  : frequency of post-processing events (time-steps)
! NFRISP  : frequency of isp (animation !) events (time-steps)
! NFRCO   : frequency of coupled fields (time-steps)
! NFRHIS  : frequency of history write_ups (time-steps)
! NFRMASSCON:frequency of mass conservation fixup (time-steps)
! NFRGDI  : frequency of grid-point space diagnostics
! NFRSDI  : frequency of spectral space diagnostics
! NFRDHFG : WRITE-UP FREQUENCY OF GLOBAL DDH
! NFRDHFZ : WRITE-UP FREQUENCY OF ZONAL DDH
! NFRDHFD : WRITE-UP FREQUENCY OF "LIMITED DOMAIN" DDH
! NFRDHP  : write-up frequency of DDH files.
! NPOSTS  : array containing postprocessing steps
! NPISPS  : array containing isp (animation !) steps
! NHISTS  : array containing history write-up steps
! NMASSCONS:array containing mass conservation fixup steps
! NGDITS  : array containing grid point diagnostics steps
! NSDITS  : array containing spectral diagnostics steps
! NDHFGTS : ARRAY CONTAINING WRITE OUT STEPS FOR GLOBAL DDH
! NDHFZTS : ARRAY CONTAINING WRITE OUT STEPS FOR ZONAL MEANS DDH
! NDHFDTS : ARRAY CONTAINING WRITE OUT STEPS FOR LIMITED AREAS DDH
! NDHPTS  : Array containing write out steps for DDH.
!     EXPLANATION :
!     1) IF NXXXTS(0)=0 ACTION IF MOD(JSTEP,NFRXXX)=0
!     2) IF NXXXTS(0)>0 NXXXTS(0) SIGNIFICANT NUMBERS IN
! NXXXTS ARE THEN CONSIDERED AND :
!       ACTION FOR JSTEP=NXXXTS(.)*NFRXXX
!     3) IF NXXXTS(0)<0
!       ACTION FOR JSTEP= (NXXXTS(.)/DELTAT)*NFRXXX
! LVENIN  : .T.: NON INTERPOLATING VERTICAL SEMI-LAG SCHEME.
!           .F.: INTERPOLATING VERTICAL SEMI-LAG SCHEME.
! LREGETA : .T.: FOR THE INTERLAYER L, ETA(L)=L/NFLEV
!           .F.: FOR THE INTERLAYER L, ETA(L)=A(L)/P0+B(L).
! LSIDG   : .F.: Semi-implicit-scheme with reduced divergence.
!           .T.: Semi-implicit scheme with not reduced divergence.
! LSPRT   : .T.: if R*T/Rd "virtual temperature" as spectral variable
! LNHDYN  : .T.: if non-hydrostatic dynamics is active
! LCUD    : .F.: Conventional semi-lagrangian scheme.
!           .T.: CUD-5 semi-lagrangian scheme.
! LSITRIC : .T.: if "tridiagonal" solver is used for the vertically
!           coupled semi-implicit equations
! LRUBC   : .T.: if radiational upper boundary condition           
! LVSLWBC : .T.: if new formulation of LowBC for vert. div.

!========== ASSIMILATION SWITCHES ======================

! LNOBGON : .F. if eq. .T. no stop if unsuccessful reading of CMA files
! LSIMUL  : .F. = FOR SUBSURFACE DATA REJECTION AND CHECK ON OROGRAPHIE IN
!                 OBSERVATION SIMULATION. (DON'T MIX WITH LSIMOB!)
! LCANARI : .T. = TERM TO CONTROL FRENCH OI
! LCASIG  : .T. = INTERPOLATION OF THE MODEL ERRORS (FRENCH OI)
! LGUESS  : .T. = TERM OF FIRST GUESS INCLUDED
! LCVROSS : .T. = RESTRICT CONTRIBUTIONS TO GRADIENT TO THAT
!                 OF ROSSBY MODES
! LOBS    : .T. = TERM OF OBSERVATIONS INCLUDED
! LSIMOB  : .T. = IF SIMULATED OBSERVATIONS
! LOBSC1  : .T. = TERM OF OBSERVATIONS INCLUDED IN CONFIGURATION 1
! LSCREEN : .T. = OBSERVATION SCREENING FOR VAR. ASS.
! LOBSREF : .T. = COMPARISON TO OBS. FOR THE TRAJECTORY (NCONF=131)
! LOBSIO  : .T. = IF I/O SCHEME FOR OBS.
! LADJORO : .T. = IF INCREMENTS ARE INITIALISED (INCREMENTAL APPROACH ONLY).
! LTRAJ   : .T. = IF TRAJECTORY IS SAVED ON FILE (FOR/IN ANOTHER JOB)
! LTRAJGG : .T. = IF GRID-POINT TRAJECTORY IS NOT WRITTEN BUT TAKEN FROM SUGRIDF
!*    Definition of the control variable of a variational job.

! NCNTVAR= 1 ===> CONTROL VARIABLES ARE MODEL VARIABLES
!        = 2 ===> CONTROL VARIABLES ARE NORMALIZED DEPARTURES OF
!                 MODEL VARIABLES FROM THE BACKGROUND FIELD
!        = 3 ===> ..........

! NDISPL  : to print only once the mem. mapping in SUALLT
! LOLDPP  : .T. use "old" p.p. of T,Q,U&V
! NSTEPINI: initial step in hours for the initial conditions
!           at the beginning of 4D-Var trajectory (usually 3 hours).
!           It is used to update the step while saving the FCs along
!           the first trajectory.

!========== ALADIN SWITCHES ============================

! LELAM   : .T. = limited area model with coupling or fully biperiodic
!                 model (torus)
!           .F. = global model (sphere)

! LRPLANE : .T. = plane cartesian geometry

!           .F. = spherical geometry


! LBLEND:   .T. = ALADIN with spectral blending
! NI0   :       = low edge total wavenumber for spectral blending in ALADIN
! NI1   :       = high edge total wavenumber for spectral blending in ALADIN
!========== DISTRIBUTED MEMORY SWITCHES ======================

! LMESSP  : .T. = distributed memory message passing version used
!           .F. = shared memory (macro tasked) version used
! NMESSP  : 1 if LMESSP=.T.     0 if LMESSP=.F.
! NPROC   : Total number of processors requested for this run
!DOC NPRGPNS       Number of processors used during grid-point phase in North-South direction
!DOC               (previously known as NPROCA)
!DOC NPRGPEW       Number of processors used during grid-point phase in East-West direction
!DOC               (previously known as NPROCB)
!DOC NPRTRNS       Number of processors used during transform phase in North-South direction
!DOC               (previously the same as NPROCA and now implemented such that NPRTRNS=NPTRW)
!DOC NPRTRM        Number of processors used during spectral computations in meridional wave direction
!DOC               (previously the same as NPROCA and now implemented such that NPRTRM=NPTRW)
!DOC NPRTRN        Number of processors used during spectral computations in total wave direction
!DOC               (previously the same as NPROCA and now implemented such that NPRTRN=NPTRV)
!DOC NPRTRW        Number of processors used during transform phase in wave space
!DOC               (previously the same as NPROCA)
!DOC NPRTRV        Number of processors used during transform phase in vertical direction
!DOC               (previously known as NPROCB)
!DOC NPROCK        Number of processors to be used simultaneously
!DOC               to execute NUMKF Kalman filter forecasts.
! NPROCNPH: Number of processors used in recursive transposition (default=1)
! NOUTPUT : 0 = No diagnostic output
!           1 = Only diagnostic output from PE1 ( default )
!           2 = Diagnostic output from all PEs into separate files
! NINSTR1 : number of time steps instrumented
! NINSTR2 : number of time steps instrumented
! LFAST   : .T. fastest possible run time (possibly at expense of extra memory)
! LREFOUT : .T. compare to reference run
! LREFGEN : .T. to generate reference file
! LGPOROG : .T. orography to be initialised from grid-point input

!======== HORIZONTAL DIFFUSION =========================================

! NOPGMR: ORDER OF POLYNOMIAL APPROXIMATING (M**REXPDHU) IN UNIFIED
!         HORIZONTAL DIFFUSION SCHEME.

      INTEGER, PARAMETER :: JPNPST=240 
      INTEGER NPOSTS(0:JPNPST) 
      INTEGER NHISTS(0:JPNPST) 
      INTEGER NPISPS(0:JPNPST) 
      INTEGER NGDITS(0:JPNPST) 
      INTEGER NSDITS(0:JPNPST) 
      INTEGER NDHFGTS(0:JPNPST) 
      INTEGER NDHFZTS(0:JPNPST) 
      INTEGER NDHFDTS(0:JPNPST) 
      INTEGER NDHPTS(0:JPNPST) 
      INTEGER NMASSCONS(0:JPNPST) 
      CHARACTER*16 CNMEXP 
      CHARACTER*6 CFPNCF 
      CHARACTER*2 CFCLASS 
      CHARACTER*2 CTYPE 
      CHARACTER*120 CNPPATH 
      CHARACTER*120 CFDIRLST 
      CHARACTER*120 CNDISPP 
      INTEGER NFRPLT 
      INTEGER NCONF 
      INTEGER NTASKS 
      INTEGER NSPACE 
      INTEGER NTRALO 
      INTEGER :: NCYCLE=191 
      INTEGER NFFTCR 
      INTEGER NSTART 
      INTEGER NSTOP 
      INTEGER NTSPL 
      INTEGER NQUAD 
      INTEGER N2DINI 
      INTEGER NSPPR 
      INTEGER NFRPOS 
      INTEGER NFRISP 
      INTEGER NFRHIS 
      INTEGER N3DINI 
      INTEGER NFRGDI 
      INTEGER NFRSDI 
      INTEGER NCNTVAR 
      INTEGER NFRDHFG 
      INTEGER NFRDHFZ 
      INTEGER NFRDHFD 
      INTEGER NFRDHP 
      INTEGER NDISPL 
      INTEGER NFRCO 
      INTEGER NOPGMR 
      INTEGER NPROC 
      INTEGER NOUTPUT 
      INTEGER NINSTR1 
      INTEGER NINSTR2 
      INTEGER NMESSP 
      INTEGER NPROCNPH 
      INTEGER NPRINTLEV 
      INTEGER NI0 
      INTEGER NI1 
      INTEGER NFRMASSCON 
      INTEGER NPRGPNS 
      INTEGER NPRGPEW 
      INTEGER NPRTRW 
      INTEGER NPRTRNS 
      INTEGER NPRTRM  
      INTEGER NPRTRN 
      INTEGER NPRTRV 
      INTEGER NPROCK 
      INTEGER NSTEPINI
      LOGICAL LCRAYPVP 
      LOGICAL LMLTSK 
      LOGICAL LNF 
      LOGICAL LNOR 
      LOGICAL LFDBOP 
      LOGICAL LMPLOT 
      LOGICAL LGRBOP 
      LOGICAL LIOLPOL 
      LOGICAL LIOFOU1 
      LOGICAL LIOFOU2 
      LOGICAL LIOTMDT 
      LOGICAL LIODTND 
      LOGICAL LIOFOU15 
      LOGICAL LIOGPP 
      LOGICAL LIOGP5 
      LOGICAL LIOCFU 
      LOGICAL LIOXFU 
      LOGICAL LIOHOU 
      LOGICAL LIOPIN 
      LOGICAL LIOGPUA 
      LOGICAL LCOORD 
      LOGICAL LARPEGEF 
      LOGICAL LSMSSIG 
      LOGICAL LSEPPH 
      LOGICAL LFROG 
      LOGICAL LSLAG 
      LOGICAL LAPRXPK 
      LOGICAL LTWOTL 
      LOGICAL LFPOS 
      LOGICAL LAGHIS 
      LOGICAL LFPART2 
      LOGICAL LIOGAUX 
      LOGICAL LOPDIS 
      LOGICAL LVENIN 
      LOGICAL LREGETA 
      LOGICAL LSPRT 
      LOGICAL LNHDYN 
      LOGICAL LCANARI 
      LOGICAL LCASIG
      LOGICAL LRUBC
      LOGICAL LOLDPP 
      LOGICAL LADJORO 
      LOGICAL LTRAJ 
      LOGICAL LTRAJGG 
      LOGICAL LGUESS 
      LOGICAL LCVROSS 
      LOGICAL LOBS 
      LOGICAL LOBSC1 
      LOGICAL LOBSREF 
      LOGICAL LOBSIO 
      LOGICAL LSIMOB 
      LOGICAL LSIMUL 
      LOGICAL LMDYPP 
      LOGICAL LELAM 
      LOGICAL LRPLANE 
      LOGICAL LFBDAP 
      LOGICAL LSIDG 
      LOGICAL LCUD 
      LOGICAL LMESSP 
      LOGICAL LIOSPEC 
      LOGICAL LIOSPBUF 
      LOGICAL L2DVE 
      LOGICAL L2DGW 
      LOGICAL L2DSW 
      LOGICAL LBACKG 
      LOGICAL LMINIM 
      LOGICAL LSCREEN 
      LOGICAL LOUTPUT 
      LOGICAL LREFOUT 
      LOGICAL LIOSSU 
      LOGICAL LIOSCF 
      LOGICAL LIOSXF 
      LOGICAL LIOSUA 
      LOGICAL LGPOROG 
      LOGICAL LRFRIC 
      LOGICAL LMPDIAG 
      LOGICAL LALLOPR 
      LOGICAL LSITRIC 
      LOGICAL LNOBGON 
      LOGICAL LBLEND 
      LOGICAL LRETC 
      LOGICAL LWRTC 
      LOGICAL LVSLWBC
      LOGICAL LREFGEN 
      LOGICAL LNEWFFT
      LOGICAL LFAST

!     ------------------------------------------------------------------
      END MODULE YOMCT0
