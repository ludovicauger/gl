      MODULE YOMDYN

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Control variables for the DYNAMICS

!=========== TIME STEPPING ================

! TSTEP   : length of the timestep in seconds
! TDT     : For leap-frog scheme:
!            2*TSTEP except at the first time step where it is TSTEP
! REPS1   : timefiltering constant applied to t-1
! REPS2   : timefiltering constant applied to t+1
! REPSM1  : timefiltering constant applied to t-1 (moisture vars.)
! REPSM2  : timefiltering constant applied to t+1 (moisture vars.)
! RKROMA  : 1. if leap-frog timescheme,  0. if Matsuno
! REPSP1  : timefiltering constant applied to t-1 for all surface fields

!====== NUMERICAL PART OF UNIFIED HORIZONTAL DIFFUSION SCHEME =================
!======= (COMPUTATIONAL SPHERE) ===============================================

!        CHARACTERISTIC TIMES:
! HDIRVOR  : DIFFUSION OF VORTICITY
! HDIRDIV  :              DIVERGENCE
! HDIRT    :              TEMPERATURE
! HDIRQ    :              HUMIDITY
! HDIRPD   :              PRESSURE DEPARTURE (non hydrostatic)
! HDIRVD   :              VERTICAL DIVERGENCE(non hydrostatic)
! HDIRSV   :              PASSIVES SCALAR VARIABLES
! HDIRSP   :              SURFACE PRESSURE

! REXPDH  : EXPONENT FOR THE WAVENUMBER DEPENDENCY
! FRANDH  : THRESHOLD FOR THE WAVENUMBER DEPENDENCY
! SLEVDH  : FIRST  THRESHOLD FOR THE PRESSURE DEPENDENCY SCALED BY VP00
! SLEVDH2 : SECOND THRESHOLD FOR THE PRESSURE DEPENDENCY SCALED BY VP00
! NSREFDH : THRESHOLD FOR THE TRUNCATION DEPENDENCY
! VMXPLA  : MAXIMUM VELOCITY BEYOND ABORT

! LEVEL AND WAVENUMBER DEPENDENT INVERSE CHAR. TIMES

! RDIVOR(NFLEVL,0:NSMAX)  : DIFFUSION OF VORTICITY
! RDIDIV(NFLEVL,0:NSMAX)  :              DIVERGENCE
! RDITG (NFLEVG,0:NSMAX)  :              TEMPERATURE
! RDIQ  (NFLEVL,0:NSMAX)  :              HUMIDITY
! RDIPD (NFLEVL,0:NSMAX)  :              PRESSURE DEPARTURE (non hydrostatic)
! RDIVD (NFLEVL,0:NSMAX)  :              VERTICAL DIVERGENCE(non hydrostatic)
! RDISV (NFLEVL,0:NSMAX)  :              PASSIVES SCALAR VARIABLES
! RDISP (0:NSMAX)         :              SURFACE PRESSURE

!====== GEOGRAPHICAL PART OF UNIFIED HORIZONTAL DIFFUSION SCHEME ==============

! GMR((NSMAX+1)*(NSMAX+2)/2,3): COEFFICIENTS FOR MULTIPLICATION BY
!                               (GM**r) IN SPECTRAL SPACE.

! RSTRETE : VALUE OF GMR**(1/r) AT STRETCHING POLE.
! REXPDHU : ORDER OF GEOGRAPHICAL HORIZONTAL DIFFUSION.
! SLEVDHU : FIRST  THRESHOLD FOR THE PRESSURE DEPENDENCY SCALED BY VP00
! SLEVDHU2: SECOND THRESHOLD FOR THE PRESSURE DEPENDENCY SCALED BY VP00
! NSREFDHU: THRESHOLD FOR THE TRUNCATION DEPENDENCY

!        CHARACTERISTIC TIMES FOR UNIFIED HORIZONTAL DIFFUSION.
! HDURVOR  : DIFFUSION OF VORTICITY
! HDURDIV  :              DIVERGENCE
! HDURT    :              TEMPERATURE
! HDURQ    :              HUMIDITY
! HDURPD   :              PRESSURE DEPARTURE (non hydrostatic)
! HDURVD   :              VERTICAL DIVERGENCE(non hydrostatic)
! HDURSV   :              PASSIVES SCALAR VARIABLES
! HDURSP   :              SURFACE PRESSURE

!        Characteristic times for Fourier space horizontal diffusion.
! HDFRVOR  : DIFFUSION OF VORTICITY
! HDFRDIV  :              DIVERGENCE
! HDFRT    :              TEMPERATURE
! HDFRQ    :              HUMIDITY
! HDFRPD   :              PRESSURE DEPARTURE (non hydrostatic)
! HDFRVD   :              VERTICAL DIVERGENCE(non hydrostatic)
! HDFRSV   :              PASSIVES SCALAR VARIABLES
! HDFRSP   :              SURFACE PRESSURE

! LEVEL AND WAVENUMBER DEPENDENT INVERSE CHAR. TIMES

! RDUVOR(NFLEVL,0:NSMAX)  : DIFFUSION OF VORTICITY
! RDUDIV(NFLEVL,0:NSMAX)  :              DIVERGENCE
! RDUT  (NFLEVL,0:NSMAX)  :              TEMPERATURE
! RDUQ  (NFLEVL,0:NSMAX)  :              HUMIDITY
! RDUPD (NFLEVL,0:NSMAX)  :              PRESSURE DEPARTURE (non hydrostatic)
! RDUVD (NFLEVL,0:NSMAX)  :              VERTICAL DIVERGENCE(non hydrostatic)
! RDUSV (NFLEVL,0:NSMAX)  :              PASSIVES SCALAR VARIABLES
! RDUSP (0:NSMAX)         :              SURFACE PRESSURE

! RDHU(NFLEVL*(2+NFTHER+NFPASS)+1,(NSMAX+1)*(NSMAX+2)/2,5):
!     UNIFIED HORIZONTAL DIFFUSION OPERATOR.

! HDUTIME: TDT (IF NOT, THE UNIFIED HORIZONTAL DIFFUSION OPERATOR
!          IS RECOMPUTED).

!======  QUANTITIES FOR ALL DIFFUSION SCHEMES ======

! RCORDIT(NFLEVG)         : CORRECTION TERM FOR DIFFUSION OF TEMPERATURE

!====== TERMS FOR NEW THERMODYNAMIC EQUATION =======

! RCORDIH(0:NFLEVG)       : VALUES AT HALF LEVELS
! RCORDIF(NFLEVG)         : VALUES AT FULL LEVELS

!==== MAXIMUM V-WINDS ALLOWED IN THE SEMI-LAGRANGIAN MODEL ====

! VMAX1 : IF V>VMAX1, WARNING.
! VMAX2 : IF V>VMAX2, CALL ABORT.

!================== SPECTRAL ENHANCED DIFFUSION =======================

! LFREIN  : switch to use spectral "enhanced diffusion" (.TRUE. if active)
! FLCCRI  : critical value of CFL criterion
! RFREIN  : constant for spectral "enhanced diffusion"

!================== DELTA FORMULATION =======================

! NDLNPR : NDLNPR=0: conventional formulation of delta, i.e. ln(P(l)/P(l-1)).
!          NDLNPR=1: formulation of delta used in non hydrostatic model,
!                    i.e. (P(l)-P(l-1))/SQRT(P(l)*P(l-1)).

!==== RAYLEIGH FRICTION ====

! RKRF(NFLEVG) : coefficient of Rayleigh friction 

!==== OTHER ITEMS ====


! RHYDR0 - upper boundary contition for hydrostatic
! RTEMRB - tuning temperature for upper radiative b. c. (LRUBC)

! LADVAMV : if TRUE advect "additional moisture vars" else not
      REAL,ALLOCATABLE:: RDIVOR(:,:) 
      REAL,ALLOCATABLE:: RDIDIV(:,:) 
      REAL,ALLOCATABLE:: RDITG(:,:) 
      REAL,ALLOCATABLE:: RDIQ(:,:) 
      REAL,ALLOCATABLE:: RDIPD(:,:) 
      REAL,ALLOCATABLE:: RDIVD(:,:) 
      REAL,ALLOCATABLE:: RDISV(:,:) 
      REAL,ALLOCATABLE:: RDISP(:) 
      REAL,ALLOCATABLE:: RCORDIT(:) 
      REAL,ALLOCATABLE:: RCORDIH(:) 
      REAL,ALLOCATABLE:: RCORDIF(:) 

      REAL,ALLOCATABLE:: GMR(:,:) 
      REAL,ALLOCATABLE:: RDUVOR(:,:) 
      REAL,ALLOCATABLE:: RDUDIV(:,:) 
      REAL,ALLOCATABLE:: RDUT(:,:) 
      REAL,ALLOCATABLE:: RDUQ(:,:) 
      REAL,ALLOCATABLE:: RDUPD(:,:) 
      REAL,ALLOCATABLE:: RDUVD(:,:) 
      REAL,ALLOCATABLE:: RDUSV(:,:) 
      REAL,ALLOCATABLE:: RDUSP(:) 
      REAL,ALLOCATABLE:: RDHU(:,:,:) 

      REAL,ALLOCATABLE:: RKRF(:) 

!=========== SEMI-IMPLICIT    ===================

! BETADT  : COEFFICENT FOR SEMI-IMPLICIT TREATMENT OF DIV AND TEMP
! BETAZQ  : COEFFICENT FOR SEMI-IMPLICIT TREATMENT OF VOR AND HUMIDITY
! XIDT    : COEFF. FOR ALTERNATIVE SECOND-ORDER AVERAGING IN 2TL SCHEME
! SIPR    : REFERENCE SURFACE PRESSURE
! SITR    : REFERENCE TEMPERATURE
! SIQR    : REFERENCE HUMIDITY
! SITIME  : =TDT (IF NOT, HELMHOLTZ MATRICES RECOMPUTED IN CNT4)
! REFGEO  : VALUE OF THE REFERENCE GEOPOTENTIEL (S.W.M.)
! SIRPRG  : AUXILLARY VARIABLE FOR SIGAM,SIGAMA
! SIRPRN  : AUXILLARY VARIABLE FOR SITNU,SITNUA
! NSITER  : NUMBER OF ITERATIONS OF THE S.-I. SCHEME (non hydrostatic only)

! SIALPH(NFLEVG)  : COEFFICIENTS OF HYDROSTATICS
! SILNPR(NFLEVG)  : LOG OF RATIO OF PRESSURES BETWEEN LEVELS
! SIDELP(NFLEVG)  : PRESSURE DIFFERENCES ACROSS LAYERS
! SIRDEL(NFLEVG)  : THEIR INVERSE
! SITLAH(0:NFLEVG): HALF-LEVEL PRESSURES
! SITLAF(NFLEVG)  : FULL-LEVEL PRESSURES
! SIDPHI(NFLEVG)  : GEOPOTENCIAL DIFFERENCES ACROSS LAYERS

! SCGMAP((NSMAX+1)*(NSMAX+2)/2,3): COEFFICIENTS FOR MULTIPLICATION BY
!                                  (GM**2) IN SPECTRAL SPACE.
! SIB(NFLEVG,NFLEVG)           : DIV ===> DP/DT=B.DIV
! SIMO(NFLEVG,NFLEVG)          : EIGEN VECTORS OF B
! SIMI(NFLEVG,NFLEVG)          : SIMO**-1
! SIVP(NFLEVG)                 : EIGENVALUES OF B
! SIHEG(NFLEVG,(NSMAX+1)*(NSMAX+2)/2,3), SIHEG2(NFLEVG,NSMAX+1,2:3):
!      HELMHOLZ OPERATOR IN CASE OF
!      SEMI-IMPLICIT COMPUTATIONS WITH NOT REDUCED DIVERGENCE.
! SITRICA(NSMAX,NFLEVG)  :   )  COEFFICIENTS USED IN TRIDIAGONAL
! SITRICB(NSMAX,NFLEVG)  :   )  SOLVER FOR THE VERTICALLY-COUPLED
! SITRICC(NSMAX,NFLEVG)  :   )  SEMI-IMPLICIT EQUATIONS


! SIRUB(0:NFLEVG)             :  Kernel of the operator
!                  SIGAM    SITNU
!           (T,ps) -----> P -----> (T,ps)
!  0 is for surface pressure (or its log)
!  1 to NFLEVG is for temperature
!                               t
! S2ETA(NFLEVG)              : S S SIRUB, where S is a Laplacian operator
!    used to eliminate the 2 delta eta wave in the vertical temperature field

! NORMV : SCALING OF VERTICAL EIGENMODES
!      0 : L2-NORM      1 : NEW SCALING (TEMPERTON, 09/91)
! VNORM : CONSTANT FOR NEW SCALING
      REAL,ALLOCATABLE:: SCGMAP(:,:) 
      REAL,ALLOCATABLE:: SIALPH(:) 
      REAL,ALLOCATABLE:: SILNPR(:) 
      REAL,ALLOCATABLE:: SIDELP(:) 
      REAL,ALLOCATABLE:: SIRDEL(:) 
      REAL,ALLOCATABLE:: SITLAH(:) 
      REAL,ALLOCATABLE:: SITLAF(:) 
      REAL,ALLOCATABLE:: SIDPHI(:) 
      REAL,ALLOCATABLE:: SIB(:,:) 
      REAL,ALLOCATABLE:: SIMO(:,:) 
      REAL,ALLOCATABLE:: SIMI(:,:) 
      REAL,ALLOCATABLE:: SIVP(:) 
      REAL,ALLOCATABLE:: SIHEG(:,:,:) 
      REAL,ALLOCATABLE:: SIHEG2(:,:,:) 
      REAL,ALLOCATABLE:: SITRICA(:,:) 
      REAL,ALLOCATABLE:: SITRICB(:,:) 
      REAL,ALLOCATABLE:: SITRICC(:,:) 
      REAL,ALLOCATABLE:: SIRUB(:) 
      REAL,ALLOCATABLE:: S2ETA(:) 
!=========== SURFACE PRESSURE REPR. ==================

! NLOSP   : 0 LOG OF SURFACE PRESSURE, 1 SURFACE PRESSURE

!=========== SEMI-LAGRANGIAN SWITCHES AND WEIGHTS ================

! NVLAG   :  switch for formulation or discretisation of continuity equation.
! NWLAG   :  switch for formulation or discretisation of momentum equations.
! NTLAG   :  switch for formulation or discretisation of temperature equation.
! NQLAG   :  switch for formulation or discretisation of moisture equation.
!            NxLAG=1 -> interpolation of R.H.S. of the corresponding eq.
!                       to the middle of the trajectory
!            NxLAG=2 -> averaging of R.H.S. of the corresponding eq.
!                       along the trajectory with the part corresponding
!                       to the departure point added to the t-dt term
!            NxLAG=3 -> averaging of R.H.S. of the corresponding eq.
!                       along the trajectory with the part corresponding
!                       to the departure point interpolated linearly
!            Note! NQLAG=3 not implemented
!                  With lagged physics NQLAG is meaningful only in the
!                  non-interpolating semi-lagrangian scheme
! NSPDLAG :  switch for formulation or discretisation of P-hat equation.
! NSVDLAG :  switch for formulation or discretisation of d-hat equation.
! NVINTSL :  TYPE OF VERTICAL EXTRAPOLATIONS.
!             1: No use of boundary values corresponding to eta=0 and eta=1.
!             2: Use of boundary values corresponding to eta=0 and eta=1.
! NITMP   :  Number of iterations for computing the medium point of the
!            semi-lagrangian trajectory.
! VESL    : UNCENTERING FACTOR FOR SEMI-LAGRANGIAN SCHEME
! LVADL   : .F.: IN THE NON INTERPOLATING VERTICAL SEMI-LAG SCHEME,
!                VERTICAL DERIVATIVES ARE COMPUTED WITH INTERLAYERS
!                DELTA P AND DELTA ETA.
! LVADL   : .T.: IN THE NON INTERPOLATING VERTICAL SEMI-LAG SCHEME,
!                VERTICAL DERIVATIVES ARE COMPUTED WITH LAYERS
!                DELTA P AND DELTA ETA.
! LVADRES : .F.: IN THE NON INTERPOLATING VERTICAL SEMI-LAG SCHEME,
!                CONVENTIONAL COMPUTATION OF RESIDUAL VERTICAL ADVECTIONS
!                (LIKE IN THE ECMWF MODEL).
! LVADRES : .T.: IN THE NON INTERPOLATING VERTICAL SEMI-LAG SCHEME,
!                COMPUTATION OF "EXACT" RESIDUAL VERTICAL ADVECTIONS.
! LQMW    :  Use quasi-monotone three-dimensional interpolations for wind
! LQMHW   :  Use quasi-monotone interpolations in the horizontal for wind
! LQMT    :  Use quasi-monotone three-dimensional interpolations for temperature
! LQMHT   :  Use quasi-monotone interpolations in the horizontal for temperature
! LQMP    :  Use quasi-monotone three-dimensional interpolations for cont. eq
! LQMHP   :  Use quasi-monotone interpolations in the horizontal for cont. eq
! LQMQ    :  Use quasi-monotone three-dimensional interpolations for humidity
! LQMHQ   :  Use quasi-monotone interpolations in the horizontal for humidity
! LQMV    :  Use quasi-monotone three-dimensional interpolations for 
!            passive variables
! LQMHV   :  Use quasi-monotone interpolations in the horizontal for 
!            passive variables
! LQMPD   :  Use quasi-monotone three-dimensional interpolations for P-hat eqn.
! LQMHPD  :  Use quasi-monotone interpolations in the horizontal for P-hat eqn.
! LQMVD   :  Use quasi-monotone three-dimensional interpolations for d-hat eqn.
! LQMHVD  :  Use quasi-monotone interpolations in the horizontal for d-hat eqn.

! LHVSV   :  Use Hermite vertical interpolations for passive scalars.

! LADVF   : if TRUE then use "advective" treatment of Coriolis terms
! LCORAN  : if TRUE analytical computation of 2*Omega*Vec*r when LADVF=.T.
! LIMPF   : if TRUE then use implicit treatment of Coriolis terms
! L2TLFF  : if TRUE then use refined treatment of Coriolis term in 2TL scheme
! LSETTLS : if TRUE then SETTLS two-time-level scheme
! LELTRA  : if TRUE then use "elegant" algorithm to find departure point
!           (only applicable in 2TL scheme for the shallow-water equations)
! LEVGO   : if TRUE then use "Eulerian V.grad(orography)" in SL continuity eqn
!           (Tanguay/Ritchie correction).
! L2TLAW  : .TRUE./.FALSE.: Accurate/Conventional discretisation of momentum
!           equation in the 2TL SL scheme.
! L2TLAT  : .TRUE./.FALSE.: Accurate/Conventional discretisation of temperature
!           equation in the 2TL SL scheme.
! NODEC   : Order of decentering (1 or 2).
! RCMSLP0 : Real for tuning of the Tanguay/Ritchie correction in SL continuity
!           equation.

! NSLTOR  :  switch for search of E- origin points of trajectories in Aladin:
!            1: origin is at the calculated crossing with the real zone.
!            2: origin is at the closest real zone point to the E-departure.
! VETAON  : VETAON*eta(layer nr 1)+(1.-VETAON)*eta(top) is the lower
!           value allowed for ETA of the origin/anterior point in
!           the 3D model.
! VETAOX  : VETAOX*eta(bottom layer)+(1.-VETAOX)*eta(ground) is the
!           upper value allowed for ETA of the origin/anterior point
!           in the 3D model.

! RCUDWL  :  Weights to compute zonal derivatives in CUD-5 interpolations.
! RCUDWM  :  Weights to compute meridian derivatives in CUD-5 interpolations.


      REAL,ALLOCATABLE:: RCUDWL(:) 
      REAL,ALLOCATABLE:: RCUDWM(:,:) 

      INTEGER NSREFDHU 
      INTEGER NLOSP 
      INTEGER NVLAG 
      INTEGER NWLAG 
      INTEGER NTLAG 
      INTEGER NQLAG 
      INTEGER NSPDLAG 
      INTEGER NSVDLAG 
      INTEGER NVINTSL 
      INTEGER NITMP 
      INTEGER NSITER 
      INTEGER NSREFDH 
      INTEGER NORMV 
      INTEGER NSLTOR 
      INTEGER NDLNPR 
      INTEGER NODEC 
      REAL TSTEP 
      REAL TDT 
      REAL REPS1 
      REAL REPS2 
      REAL RKROMA 
      REAL REPSP1 
      REAL REXPDH 
      REAL HDIRVOR 
      REAL HDIRDIV 
      REAL HDIRT 
      REAL HDIRQ 
      REAL HDIRPD 
      REAL HDIRVD 
      REAL HDIRSV 
      REAL HDIRSP 
      REAL HDUTIME 
      REAL RSTRETE 
      REAL REXPDHU 
      REAL SLEVDHU 
      REAL SLEVDHU2 
      REAL HDURVOR 
      REAL HDURDIV 
      REAL HDURT 
      REAL HDURQ 
      REAL HDURPD 
      REAL HDURVD 
      REAL HDURSV 
      REAL HDURSP 
      REAL BETADT 
      REAL BETAZQ 
      REAL REFGEO 
      REAL SIPR 
      REAL SITR 
      REAL SIQR 
      REAL SITIME 
      REAL SIRPRG 
      REAL SIRPRN 
      REAL FRANDH 
      REAL SLEVDH 
      REAL SLEVDH2 
      REAL VMXPLA 
      REAL VNORM 
      REAL VMAX1 
      REAL VMAX2 
      REAL VESL 
      REAL VESLA 
      REAL RHYDR0 
      REAL RTEMRB 
      REAL FLCCRI 
      REAL RFREIN 
      REAL REPSM1 
      REAL REPSM2 
      REAL RCMSLP0 
      REAL XIDT 
      REAL VETAON 
      REAL VETAOX 
      REAL HDFRVOR 
      REAL HDFRDIV 
      REAL HDFRT 
      REAL HDFRQ 
      REAL HDFRPD 
      REAL HDFRVD 
      REAL HDFRSV 
      REAL HDFRSP 
      LOGICAL LVADL 
      LOGICAL LVADRES 
      LOGICAL LFREIN 
      LOGICAL LADVAMV 
      LOGICAL LADVF 
      LOGICAL LCORAN 
      LOGICAL LIMPF 
      LOGICAL LQMW 
      LOGICAL LQMHW 
      LOGICAL LQMT 
      LOGICAL LQMHT 
      LOGICAL LQMP 
      LOGICAL LQMHP 
      LOGICAL LQMQ 
      LOGICAL LQMHQ 
      LOGICAL LQMV 
      LOGICAL LQMHV 
      LOGICAL LQMPD 
      LOGICAL LQMHPD 
      LOGICAL LQMVD 
      LOGICAL LQMHVD 
      LOGICAL L2TLAW 
      LOGICAL L2TLAT 
      LOGICAL LEVGO 
      LOGICAL L2TLFF 
      LOGICAL LHVSV 
      LOGICAL LSETTLS
      LOGICAL LELTRA 




!     ------------------------------------------------------------------
      END MODULE YOMDYN
