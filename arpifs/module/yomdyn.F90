MODULE YOMDYN

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     -------------------------------------------------------------------------

!*    Control variables for the DYNAMICS

!=========== TIME STEPPING ====================================================

! TSTEP   : length of the timestep in seconds
! TDT     : For leap-frog scheme:
!            2*TSTEP except at the first time step where it is TSTEP
!           For a two-time level scheme (semi-Lagrangian), TDT is always TSTEP.
! REPS1   : timefiltering constant applied to t-1
! REPS2   : timefiltering constant applied to t+1
! REPSM1  : timefiltering constant applied to t-1 (moisture vars.)
! REPSM2  : timefiltering constant applied to t+1 (moisture vars.)
! REPSP1  : timefiltering constant applied to t-1 for all surface fields

!====== NUMERICAL PART OF UNIFIED HORIZONTAL DIFFUSION SCHEME =================
!======= (COMPUTATIONAL SPHERE) ===============================================

! * CHARACTERISTIC TIMES:
! HDIRVOR  : for numerical diffusion of vorticity.
! HDIRDIV  : for numerical diffusion of divergence.
! HDIRT    : for numerical diffusion of temperature.
! HDIRQ    : for numerical diffusion of humidity.
! HDIRO3   : for numerical diffusion of thermodynamic ozon.
! HDIRPD   : for numerical diffusion of pressure departure (non hydrostatic).
! HDIRVD   : for numerical diffusion of vertical divergence (non hydrostatic).
! HDIRSV   : for numerical diffusion of passive scalars.
! HDIRSP   : for numerical diffusion of surface pressure.

! RRDXTAU  : overall intensity of HD 
! RDAMPDIV : coefficient for enhancing divergence HD
! LNEWHD   : only for ECMWF: "new" or "historical" values of HD set-up

! REXPDH   : order of the numerical diffusion 
!            (exponent for the wavenumber dependency).
! FRANDH   : threshold for the wavenumber dependency.
! SLEVDH   : first threshold for the pressure dependency scaled by VP00.
! SLEVDH2  : second threshold for the pressure dependency scaled by VP00.
! NSREFDH  : threshold for the truncation dependency.

! * LEVEL AND WAVENUMBER DEPENDENT INVERSE CHARACTERISTIC TIMES:
! RDIVOR(NFLEVL,0:NSMAX) : for numerical diffusion of vorticity.
! RDIDIV(NFLEVL,0:NSMAX) : for numerical diffusion of divergence.
! RDITG (NFLEVG,0:NSMAX) : for numerical diffusion of temperature.
! RDIGFL(NFLEVL,0:NSMAX) : for numerical diffusion of GFL vars.
! RDIPD (NFLEVL,0:NSMAX) : for numerical diffusion of pressure departure (NH).
! RDIVD (NFLEVL,0:NSMAX) : for numerical diffusion of vertical divergence (NH).
! RDISV (NFLEVL,0:NSMAX) : for numerical diffusion of passive scalars.
! RDISP (0:NSMAX)        : for numerical diffusion of surface pressure.

!====== GEOGRAPHICAL PART OF UNIFIED HORIZONTAL DIFFUSION SCHEME ==============

! * CHARACTERISTIC TIMES:
! HDURVOR  : for geographical diffusion of vorticity.
! HDURDIV  : for geographical diffusion of divergence.
! HDURT    : for geographical diffusion of temperature.
! HDURQ    : for geographical diffusion of humidity.
! HDURO3   : for geographical diffusion of thermodynamic ozon.
! HDURPD   : for geographical diffusion of pressure departure (non hydrostatic).
! HDURVD   : for geographical diffusion of vertical divergence (non hydrostatic).
! HDURSV   : for geographical diffusion of passive scalars.
! HDURSP   : for geographical diffusion of surface pressure.

! GMR((NSMAX+1)*(NSMAX+2)/2,3): coefficients for multiplication by
!                               (GM**r) in spectral space.

! RSTRETE  : value of GMR**(1/r) at the high resolution pole.
! REXPDHU  : order of the geographical horizontal diffusion
!            (exponent for the wavenumber dependency).
! SLEVDHU  : first threshold for the pressure dependency scaled by VP00.
! SLEVDHU2 : second threshold for the pressure dependency scaled by VP00.
! NSREFDHU : threshold for the truncation dependency.

! * LEVEL AND WAVENUMBER DEPENDENT INVERSE CHARACTERISTIC TIMES:
! RDUVOR(NFLEVL,0:NSMAX) : for geographical diffusion of vorticity.
! RDUDIV(NFLEVL,0:NSMAX) : for geographical diffusion of divergence.
! RDUT  (NFLEVL,0:NSMAX) : for geographical diffusion of temperature.
! RDUQ  (NFLEVL,0:NSMAX) : for geographical diffusion of humidity.
! RDUO3 (NFLEVL,0:NSMAX) : for geographical diffusion of thermodynamic ozon.
! RDUPD (NFLEVL,0:NSMAX) : for geographical diffusion of pressure departure (NH).
! RDUVD (NFLEVL,0:NSMAX) : for geographical diffusion of vertical divergence (NH).
! RDUSV (NFLEVL,0:NSMAX) : for geographical diffusion of passive scalars.
! RDUSP (0:NSMAX)        : for geographical diffusion of surface pressure.

! RDHU(NFLEVL*NF3D+1,(NSMAX+1)*(NSMAX+2)/2,5): unified horizontal
!  diffusion operator.

! HDUTIME: TDT (if not, the unified horizontal diffusion operator
!          is recomputed).

!======  HORIZONTAL DIFFUSION SCHEME IN FOURIER SPACE =========================

! * CHARACTERISTIC TIMES:
! HDFRVOR  : for Fourier diffusion of vorticity.
! HDFRDIV  : for Fourier diffusion of divergence.
! HDFRT    : for Fourier diffusion of temperature.
! HDFRQ    : for Fourier diffusion of humidity.
! HDFRO3   : for Fourier diffusion of thermodynamic ozon.
! HDFRPD   : for Fourier diffusion of pressure departure (non hydrostatic).
! HDFRVD   : for Fourier diffusion of vertical divergence (non hydrostatic).
! HDFRSV   : for Fourier diffusion of passive scalars.
! HDFRSP   : for Fourier diffusion of surface pressure.

!====== SEMI-LAGRANGIAN HORIZONTAL DIFFUSION SCHEME (SLHD) ====================

! SLHDA   :    Scaling factor of the deformation in f(d) function
!              (including the model resolution correction)
! SLHDB   :    Exponent of the deformation in f(d) function
! SLHDAB  :    Increment of SLHDA for the points with
!              origine point outside the model domain
! SLHDD0  :    Treshold for deformation tensor enhancement
! HHDx    :    Ratio estimating the e-fold. time of refference
!              spectral diffusion (i.e. for levels where 
!              Pst > SLEVDH * Pref . The true values of HDIRx
!              for such levels will be given as: HDIRx/HHDx)
! HHDVOR  :    relevant to HDIRVOR
! HHDDIV  :    relevant to HDIRDIV
! HHDT    :    relevant to HDIRT
! HHDQ    :    relevant to HDIRQ
! HHDO3   :    relevant to HDIRO3
! HHDPD   :    relevant to HDIRPD
! HHDVD   :    relevant to HDIRVD
! REXPDHT :    The minimum order of spectral horizontal 
!              diffusion reached above VPSHDOT
! VPSHDOT :    Vertical profile of spectral horizontal diffusion
!              threshold. Above this value of PDILEV, the
!              spectral HD will be of REXPDHTth order and
!              HDIRx/HHDx e-folding time. 
! ALPHINT :    Limit for the interval of enhancing linear
!              S-L interpolation by smoother (should be
!              within the interval <0,0.5>)
! GAMMAX  :    Maximum value for the Gamma function (the weight
!              of the smoother for the diffusive S-L interpolator)
! SLHDKMAX:    Maximum value for the Kappa function

!================== SPECTRAL ENHANCED DIFFUSION ===============================

! LFREIN  : switch to use spectral "enhanced diffusion" (.TRUE. if active)
! LFREINF : same as LFREIN but computed only at STEPO 0 of non-linear run
! LCHDIF  : change diffusion coefficients if LFREINF
! FLCCRI  : critical value of CFL criterion
! RFREIN  : constant for spectral "enhanced diffusion".

!======  QUANTITIES TO CHANGE THE VARIABLE IN THE T-EQN =======================

! RCORDIT(NFLEVG)    : correction term at full-levels for diffusion of T.
! RCORDIH(0:NFLEVG)  : correction term at half-levels for SL T-eqn if RCMSMP0/=0
! RCORDIF(NFLEVG)    : correction term at full-levels for SL T-eqn if RCMSMP0/=0

!==== MAXIMUM V-WINDS ALLOWED IN THE SEMI-LAGRANGIAN MODEL ====================

! VMAX1   : if V>VMAX1 (SM) or SQRT(U**2+V**2)>VMAX1 (DM),
!           warning in the SL scheme.
! VMAX2   : if V>VMAX2 (SM) or SQRT(U**2+V**2)>VMAX2 (DM),
!           abort in the SL scheme.

!================== DELTA FORMULATION =========================================

! NDLNPR : NDLNPR=0: conventional formulation of delta, i.e. ln(P(l)/P(l-1)).
!          NDLNPR=1: formulation of delta used in non hydrostatic model,
!                    i.e. (P(l)-P(l-1))/SQRT(P(l)*P(l-1)).

!==== RAYLEIGH FRICTION =======================================================

! RKRF(NFLEVG) : coefficient of Rayleigh friction
 
!==== VERTICAL FILTER ========================================================

! LVERFLT : switch to use filter in the vertical 
! REPSVFVO: coefficient for 2-del-eta vertical filter on vorticity
! REPSVFDI: coefficient for 2-del-eta vertical filter on divergence
! NLEVVF  : vertical filter applied for levs 1 to NLEVVF
! LVERAVE_HLUV: switch to filter (vertically) the half-level wind
!               which is computed in routine GPHLUV.

!==== UPPER RADIATIVE BOUNDARY CONDITION ======================================

! RHYDR0 - upper boundary contition for hydrostatic
! RTEMRB - tuning temperature for upper radiative b. c. (LRUBC)
! NRUBC   : control of radiative upper boundary condition :
!           =0 <=> non computation
!           =1 <=> computation on the forecast field
!           =2 <=> computation on the departure of the forecast from the coupling field

!==== SEMI-IMPLICIT SCHEME AND VERTICAL EIGENMODES  ===========================

! BETADT  : coefficient for the semi-implicit treatment of divergence,
!           temperature, continuity (and NH if required) equations.
! REFGEO  : reference geopotentiel for shallow-water model.
! SIPR    : reference surface pressure.
! SITR    : reference temperature.
! SITRA   : acoustic reference temperature.
! SITRUB : ref. temper. for SI corr. of temper.(for LRUBC=.T.)
! SIPRUB : coef. for SI corr. of surf. press.  (for LRUBC=.T.)
! SITIME  : =TDT (if not, Helmholtz matrices are recomputed in CNT4).
! SIRPRG  : auxiliary variable for SIGAM,SIGAMA.
! SIRPRN  : auxiliary variable for SITNU,SITNUA
! NSITER  : number of iterations to treat the non linear semi-implicit terms
!           in the non-hydrostatic scheme.
! LSIMPLE_FIRST, LSIMPLE_ITER, LSIMPLE_LAST  :
!             for LFULLIMP or LNHDYN - simple or complex step
! NCURRENT_ITER : for LFULLIMP or LNHDYN -  iteration

! * PRESSURES LINKED TO A REFERENCE PRESSURE = SIPR
! SIALPH(NFLEVG)  : coefficients "alpha" of hydrostatics.
! SILNPR(NFLEVG)  : Log of ratio of pressures between levels.
! SIDELP(NFLEVG)  : pressure differences across layers.
! SIRDEL(NFLEVG)  : their inverse.
! SITLAH(0:NFLEVG): half-level pressures.
! SITLAF(NFLEVG)  : full-level pressures.
! SIDPHI(NFLEVG)  : geopotential differences across layers.

! SCGMAP((NSMAX+1)*(NSMAX+2)/2,3): coefficients for multiplication by (GM**2)
!                                  in spectral space.
! SIB(NFLEVG,NFLEVG)   : operator "B" of the SI scheme (DIV ===> DP/DT=B.DIV).
! SIMO(NFLEVG,NFLEVG)  : eigenvectors of "B".
! SIMI(NFLEVG,NFLEVG)  : SIMO**-1
! SIVP(NFLEVG)         : eigenvalues of "B".
! SIHEG(NFLEVG,(NSMAX+1)*(NSMAX+2)/2,3), SIHEG2(NFLEVG,NSMAX+1,2:3):
!  Helmholtz operator in case of SI computations with not reduced divergence. 
! SITRICA(NSMAX,NFLEVG):   )  coefficients used in tridiagonal solver
! SITRICB(NSMAX,NFLEVG):   )  for the vertically-coupled semi-implicit
! SITRICC(NSMAX,NFLEVG):   )  equations (case LSITRIC=T).

! SIRUB(0:NFLEVG)             :  Kernel of the operator
!                  SIGAM    SITNU
!           (T,ps) -----> P -----> (T,ps)
!  0 is for surface pressure (or its log)
!  1 to NFLEVG is for temperature
!                               t
! S2ETA(NFLEVG)              : S S SIRUB, where S is a Laplacian operator
!    used to eliminate the 2 delta eta wave in the vertical temperature field

! VNORM : constant for new scaling.

!=========== SEMI-LAGRANGIAN SWITCHES AND WEIGHTS =============================
!=========== + ADDITIONAL "ADVECTION" SWITCHES ALSO USED IN EULERIAN ========== 

! * Switches NxLAG:
! NVLAG   :  switch for formulation or discretisation of continuity equation.
! NWLAG   :  switch for formulation or discretisation of momentum equations.
! NTLAG   :  switch for formulation or discretisation of temperature equation.
! NSPDLAG :  switch for formulation or discretisation of P-hat equation.
! NSVDLAG :  switch for formulation or discretisation of d-hat equation.
! Remarks about NxLAG:
! a) possible value for NxLAG:
!    NxLAG=1 -> interpolation of R.H.S. of the corresponding eq.
!               to the middle of the trajectory
!    NxLAG=2 -> averaging of R.H.S. of the corresponding eq.
!               along the trajectory with the part corresponding
!               to the departure point added to the t-dt term
!    NxLAG=3 -> averaging of R.H.S. of the corresponding eq.
!               along the trajectory with the part corresponding
!               to the departure point interpolated linearly
! c) For NVLAG and 2D model: 
!    NVLAG>0 stands for the conventional formulation of continuity equation.
!    NVLAG<0 stands for the Lagrangian formulation of continuity equation:
!     in this case the remark a) is valid for ABS(NVLAG).

! * Research of semi-Lagrangian trajectory:
! NITMP   : Number of iterations for computing the medium point of the
!           semi-lagrangian trajectory.
! VETAON  : VETAON*eta(layer nr 1)+(1.-VETAON)*eta(top) is the lower
!           value allowed for ETA of the origin/anterior point in
!           the 3D model.
! VETAOX  : VETAOX*eta(bottom layer)+(1.-VETAOX)*eta(ground) is the
!           upper value allowed for ETA of the origin/anterior point
!           in the 3D model.
! LSETTLS : type of extrapolations needed in the algorithm of trajectory
!           research in the 2TL SL scheme.
!           .F.: linear extrapolations (conventional algorithm).
!           .T.: stable extrapolations combining spatio-temporal extrapolations.
! LELTRA  : if TRUE then use "elegant" algorithm to find departure point
!           (only applicable in 2TL scheme for the shallow-water equations)
! RW2TLFF : when computing the refined position of the origin point for
!           Coriolis term, the new wind used is:
!           0.5*RW2TLFF*(V(F)+V(O)) + (1-RW2TLFF)*V(M)

! * Uncentering factor in the semi-Lagrangian scheme:
! VESL    : first order uncentering factor applied to non linear and linear
!           terms.
! XIDT    : pseudo-second order uncentering factor applied to linear terms,
!           when an alternative second-order averaging is required in the 
!           2TL SL scheme.

! * Switches for use of quasi-monotone interpolations:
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

! * Switches for use of Hermite vertical interpolations:
! LHVO3   :  Use Hermite vertical interpolations for thermodynamic ozon.
! LHVSV   :  Use Hermite vertical interpolations for passive scalars.

! * Treatment of Coriolis term:
! LADVF   : if TRUE then use "advective" treatment of Coriolis terms (SL);
!           in this case 2*Omega*Vec*r is computed analytically.
! LIMPF   : if TRUE then use implicit treatment of Coriolis terms (EUL and SL)
! L2TLFF  : if TRUE then use refined treatment of Coriolis term in 2TLSL scheme
!           (can be currently used also with the 3TL SL vertical interpolating
!           scheme).

! * Change variable with an Eulerian treatment of orography:
! RCMSLP0 : Real for tuning of the Tanguay/Ritchie correction in SL continuity
!           and temperature equations for 3D model.

! LADVAMV : if TRUE advect "additional moisture vars" else not

!=========== RELAXATION OF THIN LAYER HYPOTHESIS ==============================
! (for more details about "rs", "Ts" see routines gpvcrs.F90 and gpvcts.F90)

! VCPR    : reference pressure (the pressure layer where "rs=a")
! VCTR    : reference temperature (VCTR=Ts(pressure=VCPR))
! VCAK    : coefficient alpha_K used in tha analytic formula of "Ts".
! LADVFW  : as LADVF but for term "-2 Omega vec W k".

!     -------------------------------------------------------------------------

REAL(KIND=JPRB) :: TSTEP
REAL(KIND=JPRB) :: TDT
REAL(KIND=JPRB) :: REPS1
REAL(KIND=JPRB) :: REPS2
REAL(KIND=JPRB) :: REPSM1
REAL(KIND=JPRB) :: REPSM2
REAL(KIND=JPRB) :: REPSP1

REAL(KIND=JPRB) :: HDIRVOR
REAL(KIND=JPRB) :: HDIRDIV
REAL(KIND=JPRB) :: HDIRT
REAL(KIND=JPRB) :: HDIRQ
REAL(KIND=JPRB) :: HDIRO3
REAL(KIND=JPRB) :: HDIRPD
REAL(KIND=JPRB) :: HDIRVD
REAL(KIND=JPRB) :: HDIRSV
REAL(KIND=JPRB) :: HDIRSP
REAL(KIND=JPRB) :: RRDXTAU
REAL(KIND=JPRB) :: RDAMPDIV
LOGICAL :: LNEWHD
REAL(KIND=JPRB) :: REXPDH
REAL(KIND=JPRB) :: FRANDH
REAL(KIND=JPRB) :: SLEVDH
REAL(KIND=JPRB) :: SLEVDH2
INTEGER(KIND=JPIM) :: NSREFDH
REAL(KIND=JPRB),ALLOCATABLE:: RDIVOR(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDIDIV(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDITG(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDIGFL(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDIPD(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDIVD(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDISV(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDISP(:)

REAL(KIND=JPRB) :: HDURVOR
REAL(KIND=JPRB) :: HDURDIV
REAL(KIND=JPRB) :: HDURT
REAL(KIND=JPRB) :: HDURQ
REAL(KIND=JPRB) :: HDURO3
REAL(KIND=JPRB) :: HDURPD
REAL(KIND=JPRB) :: HDURVD
REAL(KIND=JPRB) :: HDURSV
REAL(KIND=JPRB) :: HDURSP
REAL(KIND=JPRB),ALLOCATABLE:: GMR(:,:)
REAL(KIND=JPRB) :: RSTRETE
REAL(KIND=JPRB) :: REXPDHU
REAL(KIND=JPRB) :: SLEVDHU
REAL(KIND=JPRB) :: SLEVDHU2
INTEGER(KIND=JPIM) :: NSREFDHU
REAL(KIND=JPRB),ALLOCATABLE:: RDUVOR(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDUDIV(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDUT(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDUQ(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDUO3(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDUPD(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDUVD(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDUSV(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RDUSP(:)
REAL(KIND=JPRB),ALLOCATABLE:: RDHU(:,:,:)
REAL(KIND=JPRB) :: HDUTIME

REAL(KIND=JPRB) :: HDFRVOR
REAL(KIND=JPRB) :: HDFRDIV
REAL(KIND=JPRB) :: HDFRT
REAL(KIND=JPRB) :: HDFRQ
REAL(KIND=JPRB) :: HDFRO3
REAL(KIND=JPRB) :: HDFRPD
REAL(KIND=JPRB) :: HDFRVD
REAL(KIND=JPRB) :: HDFRSV
REAL(KIND=JPRB) :: HDFRSP

REAL(KIND=JPRB) :: SLHDA
REAL(KIND=JPRB) :: SLHDB
REAL(KIND=JPRB) :: SLHDAB
REAL(KIND=JPRB) :: SLHDD0
REAL(KIND=JPRB) :: HHDVOR
REAL(KIND=JPRB) :: HHDDIV
REAL(KIND=JPRB) :: HHDT
REAL(KIND=JPRB) :: HHDQ
REAL(KIND=JPRB) :: HHDO3
REAL(KIND=JPRB) :: HHDPD
REAL(KIND=JPRB) :: HHDVD
REAL(KIND=JPRB) :: REXPDHT
REAL(KIND=JPRB) :: VPSHDOT
REAL(KIND=JPRB) :: ALPHINT
REAL(KIND=JPRB) :: GAMMAX
REAL(KIND=JPRB) :: SLHDKMAX

LOGICAL :: LFREIN
REAL(KIND=JPRB) :: FLCCRI
REAL(KIND=JPRB) :: RFREIN

REAL(KIND=JPRB),ALLOCATABLE:: RCORDIT(:)
REAL(KIND=JPRB),ALLOCATABLE:: RCORDIH(:)
REAL(KIND=JPRB),ALLOCATABLE:: RCORDIF(:)

REAL(KIND=JPRB) :: VMAX1
REAL(KIND=JPRB) :: VMAX2

INTEGER(KIND=JPIM) :: NDLNPR

REAL(KIND=JPRB),ALLOCATABLE:: RKRF(:)

REAL(KIND=JPRB) :: RHYDR0
REAL(KIND=JPRB) :: RTEMRB
INTEGER(KIND=JPIM) :: NRUBC

REAL(KIND=JPRB) :: BETADT
REAL(KIND=JPRB) :: REFGEO
REAL(KIND=JPRB) :: SIPR
REAL(KIND=JPRB) :: SITR
REAL(KIND=JPRB) :: SITRA
REAL(KIND=JPRB) :: SITRUB
REAL(KIND=JPRB) :: SIPRUB
REAL(KIND=JPRB) :: SITIME
REAL(KIND=JPRB) :: SIRPRG
REAL(KIND=JPRB) :: SIRPRN
INTEGER(KIND=JPIM) :: NSITER
LOGICAL :: LSIMPLE_FIRST, LSIMPLE_LAST, LSIMPLE_ITER
INTEGER(KIND=JPIM) :: NCURRENT_ITER

REAL(KIND=JPRB),ALLOCATABLE:: SIALPH(:)
REAL(KIND=JPRB),ALLOCATABLE:: SILNPR(:)
REAL(KIND=JPRB),ALLOCATABLE:: SIDELP(:)
REAL(KIND=JPRB),ALLOCATABLE:: SIRDEL(:)
REAL(KIND=JPRB),ALLOCATABLE:: SITLAH(:)
REAL(KIND=JPRB),ALLOCATABLE:: SITLAF(:)
REAL(KIND=JPRB),ALLOCATABLE:: SIDPHI(:)
REAL(KIND=JPRB),ALLOCATABLE:: SCGMAP(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SIB(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SIMO(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SIMI(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SIVP(:)
REAL(KIND=JPRB),ALLOCATABLE:: SIHEG(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SIHEG2(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SITRICA(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SITRICB(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SITRICC(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SIRUB(:)
REAL(KIND=JPRB),ALLOCATABLE:: S2ETA(:)
REAL(KIND=JPRB) :: VNORM

INTEGER(KIND=JPIM) :: NVLAG
INTEGER(KIND=JPIM) :: NWLAG
INTEGER(KIND=JPIM) :: NTLAG
INTEGER(KIND=JPIM) :: NSPDLAG
INTEGER(KIND=JPIM) :: NSVDLAG
INTEGER(KIND=JPIM) :: NITMP
REAL(KIND=JPRB) :: VETAON
REAL(KIND=JPRB) :: VETAOX
LOGICAL :: LSETTLS
LOGICAL :: LELTRA
REAL(KIND=JPRB) :: RW2TLFF
REAL(KIND=JPRB) :: VESL
REAL(KIND=JPRB) :: XIDT
LOGICAL :: LQMW
LOGICAL :: LQMHW
LOGICAL :: LQMT
LOGICAL :: LQMHT
LOGICAL :: LQMP
LOGICAL :: LQMHP
LOGICAL :: LQMQ
LOGICAL :: LQMHQ
LOGICAL :: LQMV
LOGICAL :: LQMHV
LOGICAL :: LQMPD
LOGICAL :: LQMHPD
LOGICAL :: LQMVD
LOGICAL :: LQMHVD

LOGICAL :: LHVO3
LOGICAL :: LHVSV

LOGICAL :: LADVF
LOGICAL :: LIMPF
LOGICAL :: L2TLFF

REAL(KIND=JPRB) :: RCMSLP0

LOGICAL :: LFREINF
LOGICAL :: LCHDIF

LOGICAL :: LADVAMV

LOGICAL :: LVERFLT
REAL(KIND=JPRB) :: REPSVFVO
REAL(KIND=JPRB) :: REPSVFDI
INTEGER(KIND=JPIM) :: NLEVVF
LOGICAL :: LVERAVE_HLUV

REAL(KIND=JPRB) :: VCPR
REAL(KIND=JPRB) :: VCTR
REAL(KIND=JPRB) :: VCAK
LOGICAL :: LADVFW

!     ------------------------------------------------------------------
END MODULE YOMDYN
