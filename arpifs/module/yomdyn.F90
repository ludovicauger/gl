MODULE YOMDYN


#include "tsmbkind.h"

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

! REXPDH   : order of the numerical diffusion 
!            (exponent for the wavenumber dependency).
! FRANDH   : threshold for the wavenumber dependency.
! RPRESCR  : Pressure Lvl above which horizontal diffusion reinforced in ALADIN
! SLEVDH   : first threshold for the pressure dependency scaled by VP00.
! SLEVDH2  : second threshold for the pressure dependency scaled by VP00.
! NSREFDH  : threshold for the truncation dependency.

! * LEVEL AND WAVENUMBER DEPENDENT INVERSE CHARACTERISTIC TIMES:
! RDIVOR(NFLEVL,0:NSMAX) : for numerical diffusion of vorticity.
! RDIDIV(NFLEVL,0:NSMAX) : for numerical diffusion of divergence.
! RDITG (NFLEVG,0:NSMAX) : for numerical diffusion of temperature.
! RDIQ  (NFLEVL,0:NSMAX) : for numerical diffusion of humidity.
! RDIO3 (NFLEVL,0:NSMAX) : for numerical diffusion of thermodynamic ozon.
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

! RDHU(NFLEVL*(2+NFTHER+NFPASS)+1,(NSMAX+1)*(NSMAX+2)/2,5): unified horizontal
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

!================== SPECTRAL ENHANCED DIFFUSION ===============================

! LFREIN  : switch to use spectral "enhanced diffusion" (.TRUE. if active)
! LFREINF : same as LFREIN but computed only at STEPO 0 of non-linear run
! LCHDIF  : change diffusion coefficients if LFREINF
! FLCCRI  : critical value of CFL criterion
! RFREIN  : constant for spectral "enhanced diffusion".

!======  QUANTITIES TO CHANGE THE VARIABLE IN THE T-EQN =======================

! RCORDIT(NFLEVG)    : correction term at full-levels for diffusion of T.
! RCORDIH(0:NFLEVG)  : correction term at half-levels for SL T-eqn if LEVGO=T.
! RCORDIF(NFLEVG)    : correction term at full-levels for SL T-eqn if LEVGO=T.

!==== MAXIMUM V-WINDS ALLOWED IN THE SEMI-LAGRANGIAN MODEL ====================

! VMXPLA  : if SQRT(U**2+V**2)>VMXPLA,
!           abort in the zonal diagnostics routine ZODIDY.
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
! BETAZQ  : coefficient for the semi-implicit treatment of vorticity and
!           humidity equations.
! REFGEO  : reference geopotentiel for shallow-water model.
! SIPR    : reference surface pressure.
! SITR    : reference temperature.
! SIQR    : reference humidity.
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

! NORMV : scaling of vertical eigenmodes.
!         0 : L2-norm
!         1 : new scaling (TEMPERTON, 09/91)
! VNORM : constant for new scaling.

!=========== SURFACE PRESSURE REPR. ===========================================

! NLOSP : switch for type of variable used in the 3D continuity equation.
!         0: log of surface pressure.
!         1: surface pressure.

!=========== SEMI-LAGRANGIAN SWITCHES AND WEIGHTS =============================
!=========== + ADDITIONAL "ADVECTION" SWITCHES ALSO USED IN EULERIAN ========== 

! * Switches NxLAG:
! NVLAG   :  switch for formulation or discretisation of continuity equation.
! NWLAG   :  switch for formulation or discretisation of momentum equations.
! NTLAG   :  switch for formulation or discretisation of temperature equation.
! NQLAG   :  switch for formulation or discretisation of moisture equation.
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
! b) NQLAG=3 is not implemented
!    NQLAG is meaningful only in the non-interpolating semi-lagrangian scheme
! c) For NVLAG and 2D model: 
!    NVLAG>0 stands for the conventional formulation of continuity equation.
!    NVLAG<0 stands for the Lagrangian formulation of continuity equation:
!     in this case the remark a) is valid for ABS(NVLAG).


! * Research of semi-Lagrangian trajectory:
! NITMP   : Number of iterations for computing the medium point of the
!           semi-lagrangian trajectory.
! NSLTOR  : switch for search of E- origin points of trajectories in Aladin:
!           1: origin is at the calculated crossing with the real zone.
!           2: origin is at the closest real zone point to the E-departure.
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
! LCUTRA  : T/F: Cubic/Linear interpolations for the wind quantity used in
!           the algorithm of research trajectory
!           (currently available for 2D model only).
! RWTORO  : when computing the refined position of the origin point
!           (options LRADVTORO or L2TLFF), the new wind used is:
!           0.5*RWTORO*(V(F)+V(O)) + (1-RWTORO)*V(M)

! * Uncentering factor in the semi-Lagrangian scheme:
! VESL    : first order uncentering factor applied to non linear and linear
!           terms.
! XIDT    : pseudo-second order uncentering factor applied to linear terms,
!           when an alternative second-order averaging is required in the 
!           2TL SL scheme.

! * Options for 3TL vertical non interpolating SL scheme:
! LVADRES : way of computing the vertical residual advections.
!           .F.: conventional computation of residual vertical advections,
!                according to (Ritchie,1986).
!           .T.: a more accurate way of computing the residual vertical
!                advections.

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
! LADVF   : if TRUE then use "advective" treatment of Coriolis terms (SL)
! LCORAN  : if TRUE analytical computation of 2*Omega*Vec*r when LADVF=.T. (SL)
! LIMPF   : if TRUE then use implicit treatment of Coriolis terms (EUL and SL)
! L2TLFF  : if TRUE then use refined treatment of Coriolis term in 2TLSL scheme
!           (can be currently used also with the 3TL SL vertical interpolating
!           scheme).

! * Change variable with an Eulerian treatment of orography:
! LEVGO   : if TRUE then use "Eulerian V.grad(orography)" in SL continuity
!           and T equations (Tanguay/Ritchie correction) for 3D model, in SL
!           continuity equation for 2D model.
! RCMSLP0 : Real for tuning of the Tanguay/Ritchie correction in SL continuity
!           and temperature equations for 3D model.

! * Controls the intensity of the residual horizontal advection when
!   using the LRADVTORO option in the SL scheme, to avoid instability.
! VCFLTORO: undimensioned threshold defining the CFL criterion for the
!           LRADVTORO option.
! VMAXTORO: in the SL scheme with refined computation of the origin point
!           + residual advection (lradvtoro=.true.), maxumum value authorized
!           for the module of the advection wind in order to respect the
!           CFL criterion.

! LADVAMV : if TRUE advect "additional moisture vars" else not

! RCUDWL  : weights to compute zonal derivatives in CUD-5 interpolations.
! RCUDWM  : weights to compute meridian derivatives in CUD-5 interpolations.

!=========== RELAXATION OF THIN LAYER HYPOTHESIS ==============================
! (for more details about "rs", "Ts" see routines gpvcrs.F90 and gpvcts.F90)

! VCPR    : reference pressure (the pressure layer where "rs=a")
! VCTR    : reference temperature (VCTR=Ts(pressure=VCPR))
! VCAK    : coefficient alpha_K used in tha analytic formula of "Ts".
! LADVFW  : as LADVF but for term "-2 Omega vec W k".

!=========== VARIABLES IN NON-HYDROSTATIC MODEL ===============================

! NPDVAR : switch for type of variable used for pressure departure
!         0: P_hat = (p-pi)/pisi
!         1: P = (p-pi)/pi
!         2: q_hat = ln(p/pi)

! NVDVAR : switch for type of variable used for pseudo vertical divergence
!         0: d_hat = -g (pisi/(msi.R.Tsi)) d_parc w/d_parc eta
!         1: d1 = -g (pisi/(msi.R.T)) d_parc w/d_parc eta
!         2: d2 = -g (pi/(m.R.T)) d_parc w/d_parc eta
!         3: d3 = -g (p/(m.R.T)) d_parc w/d_parc eta

!     -------------------------------------------------------------------------

REAL_B :: TSTEP
REAL_B :: TDT
REAL_B :: REPS1
REAL_B :: REPS2
REAL_B :: REPSM1
REAL_B :: REPSM2
REAL_B :: REPSP1

REAL_B :: HDIRVOR
REAL_B :: HDIRDIV
REAL_B :: HDIRT
REAL_B :: HDIRQ
REAL_B :: HDIRO3
REAL_B :: HDIRPD
REAL_B :: HDIRVD
REAL_B :: HDIRSV
REAL_B :: HDIRSP
REAL_B :: REXPDH
REAL_B :: FRANDH
REAL_B :: RPRESCR
REAL_B :: SLEVDH
REAL_B :: SLEVDH2
INTEGER_M :: NSREFDH
REAL_B,ALLOCATABLE:: RDIVOR(:,:)
REAL_B,ALLOCATABLE:: RDIDIV(:,:)
REAL_B,ALLOCATABLE:: RDITG(:,:)
REAL_B,ALLOCATABLE:: RDIQ(:,:)
REAL_B,ALLOCATABLE:: RDIO3(:,:)
REAL_B,ALLOCATABLE:: RDIPD(:,:)
REAL_B,ALLOCATABLE:: RDIVD(:,:)
REAL_B,ALLOCATABLE:: RDISV(:,:)
REAL_B,ALLOCATABLE:: RDISP(:)

REAL_B :: HDURVOR
REAL_B :: HDURDIV
REAL_B :: HDURT
REAL_B :: HDURQ
REAL_B :: HDURO3
REAL_B :: HDURPD
REAL_B :: HDURVD
REAL_B :: HDURSV
REAL_B :: HDURSP
REAL_B,ALLOCATABLE:: GMR(:,:)
REAL_B :: RSTRETE
REAL_B :: REXPDHU
REAL_B :: SLEVDHU
REAL_B :: SLEVDHU2
INTEGER_M :: NSREFDHU
REAL_B,ALLOCATABLE:: RDUVOR(:,:)
REAL_B,ALLOCATABLE:: RDUDIV(:,:)
REAL_B,ALLOCATABLE:: RDUT(:,:)
REAL_B,ALLOCATABLE:: RDUQ(:,:)
REAL_B,ALLOCATABLE:: RDUO3(:,:)
REAL_B,ALLOCATABLE:: RDUPD(:,:)
REAL_B,ALLOCATABLE:: RDUVD(:,:)
REAL_B,ALLOCATABLE:: RDUSV(:,:)
REAL_B,ALLOCATABLE:: RDUSP(:)
REAL_B,ALLOCATABLE:: RDHU(:,:,:)
REAL_B :: HDUTIME

REAL_B :: HDFRVOR
REAL_B :: HDFRDIV
REAL_B :: HDFRT
REAL_B :: HDFRQ
REAL_B :: HDFRO3
REAL_B :: HDFRPD
REAL_B :: HDFRVD
REAL_B :: HDFRSV
REAL_B :: HDFRSP

LOGICAL LFREIN
REAL_B :: FLCCRI
REAL_B :: RFREIN

REAL_B,ALLOCATABLE:: RCORDIT(:)
REAL_B,ALLOCATABLE:: RCORDIH(:)
REAL_B,ALLOCATABLE:: RCORDIF(:)

REAL_B :: VMXPLA
REAL_B :: VMAX1
REAL_B :: VMAX2

INTEGER_M :: NDLNPR

REAL_B,ALLOCATABLE:: RKRF(:)

REAL_B :: RHYDR0
REAL_B :: RTEMRB
INTEGER_M :: NRUBC

REAL_B :: BETADT
REAL_B :: BETAZQ
REAL_B :: REFGEO
REAL_B :: SIPR
REAL_B :: SITR
REAL_B :: SITRUB
REAL_B :: SIPRUB
REAL_B :: SIQR
REAL_B :: SITIME
REAL_B :: SIRPRG
REAL_B :: SIRPRN
INTEGER_M :: NSITER
LOGICAL LSIMPLE_FIRST, LSIMPLE_LAST, LSIMPLE_ITER
INTEGER_M :: NCURRENT_ITER

REAL_B,ALLOCATABLE:: SIALPH(:)
REAL_B,ALLOCATABLE:: SILNPR(:)
REAL_B,ALLOCATABLE:: SICLNPR(:)
REAL_B,ALLOCATABLE:: SIDELP(:)
REAL_B,ALLOCATABLE:: SICDELP(:)
REAL_B,ALLOCATABLE:: SIRDEL(:)
REAL_B,ALLOCATABLE:: SICRDEL(:)
REAL_B,ALLOCATABLE:: SITLAH(:)
REAL_B,ALLOCATABLE:: SITLAF(:)
REAL_B,ALLOCATABLE:: SIDPHI(:)
REAL_B,ALLOCATABLE:: SICDPHI(:)
REAL_B,ALLOCATABLE:: SCGMAP(:,:)
REAL_B,ALLOCATABLE:: SIB(:,:)
REAL_B,ALLOCATABLE:: SIMO(:,:)
REAL_B,ALLOCATABLE:: SIMI(:,:)
REAL_B,ALLOCATABLE:: SIVP(:)
REAL_B,ALLOCATABLE:: SIHEG(:,:,:)
REAL_B,ALLOCATABLE:: SIHEG2(:,:,:)
REAL_B,ALLOCATABLE:: SITRICA(:,:)
REAL_B,ALLOCATABLE:: SITRICB(:,:)
REAL_B,ALLOCATABLE:: SITRICC(:,:)
REAL_B,ALLOCATABLE:: SIRUB(:)
REAL_B,ALLOCATABLE:: S2ETA(:)
INTEGER_M :: NORMV
REAL_B :: VNORM

INTEGER_M :: NLOSP

INTEGER_M :: NVLAG
INTEGER_M :: NWLAG
INTEGER_M :: NTLAG
INTEGER_M :: NQLAG
INTEGER_M :: NSPDLAG
INTEGER_M :: NSVDLAG
INTEGER_M :: NITMP
INTEGER_M :: NSLTOR
REAL_B :: VETAON
REAL_B :: VETAOX
LOGICAL LSETTLS
LOGICAL LELTRA
LOGICAL LCUTRA
REAL_B :: RWTORO
REAL_B :: VESL
REAL_B :: XIDT
LOGICAL LVADRES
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

LOGICAL LHVO3
LOGICAL LHVSV

LOGICAL LADVF
LOGICAL LCORAN
LOGICAL LIMPF
LOGICAL L2TLFF

LOGICAL LEVGO
REAL_B :: RCMSLP0

LOGICAL LFREINF
LOGICAL LCHDIF
REAL_B,ALLOCATABLE:: VMAXTORO(:)
REAL_B :: VCFLTORO

LOGICAL LADVAMV

REAL_B,ALLOCATABLE:: RCUDWL(:)
REAL_B,ALLOCATABLE:: RCUDWM(:,:)


LOGICAL LVERFLT
REAL_B :: REPSVFVO
REAL_B :: REPSVFDI
INTEGER_M :: NLEVVF

REAL_B :: VCPR
REAL_B :: VCTR
REAL_B :: VCAK
LOGICAL :: LADVFW

INTEGER_M :: NPDVAR
INTEGER_M :: NVDVAR

!     ------------------------------------------------------------------
END MODULE YOMDYN
