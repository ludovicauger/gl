MODULE YOMSPSDT

! Purpose :
! -------
!    Define types for the SPPT scheme, which represents model uncertainties
!    with Stochastically Perturbed Parameterisation Tendencies.

! Interface :
! ---------
!    Empty.

! External :
! --------
!    None.

! Method :
! ------
!    See Documentation.

! Reference :
! ---------
!    Tech Memo 598: Stochastic parameterisations, Palmer et al. (2009)

! Author :
! ------
!    
!    Original : 

! Modifications :
! -------------
!    SJ. Lock : Jan-2016 : General tidying & enabling multiple patterns ("iSPPT")
!    SJ. Lock : Oct-2016 : Option to exclude clear-skies radiation from SPPT
!     L. Lang : Feb-2017 : Modifications to cycle pattern in data assimilation
!  
!-----------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE SPECTRAL_ARP_MOD, ONLY : SPECTRAL_ARP
USE GRIDPOINT_FIELDS_MIX, ONLY : GRIDPOINT_FIELD

IMPLICIT NONE
SAVE

!     ------------------------------------------------------

!*    control parameters for Stochastically Perturbed Parametrization Tendency 
<<<<<<< HEAD
!*    scheme (SPPT; a.k.a. stochastic physics)

!     LSPSDT              .T. when spectral SDT scheme is used
!     LSPG_SDT            .T. when SPG is used for pattern generation
!     LCLIP_SPEC_SDT      .T. when spherical harmonics  coefficients are clipped
!     LCLIP_GRID_SDT      .T. when the grid point field is clipped
!     LWRITE_ARP          .T. to write ARP to GRIB file
!     COPATSP_SDT         File name for spectral representation of AR(1)
!     COPATGP_SDT         File name for gridpoint representation of AR(1), i.e. sum of
!                         all scales and possibly clipped.

!     LUSESETRAN_SDT      .T. implies that setran is used to modify the seed value
!     NSEED_SDT           integer seed for random number generator
!     LRESETSEED_SDT      reset the random number seed at each timestep to get reproducible results when restart is performed
!     SDEV_SDT            Standard deviation of multiplicative noise in grid point space
!     TAU_SDT             Correlation time scale of Markov chain

!     CSPEC_SHAPE_SDT     Shape of variance spectrum
!     XLCOR_SDT           horizontal correlation length scale (m)
!     XWC_KAPPA_T         Coefficient controlling the Weaver&Courtier (2001) spectrum
!     NWAVES_TESTSPEC_SDT number of wave numbers with nonzero power in test spectrum
!     NWN_TESTSPEC_SDT    wavenumbers with nonzero power in test spectrum
!     NCLIP_KIND_SDT      Kind of threshold used to define clipping:
!                           0: use XCLIP_RATIO_SDT
!                           1: compute XCLIP_RATIO_SDT from XCLIPM_SDT
!     XCLIP_RATIO_SDT     Relative amplitude at which the clipping takes place (if NCLIP_KIND=0)
!     XCLIPM_SDT          Maximum modulus of perturbation in gridpoint space (if NCLIP_KIND=1)
!
!     SPGMU_SDT           Temporal correlation parameter of SPG
!     SPGLAMBDA_SDT       Spatial correaltion parameter of SPG
!     SPGSIGMA_SDT        Standard deviation parameter of SPG
!     SPADTMIN_SDT        Variable to reduce the number of nsubsteps (it should be btw 0.01 and 0.25)
!                         The bigger the faster, the smaller the more accurate is
!     SPADTMAX_SDT        Variable to reduce the number of nsubsteps (it should be btw 1 and 3)
!                         The bigger the faster, the smaller the more accurate is
!
!     LRDPATINIT_SDT       .T. read initial state of pattern from a grib file
!     LWRPATTRUN_SDT       .T. write state of pattern at truncation time to grib file
!     NHOUR_PATTRUN       Hour at which state of pattern is written to grib file
!     NSTEP_PATTRUN       Step at which state of pattern is written to grib file
!     CIPATINIT_SDT       File name for initial state of pattern
!     COPATTRUN_SDT       File name for pattern at VAREPS truncation timestep
!
!     LQPERTLIMIT         .T. quasi-symmetric limiting of humidity perturbations 
!                             between 0 and saturation
!     NQSAT_SDT           0, original treatment of supersaturation
!                         3 moderated amplitude applied vertically consistent
!     XMEANRED_THICKNESS_SDT layer thickness (Pa) over which reduction factor is computed
!     LTAPER_BL0          .T. to taper perturbations to 0 in the boundary layer
!     XSIGMATOP           normalized pressure of top of tapering layer
!     XSIGMABOT           normalized pressure of bottom of tapering layer
!     LTAPER_ST0          .T. to taper perturbations to 0 above tropopause
!     XPRESSTOP_ST0       pressure at top of tapering layer
!     XPRESSBOT_ST0       pressure at bottom of tapering layer

INTEGER(KIND=JPIM)            :: NSCALES_SDT
INTEGER(KIND=JPIM), PARAMETER :: NMAXSCALES_SDT=5
INTEGER(KIND=JPIM)            :: NWAV_TESTSPEC_SDT
INTEGER(KIND=JPIM), DIMENSION(4000) :: NWN_TESTSPEC_SDT
INTEGER(KIND=JPIM) :: NSEED_SDT
INTEGER(KIND=JPIM) :: NHOUR_PATTRUN 
INTEGER(KIND=JPIM) :: NSTEP_PATTRUN 
INTEGER(KIND=JPIM) :: NCLIP_KIND_SDT

REAL(KIND=JPRB), DIMENSION(NMAXSCALES_SDT)    :: SDEV_SDT 
REAL(KIND=JPRB), DIMENSION(NMAXSCALES_SDT)    :: TAU_SDT
REAL(KIND=JPRB), DIMENSION(NMAXSCALES_SDT)    :: XWC_KAPPA_T
REAL(KIND=JPRB), DIMENSION(NMAXSCALES_SDT)    :: XLCOR_SDT 
REAL(KIND=JPRB)    :: XCLIPM_SDT
REAL(KIND=JPRB)    :: XCLIP_RATIO_SDT
REAL(KIND=JPRB)    :: XMEANRED_THICKNESS_SDT
REAL(KIND=JPRB)    :: SDEVTOT_SDT

REAL(KIND=JPRB)    :: SPGMU_SDT
REAL(KIND=JPRB)    :: SPGLAMBDA_SDT
REAL(KIND=JPRB)    :: SPGSIGMA_SDT
REAL(KIND=JPRB)    :: SPGQ_SDT
REAL(KIND=JPRB)    :: SPGADTMAX_SDT
REAL(KIND=JPRB)    :: SPGADTMIN_SDT

LOGICAL            :: LSPSDT
LOGICAL            :: LSPG_SDT
LOGICAL            :: LCLIP_SPEC_SDT
LOGICAL            :: LCLIP_GRID_SDT
LOGICAL            :: LWRITE_ARP
LOGICAL            :: LQPERTLIMIT2
LOGICAL            :: LRDPATINIT_SDT 
LOGICAL            :: LWRPATTRUN_SDT

INTEGER(KIND=JPIM) :: NQSAT_SDT
LOGICAL            :: LUSESETRAN_SDT 
LOGICAL            :: LRESETSEED_SDT 

CHARACTER(LEN=128) :: CSPEC_SHAPE_SDT
CHARACTER(LEN=256) :: CIPATINIT_SDT
CHARACTER(LEN=256) :: COPATTRUN_SDT
CHARACTER(LEN=256) :: COPATSP_SDT
CHARACTER(LEN=256) :: COPATGP_SDT

LOGICAL            :: LTAPER_BL0
REAL(KIND=JPRB)    :: XSIGMATOP
REAL(KIND=JPRB)    :: XSIGMABOT

LOGICAL            :: LTAPER_ST0
REAL(KIND=JPRB)    :: XPRESSTOP_ST0
REAL(KIND=JPRB)    :: XPRESSBOT_ST0

!     ------------------------------------------------------

TYPE (SPECTRAL_ARP)    :: YSPSDT_AR1
TYPE (SPECTRAL_ARP)    :: YSPSDT_AR1P1
TYPE (SPECTRAL_ARP)    :: YSPSDT_AR1P2
TYPE (SPECTRAL_ARP)    :: YSPSDT_AR1P3
TYPE (GRIDPOINT_FIELD) :: YGPSDT
=======
!*    with independent patterns option: "iSPPT"

INTEGER(KIND=JPIM), PARAMETER :: NMAXSCALES_SDT=5  !> max number of pattern-scales
INTEGER(KIND=JPIM), PARAMETER :: NMAXINDPAT_SDT=6  !> max number of independent patterns
INTEGER(KIND=JPIM), PARAMETER :: NWRMAX_SDT=20     !> max number of output times
!=============================================================================

!      1.    TYPE DEFINITIONS
!            ----------------

!      1.1   TYPE holding the configuration of the SPPT scheme  
TYPE TSPPT_CONFIG
  LOGICAL  :: LSPSDT=.FALSE.                         !> activates SPPT scheme
  LOGICAL  :: LRADCLR_SDT                            !> .F.: exclude clear-skies radiation tendencies from SPPT
  LOGICAL  :: LSPPT1                                 !> .T.: "Standard SPPT": MPSDT=(1,1,1,1,1,1)
  LOGICAL  :: LSPPTGFIX                              !> .T. constrain global integrals of perturbed tendencies
                                                     !     to those from the unperturbed tendencies
  LOGICAL  :: LCLIP_SPEC_SDT                         !> clip spherical harmonics coefficients
  LOGICAL  :: LCLIP_GRID_SDT                         !> clip grid-point pattern field
  LOGICAL  :: LQPERTLIMIT2                           !> quasi-symmetric limiting of humidity perturbations 
                                                     !>   between 0 and saturation
  LOGICAL  :: LTAPER_BL0                             !> compute taper functions for the boundary layer (BL)
  LOGICAL, DIMENSION(NMAXINDPAT_SDT)  :: LTAPER_BLI  !> apply BL tapering for each physics tendency
  LOGICAL  :: LTAPER_ST0                             !> compute taper functions for the stratosphere (ST)
  LOGICAL, DIMENSION(NMAXINDPAT_SDT)  :: LTAPER_STI  !> apply ST tapering for each physics tendency

  LOGICAL  :: LUSESETRAN_SDT=.TRUE.      !> use setran to modify the seed value
  LOGICAL  :: LRESETSEED_SDT=.FALSE.     !> reset the random number seed to get reproducible results
                                         !     when restart is performed
  LOGICAL  :: LABSTIMSEED_SDT            !> use absolute time for random number seed (initial time + step)

  !I/O:
  LOGICAL  :: LWRITE_ARP                 !> write ARP to GRIB file
  LOGICAL  :: LRDPATINIT_SDT=.FALSE.     !> read initial state of pattern from GRIB file
  LOGICAL  :: LWRPATTRUN_SDT=.FALSE.     !> write state of pattern at truncation time to GRIB file

  !KEYMASK switches for use in CALLPAR
  LOGICAL, POINTER  :: LACTIVEQ_SDT => NULL()   !> .T.: Q arrays are active
  LOGICAL, POINTER  :: LACTIVEO_SDT => NULL()   !> .F.: all others (O3, A, Qx) are inactive


  INTEGER(KIND=JPIM) :: NSCALES_SDT=1                      !> number of pattern scales

  INTEGER(KIND=JPIM) :: RESETSEEDFRQ_SDT                   !> LRESETSEED_SDT: frequency (timesteps) for 
                                                           !     resetting the random number seed

  INTEGER(KIND=JPIM) :: NWRPATTRUN_SDT                     !> number of output times
  INTEGER(KIND=JPIM), DIMENSION(NWRMAX_SDT) :: NHOUR_PATTRUN  !> hour that pattern is written to grib file
  INTEGER(KIND=JPIM), DIMENSION(NWRMAX_SDT) :: NSTEP_PATTRUN  !> step that pattern is written to grib file

  INTEGER(KIND=JPIM) :: NCLIP_KIND_SDT                     !> kind of threshold used to define clipping:
                                                           !>   0: use XCLIP_RATIO_SDT
                                                           !>   1: compute XCLIP_RATIO_SDT from XCLIPM_SDT

  INTEGER(KIND=JPIM) :: NQSAT_SDT=3                        !> treatment of supersaturation:
                                                           !>   0: original treatment
                                                           !>   3: modified for vertical consistency

  INTEGER(KIND=JPIM), DIMENSION(4000) :: NWN_TESTSPEC_SDT  !> wavenumbers with nonzero power in test spectrum
  INTEGER(KIND=JPIM) :: NWAV_TESTSPEC_SDT                  !> count of nonzero power wavenumbers


  REAL(KIND=JPRB) :: SDEV_SDT(NMAXSCALES_SDT,NMAXINDPAT_SDT)      !> standard deviation of patterns
  REAL(KIND=JPRB), DIMENSION(NMAXSCALES_SDT)    :: TAU_SDT        !> correlation time scale (s)
  REAL(KIND=JPRB), DIMENSION(NMAXSCALES_SDT)    :: XLCOR_SDT      !> correlation length scale (m)
  REAL(KIND=JPRB), DIMENSION(NMAXSCALES_SDT)    :: XWC_KAPPA_T    !> controls Weaver&Courtier (2001) spectrum

  REAL(KIND=JPRB) :: XCLIPM_SDT(NMAXINDPAT_SDT)                   !> max modulus of perturbation in gridpoint space
  REAL(KIND=JPRB) :: XCLIP_RATIO_SDT(NMAXINDPAT_SDT)              !> relative amplitude of clipping
  REAL(KIND=JPRB) :: XMEANRED_THICKNESS_SDT                       !> layer thickness (Pa) for reduction factor
  REAL(KIND=JPRB) :: SDEVTOT_SDT(NMAXINDPAT_SDT)                  !> net std dev of multiscale pattern

  REAL(KIND=JPRB) :: XSIGMATOP                   !> normalized pressure of top of BL tapering layer
  REAL(KIND=JPRB) :: XSIGMABOT                   !> normalized pressure of bottom of BL tapering layer
  REAL(KIND=JPRB) :: XPRESSTOP_ST0               !> pressure at top of STratosphere tapering layer
  REAL(KIND=JPRB) :: XPRESSBOT_ST0               !> pressure at bottom of ST tapering layer
  REAL(KIND=JPRB) :: XTAPER3, XTAPER2, XTAPER1, XTAPER0                   !> for the BL tapering function
  REAL(KIND=JPRB) :: XTAPER3_ST0, XTAPER2_ST0, XTAPER1_ST0, XTAPER0_ST0   !> for the ST tapering function

  CHARACTER(LEN=128) :: CSPEC_SHAPE_SDT='WeaverCourtier'     !> shape of variance spectrum
  CHARACTER(LEN=256), DIMENSION(:), POINTER :: CIPATINIT_SDT            !> filename for initial state of pattern
  CHARACTER(LEN=256), DIMENSION(:), POINTER :: COPATTRUN_SDT            !> filename for pattern at VAREPS truncation timestep
  CHARACTER(LEN=256), DIMENSION(:), POINTER :: COPATSP_SDT              !> filename for spectral representation of AR(1)
  CHARACTER(LEN=256), DIMENSION(:), POINTER :: COPATGP_SDT              !> filename for gridpoint representation of AR(1),
END TYPE TSPPT_CONFIG

TYPE TSPPT_DATA
  INTEGER(KIND=JPIM), DIMENSION(NMAXINDPAT_SDT)       :: MPSDT       !> indices referring to "SPPT" patterns

  INTEGER(KIND=JPIM) :: N2D                                          !> number of (independent) 2D patterns
  INTEGER(KIND=JPIM), DIMENSION(:), POINTER           :: NSEED_SDT   !> seeds for (independent) 2D patterns

  TYPE (SPECTRAL_ARP),     DIMENSION(:), POINTER :: YSPSDT_AR1       !> array with patterns
  TYPE (GRIDPOINT_FIELD),  DIMENSION(:), POINTER :: YGPSDT           !> array with grid-point fields
END TYPE TSPPT_DATA

!=============================================================================

!      2.    DECLARATIONS
!            ------------

TYPE(TSPPT_CONFIG) :: YSPPT_CONFIG
TYPE(TSPPT_DATA)   :: YSPPT
>>>>>>> mf-CY46T1_bf.02

END MODULE YOMSPSDT
