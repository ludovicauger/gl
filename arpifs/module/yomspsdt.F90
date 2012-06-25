MODULE YOMSPSDT

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE SPECTRAL_ARP_MOD, ONLY : SPECTRAL_ARP
USE GRIDPOINT_FIELDS_MIX, ONLY : GRIDPOINT_FIELD

IMPLICIT NONE

SAVE

!     ------------------------------------------------------

!*    control parameters for spectral stochastic diabatic 
!*    tendency scheme (a.k.a. stochastic physics)

!     LSPSDT              .T. when spectral SDT scheme is used
!     LCLIP_SPEC_SDT      .T. when spherical harmonics  coefficients are clipped
!     LCLIP_GRID_SDT      .T. when the grid point field is clipped
!     LEXTRAFIELDS_SDT    .T. when extra fields are written
!     LWRITE_ARP          .T. to write ARP to GRIB file
!     
!     LUSESETRAN_SDT      .T. implies that setran is used to modify the seed value
!     NSEED_SDT           integer seed for random number generator
!     SDEV_SDT            Standard deviation of multiplicative noise in grid point space
!     TAU_SDT             Correlation time scale of Markov chain

!     CSPEC_SHAPE_SDT     Shape of variance spectrum
!     XWC_KAPPA_T         Coefficient controlling the Weaver&Courtier (2001) spectrum
!     XCLIP_RATIO_SDT     Relative amplitude at which the clipping takes place

!     LQPERTLIMIT         .T. quasi-symmetric limiting of humidity perturbations 
!                             between 0 and saturation
!     LTAPER_BL0          .T. to taper perturbations to 0 in the boundary layer
!     XSIGMATOP           normalized pressure of top of tapering layer
!     XSIGMABOT           normalized pressure of bottom of tapering layer
!     LTAPER_ST0          .T. to taper perturbations to 0 above tropopause
!     XPRESSTOP_ST0       pressure at top of tapering layer
!     XPRESSBOT_ST0       pressure at bottom of tapering layer

INTEGER(KIND=JPIM) :: NSEED_SDT

REAL(KIND=JPRB)    :: SDEV_SDT 
REAL(KIND=JPRB)    :: TAU_SDT
REAL(KIND=JPRB)    :: XWC_KAPPA_T
REAL(KIND=JPRB)    :: XCLIP_RATIO_SDT

LOGICAL            :: LSPSDT 
LOGICAL            :: LCLIP_SPEC_SDT
LOGICAL            :: LCLIP_GRID_SDT
LOGICAL            :: LEXTRAFIELDS_SDT
LOGICAL            :: LWRITE_ARP
LOGICAL            :: LQPERTLIMIT2
LOGICAL            :: LUSESETRAN_SDT 

CHARACTER(LEN=128) :: CSPEC_SHAPE_SDT

LOGICAL            :: LTAPER_BL0
REAL(KIND=JPRB)    :: XSIGMATOP
REAL(KIND=JPRB)    :: XSIGMABOT

LOGICAL            :: LTAPER_ST0
REAL(KIND=JPRB)    :: XPRESSTOP_ST0
REAL(KIND=JPRB)    :: XPRESSBOT_ST0

!     ------------------------------------------------------

TYPE (SPECTRAL_ARP)    :: YSPSDT_AR1
TYPE (GRIDPOINT_FIELD) :: YGPSDT

REAL(KIND=JPRB)        :: XTAPER3, XTAPER2, XTAPER1, XTAPER0
REAL(KIND=JPRB)        :: XTAPER3_ST0, XTAPER2_ST0, XTAPER1_ST0, XTAPER0_ST0
END MODULE YOMSPSDT
