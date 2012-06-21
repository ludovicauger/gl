      MODULE YOMSTA

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*    Description of standard atmosphere (prefix R)
!*    and of reference atm. used in post-processing (prefix V)

!    Suffixe    for RZ, RT and RP (VZ, VT AND VP)            |      RDTDZ
!                                                            |
!  1:(SUR)   Soil Surface                                    | 1: Troposphere
!  2:(TROP)  Bottom of tropopause                            | 2: Tropopause
!  3:(STRA)  Top of tropopause - Bottom of stratosphere      | 3: Stratosphere
!  4:(STR2)  Modification of temperature gradient            | 4:      "
!  5:(STPO)  Top of stratosphere - Bottom of stratopause     | 5: Stratopause
!  6:(MESO)  Top of stratopause - Bottom of mesosphere       | 6: Mesosphere
!  7:(MES2)  Modification of temperature gradient            | 7:      "
!  8:(MEPO)  Top of mesosphere - Bottom of mesopause         | 8: Mesopause
!  9:(ABOV)  Top of mesopause                                | 9: Above

!  and we have for exemple :
!     RDTDZ1: DT/DZ below tropopause (-6.5 K/KM)
!     RZTROP: Top of troposphere (Height of tropopause : 11000 M)
!     RTSUR : Surface temperature (288.15)

!     STPRE(NFLEV) : PRESSURE OF THE LEVELS
!     STPHI(NFLEV) : GEOPOTENTIAL
!     STTEM(NFLEV) : TEMPERATURE
!     STDEN(NFLEV) : DENSITY
!     STZ  (NFLEV) : GEOPOTENTIAL

! === OTHER QUANTITIES ===

! NLEXTRAP: LEVEL (CLOSE TO THE SURFACE) 
!          FROM WHERE THE TEMPERATURE IS EXTRAPOLATED 
! HEXTRAP : height from where the temperature is extrapolated.

      REAL,ALLOCATABLE:: STPRE(:) 
      REAL,ALLOCATABLE:: STPHI(:) 
      REAL,ALLOCATABLE:: STTEM(:) 
      REAL,ALLOCATABLE:: STDEN(:) 
      REAL,ALLOCATABLE:: STZ(:) 
      REAL RZTROP 
      REAL RZSTRA 
      REAL RZSTR2 
      REAL RZSTPO 
      REAL RZMESO 
      REAL RZMES2 
      REAL RZMEPO 
      REAL RZABOV 
      REAL RTSUR 
      REAL RTTROP 
      REAL RTSTRA 
      REAL RTSTR2 
      REAL RTSTPO 
      REAL RTMESO 
      REAL RTMES2 
      REAL RTMEPO 
      REAL RTABOV 
      REAL RPTROP 
      REAL RPSTRA 
      REAL RPSTR2 
      REAL RPSTPO 
      REAL RPMESO 
      REAL RPMES2 
      REAL RPMEPO 
      REAL RPABOV 
      REAL RDTDZ1 
      REAL RDTDZ2 
      REAL RDTDZ3 
      REAL RDTDZ4 
      REAL RDTDZ5 
      REAL RDTDZ6 
      REAL RDTDZ7 
      REAL RDTDZ8 
      REAL RDTDZ9 
      REAL VZTROP 
      REAL VZSTRA 
      REAL VZSTR2 
      REAL VZSTPO 
      REAL VZMESO 
      REAL VZMES2 
      REAL VZMEPO 
      REAL VZABOV 
      REAL VTSUR 
      REAL VTTROP 
      REAL VTSTRA 
      REAL VTSTR2 
      REAL VTSTPO 
      REAL VTMESO 
      REAL VTMES2 
      REAL VTMEPO 
      REAL VTABOV 
      REAL VPTROP 
      REAL VPSTRA 
      REAL VPSTR2 
      REAL VPSTPO 
      REAL VPMESO 
      REAL VPMES2 
      REAL VPMEPO 
      REAL VPABOV 
      REAL VDTDZ1 
      REAL VDTDZ2 
      REAL VDTDZ3 
      REAL VDTDZ4 
      REAL VDTDZ5 
      REAL VDTDZ6 
      REAL VDTDZ7 
      REAL VDTDZ8 
      REAL VDTDZ9 
      REAL HEXTRAP 
      INTEGER NLEXTRAP

!     ------------------------------------------------------------------
      END MODULE YOMSTA
