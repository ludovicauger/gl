MODULE YOMSTA


#include "tsmbkind.h"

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

!     STPRE(NFLEVG) : PRESSURE OF THE LEVELS
!     STPHI(NFLEVG) : GEOPOTENTIAL
!     STTEM(NFLEVG) : TEMPERATURE
!     STDEN(NFLEVG) : DENSITY
!     STZ  (NFLEVG) : GEOPOTENTIAL

! === OTHER QUANTITIES ===

! NLEXTRAP: LEVEL (CLOSE TO THE SURFACE) 
!          FROM WHERE THE TEMPERATURE IS EXTRAPOLATED 
! HEXTRAP : height from where the temperature is extrapolated.

REAL_B,ALLOCATABLE:: STPRE(:)
REAL_B,ALLOCATABLE:: STPHI(:)
REAL_B,ALLOCATABLE:: STTEM(:)
REAL_B,ALLOCATABLE:: STDEN(:)
REAL_B,ALLOCATABLE:: STZ(:)
REAL_B :: RZTROP
REAL_B :: RZSTRA
REAL_B :: RZSTR2
REAL_B :: RZSTPO
REAL_B :: RZMESO
REAL_B :: RZMES2
REAL_B :: RZMEPO
REAL_B :: RZABOV
REAL_B :: RTSUR
REAL_B :: RTTROP
REAL_B :: RTSTRA
REAL_B :: RTSTR2
REAL_B :: RTSTPO
REAL_B :: RTMESO
REAL_B :: RTMES2
REAL_B :: RTMEPO
REAL_B :: RTABOV
REAL_B :: RPTROP
REAL_B :: RPSTRA
REAL_B :: RPSTR2
REAL_B :: RPSTPO
REAL_B :: RPMESO
REAL_B :: RPMES2
REAL_B :: RPMEPO
REAL_B :: RPABOV
REAL_B :: RDTDZ1
REAL_B :: RDTDZ2
REAL_B :: RDTDZ3
REAL_B :: RDTDZ4
REAL_B :: RDTDZ5
REAL_B :: RDTDZ6
REAL_B :: RDTDZ7
REAL_B :: RDTDZ8
REAL_B :: RDTDZ9
REAL_B :: VZTROP
REAL_B :: VZSTRA
REAL_B :: VZSTR2
REAL_B :: VZSTPO
REAL_B :: VZMESO
REAL_B :: VZMES2
REAL_B :: VZMEPO
REAL_B :: VZABOV
REAL_B :: VTSUR
REAL_B :: VTTROP
REAL_B :: VTSTRA
REAL_B :: VTSTR2
REAL_B :: VTSTPO
REAL_B :: VTMESO
REAL_B :: VTMES2
REAL_B :: VTMEPO
REAL_B :: VTABOV
REAL_B :: VPTROP
REAL_B :: VPSTRA
REAL_B :: VPSTR2
REAL_B :: VPSTPO
REAL_B :: VPMESO
REAL_B :: VPMES2
REAL_B :: VPMEPO
REAL_B :: VPABOV
REAL_B :: VDTDZ1
REAL_B :: VDTDZ2
REAL_B :: VDTDZ3
REAL_B :: VDTDZ4
REAL_B :: VDTDZ5
REAL_B :: VDTDZ6
REAL_B :: VDTDZ7
REAL_B :: VDTDZ8
REAL_B :: VDTDZ9
REAL_B :: HEXTRAP
INTEGER_M :: NLEXTRAP

!     ------------------------------------------------------------------
END MODULE YOMSTA
