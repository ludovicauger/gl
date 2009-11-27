MODULE YOMCT1

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for the model - changed at level 1 during ex.

!     N1POS  : OVER-RIDING SWITCH FOR POST-PROCESSING (0=FALSE)
!     N1HIS  : OVER-RIDING SWITCH FOR HISTORY WRITE-UP (0=FALSE)
!     N1GDI  : OVER-RIDING SWITCH FOR GRID-POINT DIAGNOSTICS (0=FALSE)
!     N1SDI  : OVER-RIDING SWITCH FOR SPECTRAL DIAGNOSTICS (0=FALSE)
!     N1DHP  :     "         "     "  DIAGNOSTIC PRINTS DDH (0=F)
!     N1DHFG :     "         "     "  DIAGNOSTIC FILE OUTPUTS
!                                                GLOBAL DDH (0=F)
!     N1DHFZ :     "         "     "  DIAGNOSTIC FILE OUTPUTS
!                                                ZONAL MEANS DDH (0=F)
!     N1DHFD :     "         "     "  DIAGNOSTIC FILE OUTPUTS
!                                                LIMITED AREAS DDH (0=F)
!     N1CFU  :     "         "     "  ACCUMULATED FLUX WRITE-UPS
!     N1XFU  :     "         "     "  INSTANTANEOUS FLUX WRITE-UPS
!     N1ISP  :     "         "     "  SATELLITE PICTURES MOVIE
!     N1MASS :     "         "     "  MASS CONSERVATION
!     N1RES  :     "         "     "  RESTART WRITE-UP
!     N1SFXHIS :   "         "     " SURFEX HISTORY WRITE-UP (0=FALSE)
!     LRFILAF: .T. = CALL LFILAF : CATALOG FILE LFI

INTEGER(KIND=JPIM) :: N1POS
INTEGER(KIND=JPIM) :: N1HIS
INTEGER(KIND=JPIM) :: N1GDI
INTEGER(KIND=JPIM) :: N1SDI
INTEGER(KIND=JPIM) :: N1DHP
INTEGER(KIND=JPIM) :: N1ISP
INTEGER(KIND=JPIM) :: N1RES
INTEGER(KIND=JPIM) :: N1XFU
INTEGER(KIND=JPIM) :: N1MASS
INTEGER(KIND=JPIM) :: N1DHFG
INTEGER(KIND=JPIM) :: N1DHFZ
INTEGER(KIND=JPIM) :: N1DHFD
INTEGER(KIND=JPIM) :: N1CFU
INTEGER(KIND=JPIM) :: N1SFXHIS
LOGICAL :: LRFILAF

!     ------------------------------------------------------------------
END MODULE YOMCT1
