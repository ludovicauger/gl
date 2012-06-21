      MODULE YOMCT1

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Control variables for the model - changed at level 1 during ex.

!     NTRAJE : 0 TRAJECTORY IN MEMORY
!              1    "       ON DISC
!              2    "       ON SSD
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
!     LRFILAF: .T. = CALL LFILAF : CATALOG FILE LFI
!     LTRAJGP: .T. = SAVE GRID-POINT TRAJECTORY

      INTEGER NTRAJE 
      INTEGER N1POS 
      INTEGER N1HIS 
      INTEGER N1GDI 
      INTEGER N1SDI 
      INTEGER N1DHP 
      INTEGER N1ISP 
      INTEGER N1RES 
      INTEGER N1XFU 
      INTEGER N1MASS 
      INTEGER N1DHFG 
      INTEGER N1DHFZ 
      INTEGER N1DHFD 
      INTEGER N1CFU 
      LOGICAL LRFILAF 
      LOGICAL LTRAJGP

!     ------------------------------------------------------------------
      END MODULE YOMCT1
