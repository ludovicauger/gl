MODULE YOMIOS

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

! -------- RESTART FILES -------------------
! CFRCF    : pathname for restart control file
! CIOSPRF  : PATHNAME FOR SPECTRAL RESTART FILE
! CIOISPRF : PATHNAME FOR ISP RESTART FILE

CHARACTER (LEN = 120) ::  CIOSPRF
CHARACTER (LEN = 120) ::  CFRCF
CHARACTER (LEN = 120) ::  CIOISPRF

!     ------------------------------------------------------------------
END MODULE YOMIOS
