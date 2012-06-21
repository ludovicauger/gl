MODULE QAPCAD

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!**** CD QAPCAD : Nombre de QUADRANT autour d'une obs.
!****    ------ 
!****  Auteur :       V. CASSE
!****-------------------------------------------------------------------
!     ATTENTION : si modification, voir la FONCTION KAQUAD 
!                 dans le common QADITS.

INTEGER(KIND=JPIM), PARAMETER :: JPQUAD=4
!****-------------------------------------------------------------------
END MODULE QAPCAD
