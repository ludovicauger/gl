MODULE PARDIMG


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!****  / PARDIMG /  W.HECKLEY 90/07; P.MOLL 90/07, 91/01
!****                     W.HECKLEY 92/02; F.TAILLEFER 94/06
!****-------------------------------------------------------------------
!**  PARAMETERS RELATED TO FIRST GUESS CONSTRAINT AND TO CANARI OI.
!**  JPFGSP  - USED TO DIMENSION THE ARRAYS CONTAINING
!**  JPLAT   :
!**  JPERVAR :
!**  JPFGSP  : USED TO DIMENSION THE ARRAYS CONTAINING
!**            EIGENVECTORS OF THE VERTICAL PREDICTION ERROR
!**            CORRELATIONS. SPECIFIES THE MAXIMUM NUMBER OF
!**            DISCRETE SURFACE PRESSURE VALUES THAT MAY BE
!**            USED TO DEFINE THE CORRELATIONS.
!**  JPINDFE :
!**  JPGE3D  :
!**  JPGE2D  :
!**  JPNEMO  :
!**  JPNESO  :
!****--------------------------------------------------------------
INTEGER_M, PARAMETER :: JPLAT=160
INTEGER_M, PARAMETER :: JPERVAR=5
INTEGER_M, PARAMETER :: JPFGSP=14
INTEGER_M, PARAMETER :: JPINDFE=JPERVAR*JPLAT-1/512+1*512
INTEGER_M, PARAMETER :: JPGE3D=2
INTEGER_M, PARAMETER :: JPGE2D=1
INTEGER_M, PARAMETER :: JPNEMO=2
INTEGER_M, PARAMETER :: JPNESO=1
!****-------------------------------------------------------------------
END MODULE PARDIMG
