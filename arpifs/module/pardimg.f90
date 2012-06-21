      MODULE PARDIMG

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
      INTEGER, PARAMETER :: JPLAT=160 
      INTEGER, PARAMETER :: JPERVAR=5 
      INTEGER, PARAMETER :: JPFGSP=14 
      INTEGER, PARAMETER :: JPINDFE=JPERVAR*JPLAT-1/512+1*512 
      INTEGER, PARAMETER :: JPGE3D=2 
      INTEGER, PARAMETER :: JPGE2D=1 
      INTEGER, PARAMETER :: JPNEMO=2 
      INTEGER, PARAMETER :: JPNESO=1 
!****-------------------------------------------------------------------
      END MODULE PARDIMG
