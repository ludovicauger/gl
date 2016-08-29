!=======================================================================

!  Auteur        : D. Puech  CNRM/GMAP/AAD

!=======================================================================
! 22/05/2001 : V1 : calcul des fcq avec odb
! 23/01/2015 : F. Guillaume - rajout de variables en namelist
!=======================================================================

MODULE FCQODB_MODULE

USE PARDIMO, ONLY   : JPNOTP
USE PARKIND1  ,ONLY : JPIM, JPRB
implicit none

INTEGER(KIND=JPIM) :: NCUT2M, NCUH2M, NCUSST             ! qakeki   init locale
INTEGER(KIND=JPIM) :: NULOUT, NULCQ, NULNAM
INTEGER(KIND=JPIM) :: IPOS(JPNOTP,200), IDEM(0:2,0:2)
REAL(KIND=JPRB)    :: RMDI, RADDEG
CHARACTER          :: CFCQBDM*7, CLDATE*8, CLHEUR*10
! - namelist NADIRS
CHARACTER(LEN=9)  :: Modele
LOGICAL            :: LSolVerif, LTempVerif, LPilotVerif, LBiasCorr

END MODULE FCQODB_MODULE

