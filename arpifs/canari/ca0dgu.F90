SUBROUTINE CA0DGU(YDDIMV)
!****------------------------------------------------------------------------
!****  DK CA0DGU : INITIALISATION DES PARAMETRES STATISTIQUES D'EDITION
!****     ------
!****   Auteur :     VC 04/94   FT 06/95
!****------------------------------------------------------------------------

!  BUT : INITIALISATION DES VALEURS MOYENNES, MINIMALES, MAXIMALES
!  ---   DU CHAMP DEMANDE.

! R. El Khatib 09-Aug-2011 Prevent from unitialized variables in RPLACE
! K. Yessad (July 2014): Rename some variables.
! O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!****------------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NTASKS_CANARI
USE QAPDGU   , ONLY : JPNUMAX  ,NBPOINT  ,RMOY1    ,RMOY2    ,&
 & RMIN     ,RMAX     ,RPLACE   ,NBNIV  

!----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM) :: JIP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CA0DGU',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
!----------------------------------------------------------------------------

!**--------------------------------------------------------------------------
!**  1.  Allocation et initialisations diverses.
!**      --------------------------------------

ALLOCATE(NBPOINT(JPNUMAX,NTASKS_CANARI))
ALLOCATE(RMOY1  (NFLEVG,JPNUMAX,NTASKS_CANARI))
ALLOCATE(RMOY2  (NFLEVG,JPNUMAX,NTASKS_CANARI))
ALLOCATE(RMIN   (NFLEVG,JPNUMAX,NTASKS_CANARI))
ALLOCATE(RMAX   (NFLEVG,JPNUMAX,NTASKS_CANARI))
ALLOCATE(RPLACE (NFLEVG,4,JPNUMAX,NTASKS_CANARI))

NBPOINT = 0
RMOY1   = 0.0_JPRB
RMOY2   = 0.0_JPRB
RMIN    = +1.E+12_JPRB
RMAX    = -1.E+12_JPRB
RPLACE(:,:,:,:)= 0._JPRB

!**--------------------------------------------------------------------------
!**  2.  Mise a jour des parametres statistiques.
!**      ---------------------------------------

DO JIP = 6 , 19
  NBNIV(JIP)=NFLEVG
ENDDO

!**---------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CA0DGU',1,ZHOOK_HANDLE)
END SUBROUTINE CA0DGU
