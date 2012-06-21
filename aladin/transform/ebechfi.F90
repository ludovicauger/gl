SUBROUTINE EBECHFI(PPEPHI,PEPHI) 
!****--------------------------------------------------------------------------
!****   EBECHFI : A BELL SHAPE FILTER (LISSAGE SUR L'HORIZONTALE)
!****   -------
!****  Auteurs :  S.ISSARA and R.AJJAJI  27/06/95
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM as global adresses
!****--------------------------------------------------------------------------
!  BUT : CETTE ROUTINE TRANSFORME LE CHAMP DES ECARTS-TYPES D'ERREUR DU GUESS
!  ---   DE L'ESPACE EN POINTS DE GRILLE VERS L'ESPACE SPECTRAL, MULTIPLIE LE
!        CHAMP PAR UNE FONCTION GAUSSIENNE POUR TRONQUER LE SPECTRE, PUIS REALISE
!        LA TRANSFORMATION INVERSE VERS L'ESPACE EN POINTS DE GRILLE.

!  ROUTINE APPELANTE :    *CAISSE*
!  -----------------
!  SOUS-PROGRAMME APPELE :  EREESPE
!  ---------------------
!  ARGUMENT D'ENTREE :
!  -----------------
!     Explicite : - PPEPHI : CHAMP D'ECART-TYPE D'ERREUR DU GUESS AVANT LISSAGE
!     Implicite : aucun

!  ARGUMENT DE SORTIE :
!  ------------------
!     Explicite : - PEPHI : CHAMP D'ECART-TYPE D'ERREUR DU GUESS APRES LISSAGE
!                           SUR L'HORIZONTALE
!     Implicite : QASSET : ESIG : CHAMP D'ECART-TYPE D'ERREUR DU GUESS APRES
!                                 LISSAGE SUR L'HORIZONTALE

!     Modifications.
!     --------------
!     98-12-04: phasing calls esperee/ereespe - L. Gerard
!    R. El Khatib : 01-12-06 Cleaning sm variables
!****--------------------------------------------------------------------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NMSMAX   ,NSMAX    ,NSEFRE   ,NUMP
USE YOMGEM   , ONLY : NGPTOT
USE YEMLAP   , ONLY : NCPLM    ,NESM0
USE QASSET   , ONLY : ESIG
USE YOMLAP   , ONLY : MYMS

IMPLICIT NONE

REAL(KIND=JPRB)                  :: PPEPHI(NGPTOT,NFLEVG) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEPHI(NGPTOT,NFLEVG) 
REAL(KIND=JPRB) :: ZZSPEC (NFLSUR,NSEFRE)
INTEGER(KIND=JPIM) :: IEND, IM, INDEX, ISTART, JLEV, JMLOC, JN, JPG

REAL(KIND=JPRB) :: ZARG, ZRBELL, ZTLUM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ereespe.intfb.h"
#include "esperee.intfb.h"

!**----------------------------------------------------------------------------
!**   1.    Quelques petits lissages sur SIGMA P.
!**         ------------------------------------

!**** LISSAGE SUR L'HORIZONTALE

!******  passing from grid point space to spectral space

IF (LHOOK) CALL DR_HOOK('EBECHFI',0,ZHOOK_HANDLE)
CALL EREESPE(NFLSUR,NFLEVG,ZZSPEC,PPEPHI)

!******  Multiply by gaussian fonction to tronc the spectre

ZRBELL = -2*LOG(0.1_JPRB)

DO JMLOC = 1 , NUMP
  IM = MYMS(JMLOC)
  DO JN = 0 , NCPLM(IM)-1
    ZARG = (REAL(JN,JPRB)/REAL(NSMAX,JPRB))**2 +&
     & (REAL(IM,JPRB)/REAL(NMSMAX,JPRB))**2  
    ZTLUM = EXP(-ZRBELL*ZARG)
    ISTART = NESM0(IM)+4*JN
    IEND   = ISTART + 3
    DO INDEX = ISTART, IEND
      DO JLEV = 1 , NFLEVG
        ZZSPEC(JLEV,INDEX) = ZZSPEC(JLEV,INDEX)*ZTLUM
      ENDDO
    ENDDO
  ENDDO
ENDDO

!******  return to grid point space

CALL ESPEREE(NFLSUR,NFLEVG,ZZSPEC,PPEPHI)

DO JN = 1 , NFLEVG
  DO JPG = 1 , NGPTOT
    ESIG(JN,JPG)  = PPEPHI(JPG,JN)
    PEPHI(JPG,JN) = PPEPHI(JPG,JN)
  ENDDO
ENDDO

!-------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EBECHFI',1,ZHOOK_HANDLE)
END SUBROUTINE EBECHFI
