SUBROUTINE CARCLI
!****-------------------------------------------------------------------
!****  CARCLI : Reactualisation des champs de constantes de surface 
!****  ------    pour ISBA (cycle annuel)
!****
!****  Auteur :     DG 08/95
!***--------------------------------------------------------------------
!**  CONDITIONS : - le premier jour du mois; pas de variation continue
!**  ----------      (introduction ulterieure si utile)
!**               - disponiblite du fichier clim du mois courant
!**               - sous clef LSOLV
!****-------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : CNMEXP
USE YOMCST   , ONLY : RDAY
USE YOMPHY   , ONLY : LSOLV
USE YOMRIP   , ONLY : NINDAT
USE YOMSP    , ONLY : SPOR

IMPLICIT NONE

CHARACTER (LEN = 13) ::  CLCLIM

INTEGER(KIND=JPIM) :: IJOUR

LOGICAL :: LLEX, LLFIRST, LLINOR, LLSPOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttim.h"
INTERFACE
#include "sugridf.h"
END INTERFACE

!****-------------------------------------------------------------------

! condition 1 : utilisation du schema ISBA
IF (LHOOK) CALL DR_HOOK('CARCLI',0,ZHOOK_HANDLE)
IF (.NOT.LSOLV .AND. LHOOK) CALL DR_HOOK('CARCLI',1,ZHOOK_HANDLE)
IF (.NOT.LSOLV) RETURN

! condition 2 : premier jour et premier reseau du mois courant
IJOUR= NDD(NINDAT)
IF (IJOUR > 1 .AND. LHOOK) CALL DR_HOOK('CARCLI',1,ZHOOK_HANDLE)
IF (IJOUR > 1) RETURN

! condition 3 : disponibilite du fichier clim du mois courant
CLCLIM= 'ICMSH'//CNMEXP(1:4)//'CLIM'
LLEX= .FALSE.
INQUIRE(FILE=CLCLIM,EXIST=LLEX)
IF (.NOT.LLEX) THEN
  WRITE(UNIT=NULOUT,FMT='(/,&
   & '' PAS DE MISE A JOUR DES CHAMPS DESCRIPTIFS'',&
   & '' DE LA VEGETATION'',/,&
   & '' -----------------------------------------'',&
   & ''-----------------'',/,&
   & ''              ( FICHIER CLIM. ABSENT )'',//)')  
  WRITE(UNIT=NULERR,FMT='(/,&
   & '' Pas de mise a jour des champs descriptifs'',&
   & '' de la vegetation !'',/)')  
  IF (LHOOK) CALL DR_HOOK('CARCLI',1,ZHOOK_HANDLE)
  RETURN
ENDIF

! lecture des champs
WRITE(UNIT=NULOUT,FMT='(&
 & '' MISE A JOUR DES CHAMPS DESCRIPTIFS DE LA VEGETATION'',/,&
 & '' ---------------------------------------------------'')')  
LLFIRST=.FALSE.
LLINOR=.FALSE.
LLSPOR=.FALSE.
CALL SUGRIDF(LLFIRST,6,SPOR,LLINOR,LLSPOR)
WRITE(UNIT=NULOUT,FMT='('' Mise a jour terminee '',/)')

!****-------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CARCLI',1,ZHOOK_HANDLE)
END SUBROUTINE CARCLI
