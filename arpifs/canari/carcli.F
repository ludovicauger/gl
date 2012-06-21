      SUBROUTINE CARCLI
!****-------------------------------------------------------------------
!**** DK CARCLI: Reactualisation des champs de constantes de surface 
!****            pour ISBA (cycle annuel)
!**** ---------
!**** Auteurs  : DG 08/95
!***--------------------------------------------------------------------
!**  CONDITIONS : - premier jour du mois, premier reseau (OOh) ; pas de 
!**  ----------    variation continue (introduction ulterieure si utile)
!**               - disponiblite du fichier clim du mois courant
!**               - sous clef LSOLV
!**
!**  CHAMPS CONCERNES :
!**
!****-------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CNMEXP
      USE YOMCST   , ONLY : RDAY
      USE YOMPHY   , ONLY : LSOLV
      USE YOMRIP   , ONLY : NINDAT
      USE YOMSP    , ONLY : SPOR

      IMPLICIT LOGICAL (L)

      CHARACTER*13 CLCLIM

#include "fcttim.h"
      INTERFACE
#include "sugridf.h"
      END INTERFACE

! condition 1 : utilisation du schema ISBA
      IF (.NOT.LSOLV) RETURN
! condition 2 : premier jour et premier reseau du mois courant
      IJOUR= NDD(NINDAT)
      IF (IJOUR.GT.1) RETURN
! condition 3 : disponibilite du fichier clim du mois courant
      CLCLIM= 'ICMSH'//CNMEXP(1:4)//'CLIM'
      LLEX= .FALSE.
      INQUIRE(FILE=CLCLIM,EXIST=LLEX)
      IF (.NOT.LLEX) THEN
        WRITE(UNIT=NULOUT,FMT='(
     &'' PAS DE MISE A JOUR DES CHAMPS DESCRIPTIFS DE LA VEGETATION'',/,
     &'' ----------------------------------------------------------'',/,
     &''              ( FICHIER CLIM. ABSENT )'',/)')
        WRITE(0,*)
     & ' Pas de mise a jour des champs descriptifs de la vegetation !'
        RETURN
      ENDIF
! lecture des champs
      WRITE(UNIT=NULOUT,FMT='(
     &     '' MISE A JOUR DES CHAMPS DESCRIPTIFS DE LA VEGETATION'',/,
     &     '' ---------------------------------------------------'')')
      LLFIRST=.FALSE.
      LLINOR=.FALSE.
      LLSPOR=.FALSE.
      CALL SUGRIDF(LLFIRST,6,SPOR,LLINOR,LLSPOR)

      RETURN
      END SUBROUTINE CARCLI
