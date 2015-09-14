SUBROUTINE CALICE(YDGEOMETRY)
!****--------------------------------------------------------------------------
!****   CALICE : CALCUL DES ECART-TYPES D'ERREUR D'ANALYSE ET ALIMENTATION
!****   --------   DU FICHIER POUR L'ASSIMILATION DES STATISTIQUES.
!****
!****    Auteurs :      P. MOLL et F. TAILLEFER    16/11/92
!****--------------------------------------------------------------------------

!* BUT : CALCUL DES ECART-TYPES D'ERREUR D'ANALYSE POUR PHI ET HU (SI ELLES
!* ---   ONT ETE ANALYSEES BIEN SUR !!!) SUR LES NFLEVG NIVEAUX DU MODELE.
!*       OUVERTURE ET ALIMENTATION DU FICHIER STATISTIQUE PAR CES DEUX CHAMPS
!*       (POUR INTEGRATION DANS LE CALCUL DES ECART-TYPES D'ERREUR DE
!*       PREVISION DANS LA FUTURE ANALYSE QUI UTILISERA UN GUESS FABRIQUE A
!*       PARTIR DE L'ANALYSE ACTUELLE).

!* ROUTINE APPELANTE :    *CANARI*
!* -----------------

!* SOUS-PROGRAMME APPELE :  REESPE - EREESPE - DIWRGRID
!* ---------------------

!* ARGUMENT D'ENTREE :
!* -----------------
!*    Explicite : aucun
!*    Implicite : QASSET, QAGPSF

!* ARGUMENT DE SORTIE :
!* ------------------
!*    Explicite : aucun
!*    Implicite : aucun

!* MODIFICATIONS :
!* -------------
!*     01-03-20 S. Ivatek-Sahdan : call DIWRSPE -> call DIWRSPE0
!*     01-08-07 R. El Khatib : Pruning options
!*     04-08-04 F. Taillefer : on repasse en fichier points de grille
!      R. El Khatib : 23-Apr-2010 use diwgrid_mod instead of diwgrid
!      P.Marguinaud : 18-Jun-2011 fix array bounds
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!****--------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULASS
USE YOMMP0   , ONLY : MYPROC
USE YOMOPH   , ONLY : NAGDIO
USE QACTEX   , ONLY : LAEUVT  
USE QASSET   , ONLY : ESIG 
USE QAGPSF   , ONLY : RSGHUM, RSGPHI
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
CHARACTER (LEN = 8) :: CLTYP(2*YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: ILEV(2*YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZCH1(YDGEOMETRY%YRGEM%NGPTOT,2*YDGEOMETRY%YRDIMV%NFLEVG),&
 &  ZCH2(YDGEOMETRY%YRGEM%NGPTOTG,2*YDGEOMETRY%YRDIMV%NFLEVG)

INTEGER(KIND=JPIM) :: IND, IOPROC, IREP, JN, JPG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suarpio.intfb.h"

!**----------------------------------------------------------------------------
!**   1.    Calcul de sigma PHI.
!**         -------------------

IF (LHOOK) CALL DR_HOOK('CALICE',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG)

IF ( .NOT. LAEUVT ) THEN
  RSGPHI(:,:)=ESIG(1:NFLEVG,:)
ENDIF

!**----------------------------------------------------------------------------
!**   2.    Calcul de sigma Humidite.
!**         ------------------------

!     IF ( .NOT. LAEHUM ) THEN
RSGHUM(:,:)=ESIG(NFLEVG+1:2*NFLEVG,:)
!     ENDIF

!**----------------------------------------------------------------------------
!**   3.    Preparation des champs globaux.
!**         ------------------------------

DO JN = 1,NFLEVG
  DO JPG = 1,NGPTOT
    ZCH1(JPG,JN)=RSGPHI(JN,JPG)
    ZCH1(JPG,JN+NFLEVG)=RSGHUM(JN,JPG)
  ENDDO
  CLTYP(JN)='ETAPHI'
  CLTYP(JN+NFLEVG)='ETAHU'
  ILEV(JN)=JN
  ILEV(JN+NFLEVG)=JN
ENDDO

IND=2*NFLEVG

CALL SUARPIO(2)

DO JN = 1,IND
  IF (NAGDIO(1,JN) /= MYPROC) THEN
    IOPROC=NAGDIO(1,JN)
    CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IOPROC,1,ZCH1(1,JN),JN)
  ENDIF
ENDDO

!**----------------------------------------------------------------------------
!**   4.    Alimentation fichier apres reception des champs.
!**         -----------------------------------------------

WRITE(NULOUT,'(/,'' --> alimentation par ecart-types''&
 & ,'' d erreur d analyse'')')  

DO JN = 1,IND
  IF (NAGDIO(1,JN) == MYPROC) THEN
    IOPROC=NAGDIO(1,JN)
    CALL DIWRGRID_RECV(YDGEOMETRY,1,ZCH1(:,JN),JN,ZCH2(:,JN))
    CALL FAIENC(IREP,NULASS,'S',ILEV(JN),CLTYP(JN),ZCH2(1,JN),.FALSE.)
  ENDIF
ENDDO

!**----------------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CALICE',1,ZHOOK_HANDLE)
END SUBROUTINE CALICE
