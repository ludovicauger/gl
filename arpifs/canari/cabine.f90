SUBROUTINE CABINE (PHI,PHU,PRESF,KPOS)
!****------------------------------------------------------------------------
!****   CABINE : INTERPOLATION VERTICALE DES ECART-TYPES D'ERREUR DE
!****   ------    PREVISION CLIMATOLOGIQUES.
!****
!****   Auteur : JH 09/90, FT 06/94 (SST)
!****------------------------------------------------------------------------

!  BUT : INTERPOLER LES ECART-TYPES D'ERREUR DE PREVISION CLIMATOLOGIQUES
!  ---   POUR LA VERTICALE KPOS A PARTIR DES VERTICALES CLIMATOLOGIQUES
!        SUR NIVEAUX PRESSION POUR PHI ET HU (RESPECTIVEMENT GEOPOTENTIEL ET
!        HUMIDITE).
!        INITIALISATION EGALEMENT DES ECART-TYPES D'ERREUR DE PREVISION POUR
!        LE CHAMP DE SST (PAS D'INTERPOLATION VERTICALE !).
!        LA METHODE UTILISEE EST L'INTERPOLATION LINEAIRE EN PRESSION
!         (...BOF... PB  03/12/90).

!  ROUTINE APPELANTE :     *CABANE*
!  -----------------

!  SOUS-PROGRAMMES APPELES :   aucun
!  -----------------------

!  ARGUMENTS D'ENTREE :
!  ------------------
!     Explicite : - PHI   : ecart-type du geopotentiel sur les JPNVS niveaux
!                           donnes par XPPRS (common QACOSS),
!                 - PHU   : ecart-type de l'humidite sur les JPNVS niveaux
!                           donnes par XPPRS (common QACOSS),
!                 - PRESF : pressions des NFLEVG niveaux a interpoler,
!                 - KPOS  : indice sur l'horizontale de la verticale.

!     Implicite :  YOMDIM QAPASS QACOSS

!  ARGUMENTS DE SORTIE :
!  -------------------
!     Explicite : aucun

!     Implicite : - QASSET : tableau ESIG (ecart-types d'erreur guess).
!                 - QAGPSF : tableaux RSGPHI et RSGHUM, et RSGSST.
!****----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE QAPASS   , ONLY : JPNVS
USE QASSET   , ONLY : ESIG
USE QALORI   , ONLY : QCAGUE
USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI   ,RSGSST
USE QACOSS   , ONLY : XPPRS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPOS

!     DUMMY REAL SCALARS
REAL_B :: PHI
REAL_B :: PHU
REAL_B :: PRESF



DIMENSION PHI(JPNVS), PHU(JPNVS)
DIMENSION PRESF(NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEV, ILEVHU, ILEVSST, JN

!     LOCAL REAL SCALARS
REAL_B :: ZCOEF


!**------------------------------------------------------------------------
!**   1.    Interpolation verticale des ecart-types de PHI et HU.
!**         ----------------------------------------------------

ILEV=JPNVS
DO JN = NFLEVG , 1 , -1
  ILEVHU=NFLEVG+JN
  120 CONTINUE
  IF (PRESF(JN) > XPPRS(ILEV).OR.ILEV == 1) THEN
    IF (PRESF(JN) < XPPRS(JPNVS).AND.PRESF(JN) > XPPRS(1))  THEN
      ZCOEF=(PRESF(JN)-XPPRS(ILEV))/(XPPRS(ILEV+1)-XPPRS(ILEV))
      ESIG(JN,KPOS)=PHI(ILEV)+ZCOEF*(PHI(ILEV+1)-PHI(ILEV))
      ESIG(ILEVHU,KPOS)=PHU(ILEV)+ZCOEF*(PHU(ILEV+1)-PHU(ILEV))
    ELSE
!           Blindage sur niveaux JN hors (1,JPNVS) :
      ESIG(JN,KPOS)=PHI(ILEV)
      ESIG(ILEVHU,KPOS)=PHU(ILEV)
    ENDIF
    ESIG(JN,KPOS)=ESIG(JN,KPOS)*SQRT(QCAGUE(1,KPOS))
    ESIG(ILEVHU,KPOS)=ESIG(ILEVHU,KPOS)*SQRT(QCAGUE(1,KPOS))
    RSGPHI(JN,KPOS)=ESIG(JN,KPOS)
    RSGHUM(JN,KPOS)=ESIG(ILEVHU,KPOS)
  ELSE
!  Recherche du niveau de pression immediatement superieur a JN
    ILEV=ILEV-1
    GOTO 120
  ENDIF
ENDDO

!**------------------------------------------------------------------------
!**   2.    Alimentation des ecart-types de SST.
!**         -----------------------------------

ILEVSST=2*NFLEVG+1
ESIG(ILEVSST,KPOS)=0.8_JPRB
RSGSST(KPOS)=ESIG(ILEVSST,KPOS)

!**------------------------------------------------------------------------
RETURN
END SUBROUTINE CABINE
