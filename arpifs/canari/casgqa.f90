SUBROUTINE CASGQA (KMXGQ, KMXGSL, PLAT, PLON, KTYPO, KH, KTSK)
!****-------------------------------------------------------------------
!****  DK CASGQA : SELECTION D'AU PLUS KMXGQ OBSERVATIONS
!****     ------   PAR QUADRANT (OU SECTEUR)
!****
!****   Auteurs :      MCP 04/90; VC 08/92
!****-------------------------------------------------------------------
!  ENTREE:  KMXGQ : nb. max. d'obs. par secteurs
!  ------   KMXGSL: dimension de KASEL, KQSEL, PDSEL
!           PLAT  : latitude en radian
!           PLON  : longitude en radian
!           KTYPO : type d'obs traite
!           KH    : position horizontale du point traite
!           KTSK  : numero de la tache

!  SORTIE:  implicite dans common QANADA
!  ------     NIASELG ] -|
!             RZDSELG ] -| CORRESPONDANT AUX OBSERVATIONS SELECTIONNEES
!             NINSELG : EST ALORS LE NOMBRE D'OBSERVATION CONSERVEES

!  COMMON UTILISES: YOMOBA - YOMOAHDR - QANADA
!  ---------------

!  SOUS-PROGRAMMES: aucun
!  ---------------

!  DESCRIPTION:     ON TRIE LES OBSERVATIONS PAR QUADRANT. QUAND IL Y
!  -----------      A TROP D'OBSERVATIONS DANS UN QUADRANT, ON GARDE
!                   LES KMXGQ PLUS PROCHES DU POINT CENTRAL DE RECHERCHE

!  MODIFICATIONS:   07/96 F. Taillefer : suppression NIQSELG
!  -------------
!****------------------------------------------------------------------

#include "tsmbkind.h"

USE QAPCAD   , ONLY : JPQUAD
USE YOMOBA   , ONLY : ROBSAR
USE YOMCMHDR , ONLY : NCMLAT   ,NCMLON
USE QANADA   , ONLY : NINSELG  ,NIASELG  ,RZDSELG
USE YOMCST   , ONLY : RA      !cvj inlining de caquad


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISMAX



!     DUMMY REAL SCALARS
REAL_B :: PLAT
REAL_B :: PLON




INTEGER_M :: KMXGQ, KMXGSL, KTYPO, KH, KTSK

INTEGER_M :: IASEL(KMXGQ,JPQUAD), INSEL(JPQUAD), IQSEL(KMXGSL)
REAL_B ::    ZDSEL(KMXGQ,JPQUAD)
INTEGER_M :: JQ, JOB

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAD, IFTQA1, IFTQA2, II, JDEC, JTYPO

!     LOCAL REAL SCALARS
REAL_B :: ZLA1, ZLA2, ZLO1, ZLO2


#include "qadits.h"

!**---------------------------------------------------------------------
!**  - 1 - INITIALISATION PREALABLE.
!**        ------------------------
!**

INSEL = 0

JDEC = 0
DO JTYPO = 1 , KTYPO-1
  JDEC = JDEC + NINSELG(JTYPO,KH,KTSK)
ENDDO

!**---------------------------------------------------------------------
!**  - 2 - TRI PAR QUADRANT ET COMPTAGE AVEC LIMITATION EVENTUELLE.
!**        -------------------------------------------------------
!**

DO JOB = 1 , NINSELG(KTYPO,KH,KTSK)
  IAD = NIASELG(JDEC+JOB,KH,KTSK)
!vj     IQSEL(JOB) = CAQUAD(PLAT, PLON,
!vj  &                      ROBSAR(IAD+NCMLAT), ROBSAR(IAD+NCMLON))
!vj inlinning de caquad
  ZLA1 = PLAT
  ZLO1 = PLON
  ZLA2 = ROBSAR(IAD+NCMLAT)
  ZLO2 = ROBSAR(IAD+NCMLON)
  IF (CASI1N(ZLA1,ZLA2,COS(ZLO2-ZLO1)) >= _ZERO_) THEN
    IFTQA1=1
    IFTQA2=2
  ELSE
    IFTQA1=4
    IFTQA2=3
  ENDIF
  IF (CACON (ZLA2,SIN(ZLO2-ZLO1)) >= _ZERO_) THEN
    IQSEL(JOB)=IFTQA1
  ELSE
    IQSEL(JOB)=IFTQA2
  ENDIF
ENDDO
DO JOB = 1 , NINSELG(KTYPO,KH,KTSK)
  JQ = IQSEL(JOB)
  IF (INSEL(JQ) < KMXGQ) THEN
    INSEL(JQ)           = INSEL(JQ) + 1
    IASEL(INSEL(JQ),JQ) = NIASELG(JDEC+JOB,KH,KTSK)
    ZDSEL(INSEL(JQ),JQ) = RZDSELG(JDEC+JOB,KH,KTSK)
  ELSE
    II = ISMAX(INSEL(JQ), ZDSEL(1,JQ), 1)
    IF (RZDSELG(JDEC+JOB,KH,KTSK) < ZDSEL(II,JQ)) THEN
      IASEL(II,JQ) = NIASELG(JDEC+JOB,KH,KTSK)
      ZDSEL(II,JQ) = RZDSELG(JDEC+JOB,KH,KTSK)
    ENDIF
  ENDIF
ENDDO

!**---------------------------------------------------------------------
!**  - 3 - RANGEMENT POUR LA SORTIE.
!**        ------------------------
!**

NINSELG(KTYPO,KH,KTSK) = 0
DO JQ  = 1 , JPQUAD
  DO JOB = 1 , INSEL(JQ)
    NINSELG(KTYPO,KH,KTSK) = NINSELG(KTYPO,KH,KTSK) + 1
    NIASELG(JDEC+NINSELG(KTYPO,KH,KTSK),KH,KTSK) = IASEL(JOB,JQ)
    RZDSELG(JDEC+NINSELG(KTYPO,KH,KTSK),KH,KTSK) = ZDSEL(JOB,JQ)
  ENDDO
ENDDO

!**---------------------------------------------------------------------
RETURN
END SUBROUTINE CASGQA
