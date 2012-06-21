      SUBROUTINE LFIVER ( PVEROU, CDSENS )
#include "lficomt.h"
C****
C        CE S/P EST CHARGE, EN MODE MULTI-TASKING, DE TOUTES LES
C        ACTIONS CONCERNANT LES "VERROUS" .
C**
C     ARGUMENTS : PVEROU ==> VERROU CONCERNE;
C                 CDSENS ==> SUFFIXE DE L'ACTION SOUHAITEE.
C                            ('ASGN','ON','OFF','REL')
C
#include "lficom0.h"
#ifndef f77
#include "precision.h"
#endif
#include "lficom1.h"
C
      CHARACTER CDSENS*(*)
C
      INTEGER INUMER, IREP, INIMES
C
      REAL PVEROU
C
      IF (CDSENS.EQ.'OFF') THEN
        CALL LOCKOFF (PVEROU)
      ELSEIF (CDSENS.EQ.'ON') THEN
        CALL LOCKON (PVEROU)
      ELSEIF (CDSENS.EQ.'REL') THEN
        CALL LOCKREL (PVEROU)
      ELSEIF (CDSENS.EQ.'ASGN') THEN
        CALL LOCKASGN (PVEROU)
      ELSE
        INUMER=JPNIL
        INIMES=0
        IREP=-3
        LLFATA=NERFAG.NE.2
        CLNSPR='LFIVER'
        CALL LFIEMS (INUMER,INIMES,IREP,LLFATA,CLMESS,CLNSPR,CLACTI)
      ENDIF
C
      RETURN
      END
