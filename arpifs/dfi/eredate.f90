      SUBROUTINE EREDATE

!     Mise a jour de la date pour la finalisation
!     D. Giard 98-09-22

      USE YOMCST   , ONLY : RDAY
      USE YOMLUN   , ONLY : NULOUT
      USE YOMRIP   , ONLY : NSSSSS   ,NINDAT

      IMPLICIT LOGICAL(L)
      INTEGER ILMOIS(12)

#include "fcttim.h"

      IDAT= NINDAT
      ISSS= NSSSSS

      ID= NDD(IDAT)
      IM= NMM(IDAT)
      IA= NCCAA(IDAT)
      IDAY= NINT(RDAY)
      IDEC= ISSS/IDAY
      IF (IDEC.NE.0) THEN
        CALL UPDCAL(ID,IM,IA,IDEC,ID,IM,IA,ILMOIS,NULOUT)
        IDAT= IA*10000+IM*100+ID        
        ISSS= MOD(ISSS,IDAY)
      ENDIF

      NINDAT= IDAT
      NSSSSS= ISSS

      RETURN
      END SUBROUTINE EREDATE
