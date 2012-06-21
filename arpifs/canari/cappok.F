      SUBROUTINE CAPPOK
!--------------------------------------------------------------------
!  DK CAPPOK : Interface avec CARNAK gerant le balayage des boites
!  ---------
!  auteur        : Ph.Caille 02/92
!  modifications : V.Casse 06/93, Ph.Caille 03/96
!--------------------------------------------------------------------
!  Sequence d'appel     : CALL CAPPOK
!  ----------------
!  Arguments de sortie  : flags relatifs au CQ (via ROBSAR)
!  -------------------
!  Sous-programme amont : CAVODK
!  --------------------
!  Sous-programmes aval : CARNAK
!  --------------------
!  COMMON utilises      : PARDIMO et YOMDIMO pour YOMOBA
!  ---------------        QAPABO  QABOIT
!                         YOMCOCTP (NSATEM)
!                         YOMCMHDR
!--------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE QAPABO   , ONLY : JPBNBT
      USE YOMCOCTP , ONLY : NSATEM
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE QABOIT   , ONLY : MBOXK    ,MPROBO   ,MNBOBO
      USE YOMCMHDR , ONLY : NCMNLV   ,NCMTLA
      USE YOMCT0   , ONLY : LELAM
      USE YOMLUN   , ONLY : NULOUT
      USE YOMANCS  , ONLY : RMDI

      IMPLICIT LOGICAL (L)


#include "fcobs.h"

!--------------------------------------------------------------------
!  - 1 -  Boucle implicite sur les observations par boite et type
!         -------------------------------------------------------


 101  CONTINUE

      IBOX = INCINT(MBOXK,1)

      IF ( IBOX.LE.JPBNBT ) THEN

        DO JTYP = 1 , JPNOTP

          DO JOBS = 1 , MNBOBO(IBOX,JTYP)
            IAD    = MOBPNT(MPROBO(IBOX,JTYP)-1+JOBS)
            INBWAG = INTREA(ROBSAR(IAD+NCMNLV))

            IF (INBWAG.LT.1) THEN
              WRITE(NULOUT,*) 'et oui ca existe!!!'
            ELSE
              IF (JTYP.EQ.NSATEM) INBWAG = INBWAG * 2
              IF (LELAM.AND.ROBSAR(IAD+NCMTLA).EQ.RMDI) GOTO 102
              CALL CARNAK(ROBSAR(IAD+1),JTYP,INBWAG)
            ENDIF

  102       continue
          ENDDO

        ENDDO

        GOTO 101
      ENDIF

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAPPOK
