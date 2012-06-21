      SUBROUTINE CANOVO
!-----------------------------------------------------------------------
!  DK CANOVO : Calcul des coord. des obs. sur la sphere transformee
!  ---------
!  auteur        : D.Paradis  01/98
!  modifications : 
!-----------------------------------------------------------------------
!  But : calcul des coordonnees des obs. sur la sphere transformee
!  ---
!  Sequence d'appel     : CALL CANOVO
!  ----------------
!  Arguments d'entree   :
!  ------------------
!  Arguments de sortie  :
!  -------------------
!  Sous-programme amont : SUOBA
!  --------------------
!  Sous-programmes aval : TRARECA
!  --------------------
!  COMMON utilises      : YOMGEM YOMOBA YOMCMHDR YOMDIMO YOMCST
!  ---------------
!
!  Algorithme :
!  ----------
!-----------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBTOT   ,NMXOBS
      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMHDR , ONLY : NCMLAT   ,NCMLON   ,NCMTLA   ,NCMTLO   ,
     &                      NCMRLN
      USE YOMCST   , ONLY : RPI
      USE YOMGEM   , ONLY : NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET

      IMPLICIT LOGICAL(L)

#include "fcobs.h"

      REAL ZSLAR(NMXOBS),ZSLOR(NMXOBS),ZCLOR(NMXOBS)
      REAL ZSLAC(NMXOBS),ZSLOC(NMXOBS),ZCLOC(NMXOBS)

!-----------------------------------------------------------------------

      IF ( NOBTOT .GT. NMXOBS ) 
     &  CALL ABOR1(' ** Pb dans CANOVO - NOBTOT > NMXOBS **')

      Z2PI = 2.*RPI

!-----------------------------------------------------------------------
!  - 1 -  Modele sur domaine global
!         -------------------------

      IF ( NSTTYP.EQ.1 ) THEN
        IAD = 0
        DO JOBS = 1 , NOBTOT
          ROBSAR(IAD+NCMTLA) = ROBSAR(IAD+NCMLAT)
          IF (ROBSAR(IAD+NCMLON) .LT. 0.) THEN
            ROBSAR(IAD+NCMTLO) = ROBSAR(IAD+NCMLON) + Z2PI
          ELSE
            ROBSAR(IAD+NCMTLO) = ROBSAR(IAD+NCMLON)
          ENDIF
          IAD = IAD + INTREA(ROBSAR  (IAD+NCMRLN))
        ENDDO
      ELSEIF ( NSTTYP.EQ.2 ) THEN
        IAD = 0
        DO JOBS = 1 , NOBTOT
          ZSLAR(JOBS) = SIN(ROBSAR(IAD+NCMLAT))
          ZSLOR(JOBS) = SIN(ROBSAR(IAD+NCMLON))
          ZCLOR(JOBS) = COS(ROBSAR(IAD+NCMLON))
          IAD = IAD + INTREA(ROBSAR  (IAD+NCMRLN))
        ENDDO

        ZSLAP  = RMUCEN
        ZCLAP  = SQRT(1. - RMUCEN**2)
        ZSLOP  = SIN(RLOCEN)
        ZCLOP  = COS(RLOCEN)
        ZFACDI = RSTRET
        ITYP   = 2
        CALL TRARECA (ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,NOBTOT,
     &                ZSLAP,ZCLAP,ZSLOP,ZCLOP,ZFACDI,ITYP)

        IAD = 0
        DO JOBS = 1 , NOBTOT
          ROBSAR(IAD+NCMTLA) = ASIN(ZSLAC(JOBS))
          IF ( ZSLOC(JOBS).LT.0 ) THEN
            ROBSAR(IAD+NCMTLO) = Z2PI - ACOS(ZCLOC(JOBS))
          ELSE
            ROBSAR(IAD+NCMTLO) = ACOS(ZCLOC(JOBS))
          ENDIF
          IAD = IAD + INTREA(ROBSAR  (IAD+NCMRLN))
        ENDDO

      ENDIF

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CANOVO
