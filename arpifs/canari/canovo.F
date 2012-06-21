      SUBROUTINE CANOVO
!-----------------------------------------------------------------------
!  DK CANOVO : Calcul des coord. des obs. sur la sphere transformee
!  ---------
!  auteur        : D.Paradis  01/98
!  modifications : R.AJJAJI   06/98 Canari/Aladin case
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

      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDGUN    ,NDGUX    ,NDLUN    ,NDLUX
      USE YOMDIMO  , ONLY : NOBTOT   ,NMXOBS
      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMHDR , ONLY : NCMLAT   ,NCMLON   ,NCMTLA   ,NCMTLO   ,
     &                      NCMRLN
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMANCS  , ONLY : RMDI
      USE YOMGEM   , ONLY : NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET
      USE YEMGEO   , ONLY : ELON1    ,ELAT1    ,ELON2    ,ELAT2    ,
     &            EDELX    ,EDELY
      USE YOMCT0   , ONLY : LELAM

      IMPLICIT LOGICAL(L)

#include "fcobs.h"

      REAL ZSLAR(NMXOBS),ZSLOR(NMXOBS),ZCLOR(NMXOBS)
      REAL ZSLAC(NMXOBS),ZSLOC(NMXOBS),ZCLOC(NMXOBS)
      REAL      PGX(NMXOBS), PGY(NMXOBS)
      INTEGER   IOBNUMA(NMXOBS)
      INTEGER   IAD1(NMXOBS)
!-----------------------------------------------------------------------

      IF ( NOBTOT .GT. NMXOBS ) 
     &  CALL ABOR1(' ** Pb dans CANOVO - NOBTOT > NMXOBS **')

      Z2PI = 2.*RPI
       
      IF ( .NOT. LELAM ) THEN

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

      ELSE

!-----------------------------------------------------------------------
!  - 1 -  Modele sur domaine limite
!         -------------------------
        ZEXT = (5.*RPI)/180.
        ZELAT1 = ELAT1 - ZEXT
        ZELAT2 = ELAT2 + ZEXT
        ZELON1 = ELON1 - ZEXT
        ZELON2 = ELON2 + ZEXT

!  calcul des limites du domaine C+I dans la grille de travail
!  -----------------------------------------------------------
        ZX1 = REAL(NDLUN-1)
        ZX2 = REAL(NDLUX-1)
        ZY1 = REAL(NDGUN-1)
        ZY2 = REAL(NDGUX-1)

!  initialisations des coordonnees (X,Y) a valeur manquante (RMDI)
!  ---------------------------------------------------------------
        IAD = 0
        DO JOBS = 1 , NOBTOT
          IAD1(JOBS)= IAD
          ROBSAR(IAD+NCMTLA) = RMDI
          ROBSAR(IAD+NCMTLO) = RMDI
          IAD=IAD+INTREA(ROBSAR(IAD+NCMRLN))
        ENDDO

!  transformation sphere reelle vers grille de travail
!  ---------------------------------------------------
        IOBS = 0
        DO JOBS = 1 , NOBTOT
          ZLAT = ROBSAR(IAD1(JOBS)+NCMLAT)
          ZLON = ROBSAR(IAD1(JOBS)+NCMLON)
          IF (ZLON.LT.0) ZLON = ZLON + Z2PI
          IF (ELON1.LT.0. .OR. ELON1.GT.Z2PI) CALL ABOR1('ELON1')
          IF (ELON2.LT.0. .OR. ELON2.GT.Z2PI) CALL ABOR1('ELON2')
          IF (ZLON.LT.0. .OR. ZLON.GT.Z2PI) CALL ABOR1('ZLON')
          ZTLON = (ZLON-ZELON1)*(ZLON-ZELON2)*(ELON2-ELON1)
          IF (ZLAT.GE.ZELAT1.AND.ZLAT.LE.ZELAT2.AND.ZTLON.LE.0.) THEN
            IOBS          = IOBS+1
            IOBNUMA(IOBS) = JOBS
            PGY(IOBS)     = ZLAT
            PGX(IOBS)     = ZLON
          ENDIF
        ENDDO
        ILEN = IOBS

        CALL EGGDIR(RPI,RA,EDELX,EDELY,ILEN,1,ILEN,NULOUT,PGX,PGY)

!  saisie des coordonnees (X,Y) des points d'obs. du domaine C+I
!  -------------------------------------------------------------
        DO IOBS = 1 , ILEN
          JOBS = IOBNUMA(IOBS)
          ZY  = PGY(IOBS) / EDELY
          ZX  = PGX(IOBS) / EDELX
          IF ( ZX.GE.ZX1 .AND. ZX.LE.ZX2 .AND. ZY.GE.ZY1 .AND.
     &     ZY.LE.ZY2                                       ) THEN
            ROBSAR(IAD1(JOBS)+NCMTLA) = ZY
            ROBSAR(IAD1(JOBS)+NCMTLO) = ZX
          ENDIF
        ENDDO
       ENDIF

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CANOVO
