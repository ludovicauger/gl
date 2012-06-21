      SUBROUTINE WRCAN(KUNIT)
!****----------------------------------------------------------------------
!****  *WRCAN* : ecriture de quantites propres a l'analyse CANARI
!****   -----    - ecart-types d'erreur de prevision et d'analyse pour phi sol
!****            - parametres de couche limite
!****
!****  Auteur :     VC  01/93
!****----------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMCT0   , ONLY : LRPLANE
      USE YOMGC    , ONLY : GM
      USE QAETZS   , ONLY : ETPZSOL  ,ETAZSOL
      USE QAGPSF   , ONLY : RT2M5    ,RH2M5    ,RU10M5   ,RV10M5

      IMPLICIT LOGICAL(L)


      INTEGER      KUNIT, JPNC, INDEX, JGL, JLON, JVAR, IREP
      PARAMETER    (JPNC=6)
      REAL         ZREAL(NDLON*(NDGL+2),JPNC)

!**-------------------------------------------------------------------------
!**  1. Preparation des champs a copier sur le fichier de sortie.
!**     --------------------------------------------------------
!**

      INDEX = NLOEN(1)

      DO JGL = 1 , NDGL
        DO JLON = 1 , NLOEN(JGL)
          ZREAL(INDEX+JLON,1) = ETPZSOL(JLON,JGL)
          ZREAL(INDEX+JLON,2) = ETAZSOL(JLON,JGL)
          ZREAL(INDEX+JLON,3) = RT2M5  (JLON,JGL)
          ZREAL(INDEX+JLON,4) = RH2M5  (JLON,JGL)
          ZREAL(INDEX+JLON,5) = RU10M5 (JLON,JGL)
          ZREAL(INDEX+JLON,6) = RV10M5 (JLON,JGL)
        ENDDO
        INDEX = INDEX+NLOEN(JGL)
      ENDDO

      DO JVAR = 1 , JPNC
        ZREAL(1,JVAR) = 0.
        ZREAL(INDEX+1,JVAR) = 0.
      ENDDO
      DO JLON = 1 , NLOEN(1)
        ZREAL(1,1) = ZREAL(1,1) + ETPZSOL(JLON,1)
        ZREAL(1,2) = ZREAL(1,2) + ETAZSOL(JLON,1)
        ZREAL(1,3) = ZREAL(1,3) + RT2M5  (JLON,1)
        ZREAL(1,4) = ZREAL(1,4) + RH2M5  (JLON,1)
        ZREAL(1,5) = ZREAL(1,5) + RU10M5 (JLON,1)
        ZREAL(1,6) = ZREAL(1,6) + RV10M5 (JLON,1)
        ZREAL(INDEX+1,1) = ZREAL(INDEX+1,1) + ETPZSOL(JLON,NDGL)
        ZREAL(INDEX+1,2) = ZREAL(INDEX+1,2) + ETAZSOL(JLON,NDGL)
        ZREAL(INDEX+1,3) = ZREAL(INDEX+1,3) + RT2M5  (JLON,NDGL)
        ZREAL(INDEX+1,4) = ZREAL(INDEX+1,4) + RH2M5  (JLON,NDGL)
        ZREAL(INDEX+1,5) = ZREAL(INDEX+1,5) + RU10M5 (JLON,NDGL)
        ZREAL(INDEX+1,6) = ZREAL(INDEX+1,6) + RV10M5 (JLON,NDGL)
      ENDDO
      DO JVAR = 1 , JPNC
        ZREAL(1,JVAR) = ZREAL(1,JVAR) / NLOEN(1)
        ZREAL(INDEX+1,JVAR) = ZREAL(INDEX+1,JVAR) / NLOEN(1)
      ENDDO

      DO JVAR = 1 , JPNC
        DO JLON = 2 , NLOEN(1)
          ZREAL(JLON,JVAR) = ZREAL(1,JVAR)
          ZREAL(INDEX+JLON,JVAR) = ZREAL(INDEX+1,JVAR)
        ENDDO
      ENDDO

      IF ( LRPLANE ) THEN
        INDEX = NLOEN(1)
        DO JGL = 1 , NDGL
          DO JLON = 1 , NLOEN(JGL)
            ZREAL(INDEX+JLON,5) =
     &       ZREAL(INDEX+JLON,5)*GM(JLON+NSTAGP(JGL))
            ZREAL(INDEX+JLON,6) =
     &       ZREAL(INDEX+JLON,6)*GM(JLON+NSTAGP(JGL))
          ENDDO
          INDEX = INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

!**---------------------------------------------------------------------
!**  2. Alimentation du fichier.
!**     -----------------------
!**

      CALL FAIENC(IREP,KUNIT,'SURF',1,'ETP.GEOPOTENTIEL',ZREAL(1,1),
     &            .FALSE.)
      CALL FAIENC(IREP,KUNIT,'SURF',1,'ETA.GEOPOTENTIEL',ZREAL(1,2),
     &            .FALSE.)
      CALL FAIENC(IREP,KUNIT,'CLS ',0,'TEMPERATURE     ',ZREAL(1,3),
     &            .FALSE.)
      CALL FAIENC(IREP,KUNIT,'CLS ',0,'HUMI.RELATIVE   ',ZREAL(1,4),
     &            .FALSE.)
      CALL FAIENC(IREP,KUNIT,'CLS ',0,'VENT.ZONAL      ',ZREAL(1,5),
     &            .FALSE.)
      CALL FAIENC(IREP,KUNIT,'CLS ',0,'VENT.MERIDIEN   ',ZREAL(1,6),
     &            .FALSE.)

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE WRCAN
