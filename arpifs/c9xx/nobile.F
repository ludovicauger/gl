      SUBROUTINE NOBILE(KCLIMA,
     &                  PTS,PWS,PTP,PWP,PSNS,PGZ0F,PALBF,PEMISF,PGETRL,
     &                  PITM,PVEG,PVRLAN,PVRLDI,PVAROG,PWL,PTPC,PWPC)

!**** *NOBILE*  Compute pole values of surface variables if required.

!     Purpose.
!     --------
!           The pole values are computed from the nearest parallel.

!**   Interface.
!     ----------
!        *CALL* *NOBILE

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------

!        PARDIM
!        YOMDIM
!        YOMLUN
!        YOMDPHY
!        YOMCST
!        YOMGEM
!        YOMGP0
!        YOMGPD
!        YOMGC
!        YOMPHY
!        YOEPHY

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Modifications.
!     --------------
!        Original : 92-03-03
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLSM
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOEN
      USE YOEPHY   , ONLY : LEPHYS

      IMPLICIT LOGICAL(L)


      REAL PTS(0:NDLSM,NDGSA:NDGEN),     PWS(0:NDLSM,NDGSA:NDGEN)
      REAL PTP(0:NDLSM,NDGSA:NDGEN),     PWP(0:NDLSM,NDGSA:NDGEN)
      REAL PSNS(0:NDLSM,NDGSA:NDGEN),    PGZ0F(0:NDLSM,NDGSA:NDGEN)
      REAL PALBF(0:NDLSM,NDGSA:NDGEN),   PEMISF(0:NDLSM,NDGSA:NDGEN)
      REAL PGETRL(0:NDLSM,NDGSA:NDGEN),  PITM(0:NDLSM,NDGSA:NDGEN)
      REAL PVEG(0:NDLSM,NDGSA:NDGEN),    PVRLAN(0:NDLSM,NDGSA:NDGEN)
      REAL PVRLDI(0:NDLSM,NDGSA:NDGEN),  PVAROG(0:NDLSM,NDGSA:NDGEN,4)
      REAL PWL(0:NDLSM,NDGSA:NDGEN),     PTPC(0:NDLSM,NDGSA:NDGEN)
      REAL PWPC(0:NDLSM,NDGSA:NDGEN)


!------------------------------------------------------------------------

!*       1.    Surface variables.
!              ------------------


      WRITE(NULOUT,*) ' THE POLES ARE COMPUTED '

!*       1.1   Surface temperature

      ZMEANN = 0.
      DO JLON = 1, NLOEN(1)
        ZMEANN = ZMEANN + PTS(JLON,1)
      ENDDO

      DO JLON = 1, NLOEN(1)
        PTS(JLON,0) = ZMEANN/NLOEN(1)
      ENDDO

      ZMEANS = 0.
      DO JLON = 1, NLOEN(NDGL)
        ZMEANS = ZMEANS + PTS(JLON,NDGL)
      ENDDO

      DO JLON = 1, NLOEN(NDGL)
        PTS(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
      ENDDO

!*       1.2   Soil moisture

      ZMEANN = 0.
      DO JLON = 1, NLOEN(1)
        ZMEANN = ZMEANN + PWS(JLON,1)
      ENDDO

      DO JLON = 1, NLOEN(1)
        PWS(JLON,0) = ZMEANN/NLOEN(1)
      ENDDO

      ZMEANS = 0.
      DO JLON = 1, NLOEN(NDGL)
        ZMEANS = ZMEANS + PWS(JLON,NDGL)
      ENDDO

      DO JLON = 1, NLOEN(NDGL)
        PWS(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
      ENDDO

!*       1.3   Deep soil temperature

      ZMEANN = 0.
      DO JLON = 1, NLOEN(1)
        ZMEANN = ZMEANN + PTP(JLON,1)
      ENDDO

      DO JLON = 1, NLOEN(1)
        PTP(JLON,0) = ZMEANN/NLOEN(1)
      ENDDO

      ZMEANS = 0.
      DO JLON = 1, NLOEN(NDGL)
        ZMEANS = ZMEANS + PTP(JLON,NDGL)
      ENDDO

      DO JLON = 1, NLOEN(NDGL)
        PTP(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
      ENDDO

!*       1.4   Deep soil moisture

      ZMEANN = 0.
      DO JLON = 1, NLOEN(1)
        ZMEANN = ZMEANN + PWP(JLON,1)
      ENDDO

      DO JLON = 1, NLOEN(1)
        PWP(JLON,0) = ZMEANN/NLOEN(1)
      ENDDO

      ZMEANS = 0.
      DO JLON = 1, NLOEN(NDGL)
        ZMEANS = ZMEANS + PWP(JLON,NDGL)
      ENDDO

      DO JLON = 1, NLOEN(NDGL)
        PWP(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
      ENDDO

!*       1.5   Snow depth

      ZMEANN = 0.
      DO JLON = 1, NLOEN(1)
        ZMEANN = ZMEANN + PSNS(JLON,1)
      ENDDO

      DO JLON = 1, NLOEN(1)
        PSNS(JLON,0) = ZMEANN/NLOEN(1)
      ENDDO

      ZMEANS = 0.
      DO JLON = 1, NLOEN(NDGL)
        ZMEANS = ZMEANS + PSNS(JLON,NDGL)
      ENDDO

      DO JLON = 1, NLOEN(NDGL)
        PSNS(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
      ENDDO

      IF(KCLIMA.EQ.0) THEN


!------------------------------------------------------------------------

!*       2.    Other surface fields.
!              ---------------------


!*       2.1   Albedo

        ZMEANN = 0.
        DO JLON = 1, NLOEN(1)
          ZMEANN = ZMEANN + PALBF(JLON,1)
        ENDDO

        DO JLON = 1, NLOEN(1)
          PALBF(JLON,0) = ZMEANN/NLOEN(1)
        ENDDO

        ZMEANS = 0.
        DO JLON = 1, NLOEN(NDGL)
          ZMEANS = ZMEANS + PALBF(JLON,NDGL)
        ENDDO

        DO JLON = 1, NLOEN(NDGL)
          PALBF(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
        ENDDO

!*       2.2   Emissivity

        ZMEANN = 0.
        DO JLON = 1, NLOEN(1)
          ZMEANN = ZMEANN + PEMISF(JLON,1)
        ENDDO

        DO JLON = 1, NLOEN(1)
          PEMISF(JLON,0) = ZMEANN/NLOEN(1)
        ENDDO

        ZMEANS = 0.
        DO JLON = 1, NLOEN(NDGL)
          ZMEANS = ZMEANS + PEMISF(JLON,NDGL)
        ENDDO

        DO JLON = 1, NLOEN(NDGL)
          PEMISF(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
        ENDDO

!*       2.3   Standard deviation

        ZMEANN = 0.
        DO JLON = 1, NLOEN(1)
          ZMEANN = ZMEANN + PGETRL(JLON,1)
        ENDDO

        DO JLON = 1, NLOEN(1)
          PGETRL(JLON,0) = ZMEANN/NLOEN(1)
        ENDDO

        ZMEANS = 0.
        DO JLON = 1, NLOEN(NDGL)
          ZMEANS = ZMEANS + PGETRL(JLON,NDGL)
        ENDDO

        DO JLON = 1, NLOEN(NDGL)
          PGETRL(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
        ENDDO

!*       2.4   Land sea mask

        ZMEANN = 0.
        DO JLON = 1, NLOEN(1)
          ZMEANN = ZMEANN + PITM(JLON,1)
        ENDDO

        ZMEANN=REAL(NLOEN(1))*MAX(0.,SIGN(1.,ZMEANN
     &   -0.5*REAL(NLOEN(1))))

        DO JLON = 1, NLOEN(1)
          PITM(JLON,0) = ZMEANN/NLOEN(1)
        ENDDO

        ZMEANS = 0.
        DO JLON = 1, NLOEN(NDGL)
          ZMEANS = ZMEANS + PITM(JLON,NDGL)
        ENDDO

        ZMEANS=REAL(NLOEN(NDGL))*MAX(0.,SIGN(1.,ZMEANS
     &   -0.5*REAL(NLOEN(NDGL))))

        DO JLON = 1, NLOEN(NDGL)
          PITM(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
        ENDDO

!*       2.5   Proportion of vegetation

        ZMEANN = 0.
        DO JLON = 1, NLOEN(1)
          ZMEANN = ZMEANN + PVEG(JLON,1)
        ENDDO

        DO JLON = 1, NLOEN(1)
          PVEG(JLON,0) = ZMEANN/NLOEN(1)
        ENDDO

        ZMEANS = 0.
        DO JLON = 1, NLOEN(NDGL)
          ZMEANS = ZMEANS + PVEG(JLON,NDGL)
        ENDDO

        DO JLON = 1, NLOEN(NDGL)
          PVEG(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
        ENDDO

!*       2.6   Roughness length

        ZMEANN = 0.
        DO JLON = 1, NLOEN(1)
          ZMEANN = ZMEANN + PGZ0F(JLON,1)
        ENDDO

        DO JLON = 1, NLOEN(1)
          PGZ0F(JLON,0) = ZMEANN/NLOEN(1)
        ENDDO

        ZMEANS = 0.
        DO JLON = 1, NLOEN(NDGL)
          ZMEANS = ZMEANS + PGZ0F(JLON,NDGL)
        ENDDO

        DO JLON = 1, NLOEN(NDGL)
          PGZ0F(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
        ENDDO

        IF (LEPHYS) THEN

!*          3.1   East-West Var of Orog.

          ZMEANN = 0.
          DO JLON = 1, NLOEN(1)
            ZMEANN = ZMEANN + PVAROG(JLON,1,1)
          ENDDO

          DO JLON = 1, NLOEN(1)
            PVAROG(JLON,0,1) = ZMEANN/NLOEN(1)
          ENDDO

          ZMEANS = 0.
          DO JLON = 1, NLOEN(NDGL)
            ZMEANS = ZMEANS + PVAROG(JLON,NDGL,1)
          ENDDO

          DO JLON = 1, NLOEN(NDGL)
            PVAROG(JLON,NDGL+1,1) = ZMEANS/NLOEN(NDGL)
          ENDDO

!*          3.2   North-South Var of Orog.

          ZMEANN = 0.
          DO JLON = 1, NLOEN(1)
            ZMEANN = ZMEANN + PVAROG(JLON,1,2)
          ENDDO

          DO JLON = 1, NLOEN(1)
            PVAROG(JLON,0,2) = ZMEANN/NLOEN(1)
          ENDDO

          ZMEANS = 0.
          DO JLON = 1, NLOEN(NDGL)
            ZMEANS = ZMEANS + PVAROG(JLON,NDGL,2)
          ENDDO

          DO JLON = 1, NLOEN(NDGL)
            PVAROG(JLON,NDGL+1,2) = ZMEANS/NLOEN(NDGL)
          ENDDO

!*          3.3   North/West-South/East Var of Orog.

          ZMEANN = 0.
          DO JLON = 1, NLOEN(1)
            ZMEANN = ZMEANN + PVAROG(JLON,1,3)
          ENDDO

          DO JLON = 1, NLOEN(1)
            PVAROG(JLON,0,3) = ZMEANN/NLOEN(1)
          ENDDO

          ZMEANS = 0.
          DO JLON = 1, NLOEN(NDGL)
            ZMEANS = ZMEANS + PVAROG(JLON,NDGL,3)
          ENDDO

          DO JLON = 1, NLOEN(NDGL)
            PVAROG(JLON,NDGL+1,3) = ZMEANS/NLOEN(NDGL)
          ENDDO

!*          3.4   North/East-South/West Var of Orog.

          ZMEANN = 0.
          DO JLON = 1, NLOEN(1)
            ZMEANN = ZMEANN + PVAROG(JLON,1,4)
          ENDDO

          DO JLON = 1, NLOEN(1)
            PVAROG(JLON,0,4) = ZMEANN/NLOEN(1)
          ENDDO

          ZMEANS = 0.
          DO JLON = 1, NLOEN(NDGL)
            ZMEANS = ZMEANS + PVAROG(JLON,NDGL,4)
          ENDDO

          DO JLON = 1, NLOEN(NDGL)
            PVAROG(JLON,NDGL+1,4) = ZMEANS/NLOEN(NDGL)
          ENDDO

!*          3.5   Skin Water Reservoir.

          ZMEANN = 0.
          DO JLON = 1, NLOEN(1)
            ZMEANN = ZMEANN + PWL(JLON,1)
          ENDDO

          DO JLON = 1, NLOEN(1)
            PWL(JLON,0) = ZMEANN/NLOEN(1)
          ENDDO

          ZMEANS = 0.
          DO JLON = 1, NLOEN(NDGL)
            ZMEANS = ZMEANS + PWL(JLON,NDGL)
          ENDDO

          DO JLON = 1, NLOEN(NDGL)
            PWL(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
          ENDDO

!*          3.6   Relaxation soil temperature.

          ZMEANN = 0.
          DO JLON = 1, NLOEN(1)
            ZMEANN = ZMEANN + PTPC(JLON,1)
          ENDDO

          DO JLON = 1, NLOEN(1)
            PTPC(JLON,0) = ZMEANN/NLOEN(1)
          ENDDO

          ZMEANS = 0.
          DO JLON = 1, NLOEN(NDGL)
            ZMEANS = ZMEANS + PTPC(JLON,NDGL)
          ENDDO

          DO JLON = 1, NLOEN(NDGL)
            PTPC(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
          ENDDO

!*          3.7   Relaxation soil water.

          ZMEANN = 0.
          DO JLON = 1, NLOEN(1)
            ZMEANN = ZMEANN + PWPC(JLON,1)
          ENDDO

          DO JLON = 1, NLOEN(1)
            PWPC(JLON,0) = ZMEANN/NLOEN(1)
          ENDDO

          ZMEANS = 0.
          DO JLON = 1, NLOEN(NDGL)
            ZMEANS = ZMEANS + PWPC(JLON,NDGL)
          ENDDO

          DO JLON = 1, NLOEN(NDGL)
            PWPC(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
          ENDDO

        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE NOBILE
