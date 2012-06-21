      SUBROUTINE CAHORR
!****-------------------------------------------------------------------
!**** CAHORR : Horizontal interpolation of the model errors
!**** ------   from grid points to observation points.
!****          Bilinear interpolation from the 4 nearest grid points.
!****
!**** AUTEURS: PM 02/91,  FT 06/94
!****-------------------------------------------------------------------
!**   Purpose.
!**   -------
!**         Feeding the arrays EPHI and EHU (and ESST) with the model
!**   errors at the observation points, from the model errors in
!**   grid points by an ordinary bilinear interpolation.
!**
!**         The common QARBUR is an implicit output of CAHORR
!**         The common QASSET is an implicit input to CAHORR: it
!**         contains the model errors in grid points (we assume
!**         everything can fit in memory. No I/O scheme)
!****-------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NFLEV
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMCST   , ONLY : RPI
      USE YOMCMHDR , ONLY : NCMTLA   ,NCMTLO
      USE YOMANCS  , ONLY : RMDI
      USE YOMGEM   , ONLY : NLOEN
      USE YOMLEG   , ONLY : RLATI
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE QASSET   , ONLY : EPHI     ,EHU      ,ESST
      USE QARBUR   , ONLY : EMMZ     ,EMMH     ,EMMST
      USE YOMCT0   , ONLY : LELAM

      IMPLICIT LOGICAL(L)



!*   1. EXPAND GRID-POINTS ARRAYS OF QASSET, BY REPEATING MERIDIANS
!*      NLOEN(JGL),1 AND 2 INTO MERIDIANS 0,NLOEN(JGL)+1 AND NLOEN(JGL+2).
!*      ADD ALSO TWO PARALLELS NEAR THE POLES
!       -------------------------------------
!    1.1 EXTRA MERIDIANS

      DO JLEV = 1,NFLEV
        DO JGL  = 1,NDGL
          EPHI(0,JLEV,JGL) = EPHI(NLOEN(JGL),JLEV,JGL)
          EHU (0,JLEV,JGL) = EHU (NLOEN(JGL),JLEV,JGL)
          EPHI(NLOEN(JGL)+1,JLEV,JGL) = EPHI(1,JLEV,JGL)
          EHU (NLOEN(JGL)+1,JLEV,JGL) = EHU (1,JLEV,JGL)
          EPHI(NLOEN(JGL)+2,JLEV,JGL) = EPHI(2,JLEV,JGL)
          EHU (NLOEN(JGL)+2,JLEV,JGL) = EHU (2,JLEV,JGL)
        ENDDO
      ENDDO
      DO JGL  = 1,NDGL
        ESST(0,JGL) = ESST(NLOEN(JGL),JGL)
        ESST(NLOEN(JGL)+1,JGL) = ESST(1,JGL)
        ESST(NLOEN(JGL)+2,JGL) = ESST(2,JGL)
      ENDDO

!    1.2 EXTRA PARALLELS

      IF ( .NOT. LELAM ) THEN

        DO JLEV = 1,NFLEV

! COMPUTATION OF VALUES AT NORTH AND SOUTH POLES.
          ZMEAN1 = 0.
          ZMEAN2 = 0.
          ZMEAS1 = 0.
          ZMEAS2 = 0.
          DO JLON = 1,NLOEN(1)
            ZMEAN1 = ZMEAN1 + EPHI(JLON,JLEV,1)
            ZMEAN2 = ZMEAN2 + EHU (JLON,JLEV,1)
            ZMEAS1 = ZMEAS1 + EPHI(JLON,JLEV,NDGL)
            ZMEAS2 = ZMEAS2 + EHU (JLON,JLEV,NDGL)
          ENDDO
          ZMEAN1 = ZMEAN1/NLOEN(1)
          ZMEAN2 = ZMEAN2/NLOEN(1)
          ZMEAS1 = ZMEAS1/NLOEN(NDGL)
          ZMEAS2 = ZMEAS2/NLOEN(NDGL)
          DO JLON = 0,NLOEN(0)+2
            EPHI(JLON,JLEV,0) = ZMEAN1
            EHU (JLON,JLEV,0) = ZMEAN2
            EPHI(JLON,JLEV,NDGL+1) = ZMEAS1
            EHU (JLON,JLEV,NDGL+1) = ZMEAS2
          ENDDO

! COMPUTATION OF VALUES FOR PARALLELS -1 AND NDGL+2 (WITH SYMETRISATION)
          IMIDDLE = NLOEN(1)/2
          DO JLON = 0,IMIDDLE
            ISYM = JLON + IMIDDLE
            EPHI(JLON,JLEV,-1) = EPHI(ISYM,JLEV,1)
            EHU (JLON,JLEV,-1) = EHU (ISYM,JLEV,1)
            EPHI(JLON,JLEV,NDGL+2) = EPHI(ISYM,JLEV,NDGL)
            EHU (JLON,JLEV,NDGL+2) = EHU (ISYM,JLEV,NDGL)
          ENDDO
          DO JLON = IMIDDLE+1,NLOEN(1)+2
            ISYM = JLON - IMIDDLE
            EPHI(JLON,JLEV,-1) = EPHI(ISYM,JLEV,1)
            EHU (JLON,JLEV,-1) = EHU (ISYM,JLEV,1)
            EPHI(JLON,JLEV,NDGL+2) = EPHI(ISYM,JLEV,NDGL)
            EHU (JLON,JLEV,NDGL+2) = EHU (ISYM,JLEV,NDGL)
          ENDDO
        ENDDO

! COMPUTATION OF VALUES AT NORTH AND SOUTH POLES.
        ZMEAN = 0.
        ZMEAS = 0.
        DO JLON = 1,NLOEN(1)
          ZMEAN = ZMEAN + ESST(JLON,1)
          ZMEAS = ZMEAS + ESST(JLON,NDGL)
        ENDDO
        ZMEAN = ZMEAN/NLOEN(1)
        ZMEAS = ZMEAS/NLOEN(NDGL)
        DO JLON = 0,NLOEN(0)+2
          ESST(JLON,0) = ZMEAN
          ESST(JLON,NDGL+1) = ZMEAS
        ENDDO

! COMPUTATION OF VALUES FOR PARALLELS -1 AND NDGL+2 (WITH SYMETRISATION)
        IMIDDLE = NLOEN(1)/2
        DO JLON = 0,IMIDDLE
          ISYM = JLON + IMIDDLE
          ESST(JLON,-1) = ESST(ISYM,1)
          ESST(JLON,NDGL+2) = ESST(ISYM,NDGL)
        ENDDO
        DO JLON = IMIDDLE+1,NLOEN(1)+2
          ISYM = JLON - IMIDDLE
          ESST(JLON,-1) = ESST(ISYM,1)
          ESST(JLON,NDGL+2) = ESST(ISYM,NDGL)
        ENDDO

      ENDIF

!*       2. LOOP OVER ALL THE OBSERVATIONS.
!           -------------------------------
!   We initialise to zero variables to count NON-TOVS and TOVS obs.


      ICOUNT = 0

      DO JOBS = 1,NOBTOT
        ICURPO = MOBPNT(JOBS)
        ZLAO = ROBSAR(ICURPO+NCMTLA)
        ZLOO = ROBSAR(ICURPO+NCMTLO)
        ICOUNT=ICOUNT+1
        IF (LELAM) THEN
          IF (ZLAO.EQ.RMDI) GOTO 210

!     TRANSFORMATION DES COORDONNEES EN INDICES.

          ZLAO = ZLAO + 1.
          ZLOO = ZLOO + 1.
          ILA = INT(ZLAO)
          ILO = INT(ZLOO)
          ILON = ILO
          ILOS = ILO
          ZDXN = ZLOO - REAL(ILO)
          ZDXS = ZLOO - REAL(ILO)
          ZDY  = ZLAO - REAL(ILA)

        ELSE

!*       2.1. LOCATE FIRST LATITUDE ROW NUMBER (ILA) TO THE NORTH
!*            OF ZLAO, AND THE TWO LONGITUDE POINT NUMBERS IMMEDIATELY
!*            TO THE WEST (ILON AND ILOS).

          ILA = ISRCHFLT(NDGL+2,RLATI(1),1,ZLAO) - 1

          IF (ZLOO .LT. 0.) ZLOO = ZLOO + 2.*RPI
          IF (ZLOO .GE. 2.*RPI) ZLOO = ZLOO - 2.*RPI
          ZDLON = 2.*RPI / NLOEN(ILA)
          ZDLOS = 2.*RPI / NLOEN(ILA+1)
          ILON  = INT(ZLOO/ZDLON) + 1
          ILOS  = INT(ZLOO/ZDLOS) + 1

!*       2.2. COMPUTE THE 4 WEIGHTS OF THE BILINEAR INTERPOLATION.

          ZDXN = ZLOO/ZDLON + 1. - ILON
          ZDXS = ZLOO/ZDLOS + 1. - ILOS
          ZDY  = (RLATI(ILA)-ZLAO)/(RLATI(ILA)-RLATI(ILA+1))
        ENDIF

        ZW1  = (1.-ZDXN)*(1.-ZDY)
        ZW2  = ZDXN*(1.-ZDY)
        ZW3  = (1.-ZDXS)*ZDY
        ZW4  = ZDXS*ZDY

!*       2.3. INTERPOLATE sigZ, sigHU AND sig SST AT THE OBS POINT
!*
        DO JLEV = 1,NFLEV
          EMMZ(JLEV,ICOUNT) = ZW1*EPHI(ILON,JLEV,ILA)
     &                      + ZW2*EPHI(ILON+1,JLEV,ILA)
     &                      + ZW3*EPHI(ILOS,JLEV,ILA+1)
     &                      + ZW4*EPHI(ILOS+1,JLEV,ILA+1)
          EMMH(JLEV,ICOUNT) = ZW1*EHU(ILON,JLEV,ILA)
     &                      + ZW2*EHU(ILON+1,JLEV,ILA)
     &                      + ZW3*EHU(ILOS,JLEV,ILA+1)
     &                      + ZW4*EHU(ILOS+1,JLEV,ILA+1)
        ENDDO
        EMMST(ICOUNT) = ZW1*ESST(ILON,ILA)
     &                + ZW2*ESST(ILON+1,ILA)
     &                + ZW3*ESST(ILOS,ILA+1)
     &                + ZW4*ESST(ILOS+1,ILA+1)
  210   continue
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAHORR
