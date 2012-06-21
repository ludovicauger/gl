      SUBROUTINE GAINA(PEPSIH,PCHIH,PTH,PQH,PEPSH,POROH,PTSH,PVAH1,
     &                 PVBH1,KFLEV,KLEN,KCLIMA,KSEGM,LDSPCH,LDNEIG1,
     &                 LDNEIG2,KLEVD,
     &                 PTS,PWS,PTP,PWP,PSNS,PGZ0F,PALBF,PEMISF,PGETRL,
     &                 PITM,PVEG,PVRLAN,PVRLDI,PVAROG,PWL,PTPC,PWPC)

!**** *GAINA*  - Grid-point Array INterpolation - APACHE

!     Purpose.
!     --------
!             Vertical interpolation is performed by means of APACHE.
!       This action is done on previously horizontally interpolated
!       3D fields. Segmentation is there because of memory saving.

!**   Interface.
!     ----------
!        *CALL* *GAINA(PEPSIH,PCHIH,PTH,PQH,PEPSH,POROH,PTSH,PVAH1,
!    S                 PVBH1,KFLEV,KLEN,KCLIMA,KSEGM,LDSPCH,LDNEIG1,
!    S                 LDNEIG2)

!        Explicit arguments :
!        --------------------

!        PEPSIH     :     Stream function (on output horiz. grid without
!                         the poles)   ---> u wind component
!        PCHIH      :     Velocity potential        -"-
!                                      ---> v wind component
!        PTH        :     Temperature               -"-
!        PQH        :     Mixing ratio              -"-
!        PEPSH       :     Surface pressure          -"-
!        POROH      :     Orography                 -"-
!        PTSH       :     Surface temperature       -"-
!        PVAH1      :     *A* coefficients of system 1
!        PVBH1      :     *B* coefficients of system 1
!        KFLEV      :     Number of vertical levels
!        KLEN       :     Number of Output Grid Points
!        KCLIMA     :     Option for climatology
!        KSEGM      :     Length of a segment
!        LDSPCH     :     .TRUE.  specific humidity interpolated
!                         .FALSE. relative humidity     -"-
!        LDNEIG1    :     Key for thermodynamics of input
!        LDNEIG2    :     Key for thermodynamics of output

!        Implicit arguments :
!        --------------------
!        PARDIM
!        YOMDIM
!        YOMCST
!        YOMCT0
!        YOMGEM
!        YOMSTA
!        YOMDPHY
!        YOMGP0
!        YOMGPD
!        YOMPHY
!        YOMPHY1
!        YOMLUN
!        YOMGC

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        APACHE
!        NOBILE
!        DACTYLO

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-18
!        Modified by L.Isaksen : 95-06-06 Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NFLEV    ,NSPEC2
      USE YOMCST   , ONLY : RG
      USE YOMCT0   , ONLY : LRPOLE
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            NBDYSZ   ,VP00
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMPHY   , ONLY : LREASUR
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGC    , ONLY : OROG

      IMPLICIT LOGICAL(L)



      REAL PVAH1(0:KFLEV),         PVBH1(0:KFLEV)


      REAL PEPSIH(NDGL*NDLON,KLEVD)
      REAL PCHIH(NDGL*NDLON,KLEVD)
      REAL PTH  (NDGL*NDLON,KLEVD)
      REAL PQH  (NDGL*NDLON,KLEVD)

      REAL PTSH  (NDGL*NDLON)
      REAL PEPSH  (NDGL*NDLON)
      REAL POROH (NDGL*NDLON)

      REAL PTS(0:NDLSM,NDGSA:NDGEN),     PWS(0:NDLSM,NDGSA:NDGEN)
      REAL PTP(0:NDLSM,NDGSA:NDGEN),     PWP(0:NDLSM,NDGSA:NDGEN)
      REAL PSNS(0:NDLSM,NDGSA:NDGEN),    PGZ0F(0:NDLSM,NDGSA:NDGEN)
      REAL PALBF(0:NDLSM,NDGSA:NDGEN),   PEMISF(0:NDLSM,NDGSA:NDGEN)
      REAL PGETRL(0:NDLSM,NDGSA:NDGEN),  PITM(0:NDLSM,NDGSA:NDGEN)
      REAL PVEG(0:NDLSM,NDGSA:NDGEN),    PVRLAN(0:NDLSM,NDGSA:NDGEN)
      REAL PVRLDI(0:NDLSM,NDGSA:NDGEN),  PVAROG(0:NDLSM,NDGSA:NDGEN,4)
      REAL PWL(0:NDLSM,NDGSA:NDGEN),     PTPC(0:NDLSM,NDGSA:NDGEN)
      REAL PWPC(0:NDLSM,NDGSA:NDGEN)

!***  Local arrays:
!     ------------
!* Necessary allocations for going to u,v wind components

      REAL ZUREL (NBDYSZ)
      REAL ZVREL (NBDYSZ)
      REAL ZSPEC1(NSPEC2),   ZSPEC2(NSPEC2)

!* Segments for APACHE

      REAL ZUA1  (KSEGM,0:KFLEV)
      REAL ZVA1  (KSEGM,0:KFLEV)
      REAL ZTA1  (KSEGM,0:KFLEV)
      REAL ZQA1  (KSEGM,0:KFLEV)

      REAL ZTSA1 (KSEGM)
      REAL ZTSA0 (KSEGM)
      REAL ZPSA1 (KSEGM)
      REAL ZOROA1(KSEGM)

      REAL ZUA2  (KSEGM,NFLEV)
      REAL ZVA2  (KSEGM,NFLEV)
      REAL ZTA2  (KSEGM,NFLEV)
      REAL ZQA2  (KSEGM,NFLEV)
      REAL ZFIA2 (KSEGM,NFLEV)
      REAL ZRHA2 (KSEGM,NFLEV)
      REAL ZPORG (KSEGM,NFLEV)

      REAL ZTSA2 (KSEGM)
      REAL ZPSA2 (KSEGM)
      REAL ZOROA2(KSEGM)

      REAL ZPR2F (KSEGM,NFLEV)

!* Output 2 D fields

      REAL ZTS2  (NDGL*NDLON)
      REAL ZPS2  (NDGL*NDLON)
      REAL ZORO2 (NDGL*NDLON)



!      -----------------------------------------------------------

!*       1.    Preparations.
!              -------------


      ZDTDZSG = -RDTDZ1/RG

      ILENT = NDGL*NDLON
      ILOOP = KLEN/KSEGM + 1
      ISTART=1
      IMAKE = KSEGM
      WRITE(NULOUT,*) 'KLEN: ',KLEN,' ILOOP: ',ILOOP

      ZDPBLC = 17500.
      ZV00   = VP00

      INDEX = 0
      DO JLAT = 1,NDGL
        DO JLON = 1,NLOEN(JLAT)
          ZORO2(INDEX+JLON) = OROG(JLON+NSTAGP(JLAT))
          ZTS2 (INDEX+JLON) = PTS(JLON,JLAT)
        ENDDO
        INDEX = INDEX + NLOEN(JLAT)
      ENDDO

      DO JL = 1,KSEGM
        ZUA1  (JL,0) = 0.
        ZVA1  (JL,0) = 0.
        ZTA1  (JL,0) = 0.
        ZQA1  (JL,0) = 0.
      ENDDO

!*       1.1   Swich to u,v.
!              -------------

      DO J = 1,NBDYSZ
        ZUREL(J) = 0.
        ZVREL(J) = 0.
      ENDDO

      DO JLEV = 1, KFLEV

        INDEX = 0
        DO JLAT = 1,NDGL
          DO JLON = 1,NLOEN(JLAT)
            ZUREL(JLON+NSTAGP(JLAT)) = PEPSIH(INDEX+JLON,JLEV)
            ZVREL(JLON+NSTAGP(JLAT)) = PCHIH(INDEX+JLON,JLEV)
          ENDDO
          INDEX = INDEX + NLOEN(JLAT)
        ENDDO

        CALL REESPESM(1,1,ZSPEC1,ZUREL)
        CALL REESPESM(1,1,ZSPEC2,ZVREL)

        CALL SPEUVSM(ZSPEC1,ZSPEC2,ZUREL,ZVREL,1,1,2,.FALSE.)

        INDEX = 0
        DO JLAT = 1,NDGL
          DO JLON = 1,NLOEN(JLAT)
            PEPSIH(INDEX+JLON,JLEV)= ZUREL(JLON+NSTAGP(JLAT))
            PCHIH(INDEX+JLON,JLEV)= ZVREL(JLON+NSTAGP(JLAT))
          ENDDO
          INDEX = INDEX + NLOEN(JLAT)
        ENDDO

      ENDDO




!      -----------------------------------------------------------

!*       2.    Vertical Interpolation: APACHE.
!              -------------------------------


      LLOBS = .FALSE.
      DO JLAP = 1,ILOOP

        INDEX = (JLAP-1)*KSEGM

        IF(JLAP.EQ.ILOOP) IMAKE = MOD(KLEN,KSEGM)
        WRITE(NULOUT,*) 'JLAP: ',JLAP,' ISTART ',ISTART,' IMAKE: ',IMAKE
        IF(IMAKE.GT.0) THEN

!*** Segmentation

          DO JLEV = 1, KFLEV
            DO JLH  = 1, IMAKE

              ZUA1  (JLH,JLEV) = PEPSIH(INDEX + JLH,JLEV)
              ZVA1  (JLH,JLEV) = PCHIH(INDEX + JLH,JLEV)
              ZTA1  (JLH,JLEV) = PTH  (INDEX + JLH,JLEV)
              ZQA1  (JLH,JLEV) = PQH  (INDEX + JLH,JLEV)

            ENDDO
          ENDDO

          DO JLH  = 1, IMAKE
            ZTSA1 (JLH)  = PTSH (INDEX + JLH)
            ZTSA2 (JLH)  = ZTS2 (INDEX + JLH)
            ZPSA1 (JLH)  = PEPSH (INDEX + JLH)
            ZOROA1(JLH)  = POROH(INDEX + JLH)
            ZOROA2(JLH)  = ZORO2(INDEX + JLH)
            ZTSA0 (JLH)  = PTSH (INDEX + JLH)+ZDTDZSG*(POROH(INDEX + 
     &       JLH)
     &       - ZORO2(INDEX+JLH))
          ENDDO

!*** Vertical interpolation

          CALL APACHE(.FALSE.,KSEGM,ISTART,IMAKE,KFLEV,NFLEV,
     &     ZTA1,ZQA1,ZUA1,ZVA1,ZPSA1,ZOROA1,PVAH1,PVBH1,
     &     ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     &     ZTA2,ZQA2,ZUA2,ZVA2,ZPSA2,ZOROA2,VAH,VBH,
     &     ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     &     ZFIA2,ZRHA2,ZPORG,LLOBS,
     &     ZPR2F,ZTSA1,ZTSA2,ZTSA0,ZDPBLC,ZV00,LDSPCH,LDNEIG1,
     &     LDNEIG2,ZDTDZSG)

          WRITE(NULOUT,*) 'AFTER APACHE '

!*** Go back

          DO JLEV = 1, NFLEV
            DO JLH  = 1, IMAKE

              PEPSIH  (INDEX + JLH,JLEV) = ZUA2  (JLH,JLEV)
              PCHIH  (INDEX + JLH,JLEV) = ZVA2  (JLH,JLEV)
              PTH  (INDEX + JLH,JLEV) = ZTA2  (JLH,JLEV)
              PQH  (INDEX + JLH,JLEV) = ZQA2  (JLH,JLEV)

            ENDDO
          ENDDO

          DO JLH  = 1, IMAKE
            ZPS2(INDEX + JLH) = ZPSA2(JLH)
          ENDDO

        ELSE
          WRITE(NULOUT,*) ' LAST LOOP IN SEGMENTATION IS EMPTY '
        ENDIF

      ENDDO


      IF (LRPOLE.AND.NDGSA.LE.0) THEN

!      -----------------------------------------------------------

!*       3.    Compute pole values for surface variables.
!              ------------------------------------------


        IF (LREASUR) CALL NOBILE(KCLIMA,
     &   PTS,PWS,PTP,PWP,PSNS,PGZ0F,PALBF,PEMISF,PGETRL,
     &   PITM,PVEG,PVRLAN,PVRLDI,PVAROG,PWL,PTPC,PWPC)

      ENDIF

!      -----------------------------------------------------------

!*       4.    Write results to *FA2*.
!              -----------------------


      CALL DACTYLO(PEPSIH,PCHIH,PTH,PQH,ZPS2,
     &             PTS,PWS,PTP,PWP,PSNS,PGZ0F,PALBF,PEMISF,PGETRL,
     &             PITM,PVEG,PVRLAN,PVRLDI,PVAROG,PWL,PTPC,PWPC)

      RETURN
      END SUBROUTINE GAINA
