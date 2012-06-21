      SUBROUTINE CPDYNAD(CDCONF
     &    ,KPROMA,KSTART,KPROF
     &    ,PDT,PUT1,PVT1,PTT1,PQT1,PO3T1,PSPT1
     &    ,PSDIV ,PRES,PEVEL,PGM   ,PUT0,PVT0,PTT0,PQT0,PO3T0,PRDELP
     &    ,PKAP,PRATATH,PRATATX,PKENE,PSPL,PSPM,PVVEL,PSGRTL,PSGRTM
     &    ,PVORT0,PRCORI,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M
     &    ,PVIDT9,PVIDT0,PUT0L,PVT0L,PSP9L,PSP9M,PTT9L,PTT9M
     &    ,KFPASS,PSVT1,PSVT0,PSVT0L,PSVT0M
     &    ,PUSIC,PVSIC,PTSIC,PSPSIC
     &    ,PSVT5,PSVT5L,PSVT5M
     &    ,PSDIV5,PRES5,PEVEL5,PVIDT5,PUT5,PVT5,PTT5,PQT5,PO3T5,PRDELP5
     &    ,PKAP5,PVVEL5,PVORT5,PTT5L,PTT5M,PQT5L,PQT5M,PO3T5L,PO3T5M
     &    ,PUT5L,PVT5L)

!**** *CPDYNAD* - adjoint dynamic grid point calculations.

!     Purpose.
!     --------
!     Adjoint Dynamic computations in grid-point space.

!**   Interface.
!     ----------
!        *CALL* *CPDYNAD(

!        Explicit arguments :
!        --------------------

!              KPROMA,KPROF : horiz. dimensioning, depth of work
!                 NFLEVG    : vert. dimensioning

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE documentation

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-03-22
!        Modified : 91-11-01 F Rabier (U V formulation)
!        Modified : 92-07-08 V. Ducrocq (introduction of a new curvature term
!         in the U equation and KGL1,KGL2 PRATATX in the call)
!        Modified : MARCH 1994 by K. YESSAD: semi-implicit scheme with
!                   not reduced divergence.
!        Modified : 96-02-20 L. Isaksen (Adapted for Message Passing)
!        Modified : 98-01-08 E. Holm (Ozone included)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,LSPO3
      USE YOMCT0   , ONLY : LSIDG    ,LRFRIC
      USE YOMDYN   , ONLY : NLOSP    ,BETADT  ,RKRF
      USE YOMGEM   , ONLY : RSTRET

      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------
      REAL PUT1  (KPROMA,NFLEVG), PVT1  (KPROMA,NFLEVG)
      REAL PTT1  (KPROMA,NFLEVG), PQT1  (KPROMA,NFLEVG)
      REAL PO3T1 (KPROMA,NFLEVG), PSPT1 (KPROMA       )
      REAL PSDIV (KPROMA,0:NFLEVG), PRES (KPROMA,0:NFLEVG)
      REAL PEVEL (KPROMA,0:NFLEVG)
      REAL PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
      REAL PTT0  (KPROMA,NFLEVG), PQT0  (KPROMA,NFLEVG)
      REAL PO3T0 (KPROMA,NFLEVG), PRDELP(KPROMA,NFLEVG)
      REAL PKAP  (KPROMA,NFLEVG)
      REAL PGM    (KPROMA      )
      REAL PRATATH(KPROMA      ),PRATATX(KPROMA)
      REAL PKENE (KPROMA,NFLEVG)
      REAL PSPL  (KPROMA       ), PSPM  (KPROMA       )
      REAL PVVEL (KPROMA,NFLEVG)
      REAL PSGRTL(KPROMA,NFLEVG), PSGRTM(KPROMA,NFLEVG)
      REAL PVORT0(KPROMA,NFLEVG), PRCORI(KPROMA       )
      REAL PTT0L (KPROMA,NFLEVG), PTT0M (KPROMA,NFLEVG)
      REAL PQT0L (KPROMA,NFLEVG), PQT0M (KPROMA,NFLEVG)
      REAL PO3T0L(KPROMA,NFLEVG), PO3T0M(KPROMA,NFLEVG)
      REAL PVIDT9(KPROMA,NFLEVG), PVIDT0(KPROMA,NFLEVG)
      REAL PUT0L (KPROMA,NFLEVG), PVT0L (KPROMA,NFLEVG)
      REAL PSP9L (KPROMA       ), PSP9M (KPROMA       )
      REAL PTT9L (KPROMA,NFLEVG), PTT9M (KPROMA,NFLEVG)
      REAL PUSIC (KPROMA,NFLEVG), PVSIC (KPROMA,NFLEVG)
      REAL PTSIC (KPROMA,NFLEVG)
      REAL PSPSIC(KPROMA       )
      REAL PSDIV5(KPROMA,0:NFLEVG), PRES5(KPROMA,0:NFLEVG)
      REAL PEVEL5(KPROMA,0:NFLEVG), PVIDT5(KPROMA,NFLEVG)
      REAL PUT5  (KPROMA,NFLEVG), PVT5  (KPROMA,NFLEVG)
      REAL PTT5  (KPROMA,NFLEVG), PQT5  (KPROMA,NFLEVG)
      REAL PO3T5 (KPROMA,NFLEVG)
      REAL PRDELP5(KPROMA,NFLEVG), PKAP5(KPROMA,NFLEVG)
      REAL PVVEL5(KPROMA,NFLEVG), PVORT5(KPROMA,NFLEVG)
      REAL PTT5L (KPROMA,NFLEVG), PTT5M (KPROMA,NFLEVG)
      REAL PQT5L (KPROMA,NFLEVG), PQT5M (KPROMA,NFLEVG)
      REAL PO3T5L(KPROMA,NFLEVG), PO3T5M(KPROMA,NFLEVG)
      REAL PUT5L (KPROMA,NFLEVG), PVT5L (KPROMA,NFLEVG)

!         Scalar Variables

      REAL PSVT0  (KPROMA,NFLEVG,KFPASS)
      REAL PSVT0L (KPROMA,NFLEVG,KFPASS)
      REAL PSVT0M (KPROMA,NFLEVG,KFPASS)

      REAL PSVT1  (KPROMA,NFLEVG,KFPASS)

      REAL PSVT5  (KPROMA,NFLEVG,KFPASS)
      REAL PSVT5L (KPROMA,NFLEVG,KFPASS)
      REAL PSVT5M (KPROMA,NFLEVG,KFPASS)

      REAL ZSIT  (KPROMA,NFLEVG), ZSID  (KPROMA,NFLEVG)
      REAL ZSITL (KPROMA,NFLEVG), ZSIDL (KPROMA,NFLEVG)
      REAL ZSITM (KPROMA,NFLEVG), ZSIDM (KPROMA,NFLEVG)
      REAL ZSISP (KPROMA       )
      REAL ZSISPL(KPROMA       ), ZSISPM(KPROMA       )


      ZBDT=0.
      IF(CDCONF.EQ.'A')THEN
        ZBDT=BETADT
      ELSEIF(CDCONF.EQ.'E'.OR.CDCONF.EQ.'F') THEN
        ZBDT=0.
      ENDIF

!     ------------------------------------------------------------------

      DO JLEV=1,NFLEVG
        DO JROF=1,KPROF
          ZSIT (JROF,JLEV)=0.
          ZSID (JROF,JLEV)=0.
          ZSITL(JROF,JLEV)=0.
          ZSIDL(JROF,JLEV)=0.
          ZSITM(JROF,JLEV)=0.
          ZSIDM(JROF,JLEV)=0.
        ENDDO
      ENDDO

      DO JROF=1,KPROF
        ZSISP (JROF)=0.
        ZSISPL(JROF)=0.
        ZSISPM(JROF)=0.
      ENDDO

!     ------------------------------------------------------------------

!*       5.    SEMI-IMPLICIT.
!              --------------


      DO JROF=KSTART,KPROF
        ZSISP(JROF)=ZSISP(JROF)-ZBDT*PDT*.5*PSPSIC(JROF)
        PSPSIC(JROF)=0.0
      ENDDO

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZSIT (JROF,JLEV)= ZSIT (JROF,JLEV)-ZBDT*PDT*.5*PTSIC(JROF,
     &     JLEV)
          PTSIC(JROF,JLEV)= 0.0
          ZSIDM(JROF,JLEV)= ZSIDM(JROF,JLEV)-ZBDT*PDT*.5*PVSIC(JROF,
     &     JLEV)
          PVSIC(JROF,JLEV)= 0.0
          ZSIDL(JROF,JLEV)= ZSIDL(JROF,JLEV)-ZBDT*PDT*.5*PUSIC(JROF,
     &     JLEV)
          PUSIC(JROF,JLEV)= 0.0
        ENDDO
      ENDDO

      IPROFS=KPROF-KSTART+1
      CALL SIGAMAD(KPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),
     &             ZSISPM(KSTART),IPROFS)
      CALL SIGAMAD(KPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),
     &              ZSISPL(KSTART),IPROFS)
      CALL SITNUAD(KPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),
     &             ZSISP(KSTART),IPROFS)

      DO JROF=KSTART,KPROF
        PSP9M (JROF)=PSP9M (JROF)+ZSISPM(JROF)
        PSPM  (JROF)=PSPM  (JROF)-2*ZSISPM(JROF)
        ZSISPM(JROF)=0.
        PSP9L (JROF)=PSP9L (JROF)+ZSISPL(JROF)
        PSPL  (JROF)=PSPL  (JROF)-2*ZSISPL(JROF)
        ZSISPL(JROF)=0.
      ENDDO

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PTT9M(JROF,JLEV)=PTT9M(JROF,JLEV)   +ZSITM(JROF,JLEV)
          PTT0M(JROF,JLEV)=PTT0M(JROF,JLEV) -2*ZSITM(JROF,JLEV)
          ZSITM(JROF,JLEV)=0.
          PTT9L(JROF,JLEV)=PTT9L(JROF,JLEV)   +ZSITL(JROF,JLEV)
          PTT0L(JROF,JLEV)=PTT0L(JROF,JLEV) -2*ZSITL(JROF,JLEV)
          ZSITL(JROF,JLEV)=0.
          IF (LSIDG) THEN
            PVIDT9(JROF,JLEV)=PVIDT9(JROF,JLEV)+  ZSID(JROF,JLEV)
            PVIDT0(JROF,JLEV)=PVIDT0(JROF,JLEV)-2*ZSID(JROF,JLEV)
          ELSE
            PVIDT9(JROF,JLEV)=PVIDT9(JROF,JLEV)
     &       +RSTRET*RSTRET/(PGM(JROF)*PGM(JROF)) *ZSID(JROF,JLEV)
            PVIDT0(JROF,JLEV)=PVIDT0(JROF,JLEV)
     &       -2*RSTRET*RSTRET/(PGM(JROF)*PGM(JROF)) *ZSID(JROF,JLEV)
          ENDIF
          ZSID(JROF,JLEV)= 0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       4.    HORIZONTAL ADVECTION.
!              ---------------------


!*           4.1     HORIZONTAL ADVECTION FOR SCALAR VARIABLES
!                    -----------------------------------------

      DO JVAR=1,KFPASS
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PSVT0L(JROF,JLEV,JVAR)=PSVT0L(JROF,JLEV,JVAR)
     &       -PDT* PUT5(JROF,JLEV) *PSVT1(JROF,JLEV,JVAR)
            PUT0 (JROF,JLEV)=PUT0 (JROF,JLEV)
     &       -PDT* PSVT5L(JROF,JLEV,JVAR) *PSVT1(JROF,JLEV,JVAR)
            PSVT0M(JROF,JLEV,JVAR)=PSVT0M(JROF,JLEV,JVAR)
     &       -PDT* PVT5(JROF,JLEV) *PSVT1(JROF,JLEV,JVAR)
            PVT0 (JROF,JLEV)=PVT0 (JROF,JLEV)
     &       -PDT* PSVT5M(JROF,JLEV,JVAR) *PSVT1(JROF,JLEV,JVAR)
          ENDDO
        ENDDO
      ENDDO

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          IF (LSPO3) THEN
            PO3T0L(JROF,JLEV)=PO3T0L(JROF,JLEV)
     &       -PDT* PUT5(JROF,JLEV) *PO3T1(JROF,JLEV)
            PUT0 (JROF,JLEV)=PUT0 (JROF,JLEV)
     &       -PDT* PO3T5L(JROF,JLEV) *PO3T1(JROF,JLEV)
            PO3T0M(JROF,JLEV)=PO3T0M(JROF,JLEV)
     &       -PDT* PVT5(JROF,JLEV) *PO3T1(JROF,JLEV)
            PVT0 (JROF,JLEV)=PVT0 (JROF,JLEV)
     &       -PDT* PO3T5M(JROF,JLEV) *PO3T1(JROF,JLEV)
          ENDIF

          PQT0L(JROF,JLEV)=PQT0L(JROF,JLEV)
     &     -PDT* PUT5(JROF,JLEV) *PQT1(JROF,JLEV)
          PUT0 (JROF,JLEV)=PUT0 (JROF,JLEV)
     &     -PDT* PQT5L(JROF,JLEV) *PQT1(JROF,JLEV)
          PQT0M(JROF,JLEV)=PQT0M(JROF,JLEV)
     &     -PDT* PVT5(JROF,JLEV) *PQT1(JROF,JLEV)
          PVT0 (JROF,JLEV)=PVT0 (JROF,JLEV)
     &     -PDT* PQT5M(JROF,JLEV) *PQT1(JROF,JLEV)

          PTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)
     &     -PDT* PUT5(JROF,JLEV) *PTT1(JROF,JLEV)
          PUT0 (JROF,JLEV)=PUT0 (JROF,JLEV)
     &     -PDT* PTT5L(JROF,JLEV) *PTT1(JROF,JLEV)
          PTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)
     &     -PDT* PVT5(JROF,JLEV) *PTT1(JROF,JLEV)
          PVT0 (JROF,JLEV)=PVT0 (JROF,JLEV)
     &     -PDT* PTT5M(JROF,JLEV) *PTT1(JROF,JLEV)

          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)
     &     - PDT* PVIDT5(JROF,JLEV) *PVT1(JROF,JLEV)
          PVIDT0(JROF,JLEV)=PVIDT0(JROF,JLEV)
     &     - PDT* PVT5(JROF,JLEV) *PVT1(JROF,JLEV)
          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)
     &     - PDT* PRCORI(JROF     ) *PVT1(JROF,JLEV)
          PVT0L (JROF,JLEV)=PVT0L (JROF,JLEV)
     &     - PDT* PUT5(JROF,JLEV) *PVT1(JROF,JLEV)
          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)
     &     - PDT* PVT5L (JROF,JLEV) *PVT1(JROF,JLEV)
          PUT0L (JROF,JLEV)=PUT0L (JROF,JLEV)
     &     + PDT* PVT5(JROF,JLEV) *PVT1(JROF,JLEV)
          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)
     &     + PDT* PUT5L (JROF,JLEV) *PVT1(JROF,JLEV)
          PKENE (JROF,JLEV)=PKENE (JROF,JLEV)
     &     - PDT*PRATATH(JROF)*PVT1(JROF,JLEV)
     &     + PDT*PRATATX(JROF)*PUT1(JROF,JLEV)

          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)
     &     + PDT* (PVORT5(JROF,JLEV)+PRCORI(JROF)) *PUT1(JROF,JLEV)
          PVORT0(JROF,JLEV)=PVORT0(JROF,JLEV)
     &     + PDT* PVT5(JROF,JLEV) *PUT1(JROF,JLEV)
          PVT0L (JROF,JLEV)=PVT0L (JROF,JLEV)
     &     - PDT* PVT5(JROF,JLEV) *PUT1(JROF,JLEV)
          PVT0  (JROF,JLEV)=PVT0  (JROF,JLEV)
     &     - PDT* PVT5L(JROF,JLEV) *PUT1(JROF,JLEV)
          PUT0L (JROF,JLEV)=PUT0L (JROF,JLEV)
     &     - PDT* PUT5(JROF,JLEV) *PUT1(JROF,JLEV)
          PUT0  (JROF,JLEV)=PUT0  (JROF,JLEV)
     &     - PDT* PUT5L(JROF,JLEV) *PUT1(JROF,JLEV)

! Rayleigh friction
          IF(LRFRIC) THEN
            PUT0(JROF,JLEV)=PUT0(JROF,JLEV)
     &       - PDT* RKRF(JLEV) *PUT1(JROF,JLEV)
          ENDIF

!     ------------------------------------------------------------------

!*       3.    PRESSURE GRADIENT AND ENERGY CONVERSION.
!              ----------------------------------------



          PKAP(JROF,JLEV)=PKAP(JROF,JLEV)
     &     +PDT*PTT5(JROF,JLEV)*PVVEL5(JROF,JLEV) *PTT1(JROF,JLEV)
          PTT0(JROF,JLEV)=PTT0(JROF,JLEV)
     &     +PDT*PKAP5(JROF,JLEV)*PVVEL5(JROF,JLEV) *PTT1(JROF,JLEV)
          PVVEL(JROF,JLEV)=PVVEL(JROF,JLEV)
     &     +PDT*PKAP5(JROF,JLEV)*PTT5(JROF,JLEV) *PTT1(JROF,JLEV)
          PTT1(JROF,JLEV)=PTT1(JROF,JLEV)

          PSGRTM(JROF,JLEV)= PSGRTM(JROF,JLEV) -PDT*PVT1(JROF,JLEV)
          PVT1  (JROF,JLEV)= PVT1  (JROF,JLEV)
          PSGRTL(JROF,JLEV)= PSGRTL(JROF,JLEV) -PDT*PUT1(JROF,JLEV)
          PUT1  (JROF,JLEV)= PUT1  (JROF,JLEV)

        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------


!*        2.1   VERTICAL ADVECTION FOR SCALAR VARIABLES
!               ---------------------------------------

      DO JVAR=1,KFPASS
        DO JLEV=NFLEVG-1,1,-1
          DO JROF=KSTART,KPROF
            ZED5=PDT*.5*PEVEL5(JROF,JLEV)
            ZED=0.

            PSVT0(JROF,JLEV,JVAR)=PSVT0(JROF,JLEV,JVAR)
     &       +ZED5*PRDELP5(JROF,JLEV+1)     *PSVT1(JROF,JLEV+1,JVAR)
            PSVT0(JROF,JLEV+1,JVAR)=PSVT0(JROF,JLEV+1,JVAR)
     &       -ZED5*PRDELP5(JROF,JLEV+1)     *PSVT1(JROF,JLEV+1,JVAR)
            ZED=ZED
     &       +(PSVT5(JROF,JLEV,JVAR  )-PSVT5(JROF,JLEV+1,JVAR))
     &       *PRDELP5(JROF,JLEV+1)          *PSVT1(JROF,JLEV+1,JVAR)
            PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)
     &       +(PSVT5(JROF,JLEV,JVAR  )-PSVT5(JROF,JLEV+1,JVAR))
     &       *ZED5                          *PSVT1(JROF,JLEV+1,JVAR)

            PSVT0(JROF,JLEV,JVAR)=PSVT0(JROF,JLEV,JVAR)
     &       +ZED5*PRDELP5(JROF,JLEV  )     *PSVT1(JROF,JLEV,JVAR  )
            PSVT0(JROF,JLEV+1,JVAR)=PSVT0(JROF,JLEV+1,JVAR)
     &       -ZED5*PRDELP5(JROF,JLEV  )     *PSVT1(JROF,JLEV,JVAR  )
            ZED=ZED
     &       +(PSVT5(JROF,JLEV,JVAR  )-PSVT5(JROF,JLEV+1,JVAR))
     &       *PRDELP5(JROF,JLEV  )          *PSVT1(JROF,JLEV,JVAR  )
            PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )
     &       +(PSVT5(JROF,JLEV,JVAR  )-PSVT5(JROF,JLEV+1,JVAR))
     &       *ZED5                          *PSVT1(JROF,JLEV,JVAR  )
          ENDDO
        ENDDO
      ENDDO

!     The vertical advection at bottom level is not yet modified
!     when NDPSFI=1, since Physics outputs are needed.

      DO JLEV=NFLEVG-1,1,-1
        DO JROF=KSTART,KPROF
          ZED5=PDT*.5*PEVEL5(JROF,JLEV)
          ZED=0.

          IF (LSPO3) THEN
            PO3T0(JROF,JLEV)=PO3T0(JROF,JLEV)
     &       +ZED5*PRDELP5(JROF,JLEV+1)     *PO3T1(JROF,JLEV+1)
            PO3T0(JROF,JLEV+1)=PO3T0(JROF,JLEV+1)
     &       -ZED5*PRDELP5(JROF,JLEV+1)     *PO3T1(JROF,JLEV+1)
            ZED=ZED
     &       +(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))
     &       *PRDELP5(JROF,JLEV+1)          *PO3T1(JROF,JLEV+1)
            PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)
     &       +(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))
     &       *ZED5                          *PO3T1(JROF,JLEV+1)

            PO3T0(JROF,JLEV)=PO3T0(JROF,JLEV)
     &       +ZED5*PRDELP5(JROF,JLEV  )     *PO3T1(JROF,JLEV  )
            PO3T0(JROF,JLEV+1)=PO3T0(JROF,JLEV+1)
     &       -ZED5*PRDELP5(JROF,JLEV  )     *PO3T1(JROF,JLEV  )
            ZED=ZED
     &       +(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))
     &       *PRDELP5(JROF,JLEV  )          *PO3T1(JROF,JLEV  )
            PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )
     &       +(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))
     &       *ZED5                          *PO3T1(JROF,JLEV  )
          ENDIF

          PQT0(JROF,JLEV)=PQT0(JROF,JLEV)
     &     +ZED5*PRDELP5(JROF,JLEV+1)     *PQT1(JROF,JLEV+1)
          PQT0(JROF,JLEV+1)=PQT0(JROF,JLEV+1)
     &     -ZED5*PRDELP5(JROF,JLEV+1)     *PQT1(JROF,JLEV+1)
          ZED=ZED
     &     +(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV+1)          *PQT1(JROF,JLEV+1)
          PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)
     &     +(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))
     &     *ZED5                          *PQT1(JROF,JLEV+1)

          PQT0(JROF,JLEV)=PQT0(JROF,JLEV)
     &     +ZED5*PRDELP5(JROF,JLEV  )     *PQT1(JROF,JLEV  )
          PQT0(JROF,JLEV+1)=PQT0(JROF,JLEV+1)
     &     -ZED5*PRDELP5(JROF,JLEV  )     *PQT1(JROF,JLEV  )
          ZED=ZED
     &     +(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV  )          *PQT1(JROF,JLEV  )
          PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )
     &     +(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))
     &     *ZED5                          *PQT1(JROF,JLEV  )

          PTT0(JROF,JLEV)=PTT0(JROF,JLEV)
     &     +ZED5*PRDELP5(JROF,JLEV+1)     *PTT1(JROF,JLEV+1)
          PTT0(JROF,JLEV+1)=PTT0(JROF,JLEV+1)
     &     -ZED5*PRDELP5(JROF,JLEV+1)     *PTT1(JROF,JLEV+1)
          ZED=ZED
     &     +(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV+1)          *PTT1(JROF,JLEV+1)
          PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)
     &     +(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))
     &     *ZED5                          *PTT1(JROF,JLEV+1)

          PTT0(JROF,JLEV)=PTT0(JROF,JLEV)
     &     +ZED5*PRDELP5(JROF,JLEV  )     *PTT1(JROF,JLEV  )
          PTT0(JROF,JLEV+1)=PTT0(JROF,JLEV+1)
     &     -ZED5*PRDELP5(JROF,JLEV  )     *PTT1(JROF,JLEV  )
          ZED=ZED
     &     +(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV  )          *PTT1(JROF,JLEV  )
          PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )
     &     +(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))
     &     *ZED5                          *PTT1(JROF,JLEV  )

          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)
     &     +ZED5*PRDELP5(JROF,JLEV+1)     *PVT1(JROF,JLEV+1)
          PVT0(JROF,JLEV+1)=PVT0(JROF,JLEV+1)
     &     -ZED5*PRDELP5(JROF,JLEV+1)     *PVT1(JROF,JLEV+1)
          ZED=ZED
     &     +(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV+1)          *PVT1(JROF,JLEV+1)
          PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)
     &     +(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))
     &     *ZED5                          *PVT1(JROF,JLEV+1)

          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)
     &     +ZED5*PRDELP5(JROF,JLEV  )     *PVT1(JROF,JLEV  )
          PVT0(JROF,JLEV+1)=PVT0(JROF,JLEV+1)
     &     -ZED5*PRDELP5(JROF,JLEV  )     *PVT1(JROF,JLEV  )
          ZED=ZED
     &     +(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV  )          *PVT1(JROF,JLEV  )
          PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )
     &     +(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))
     &     *ZED5                          *PVT1(JROF,JLEV  )

          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)
     &     +ZED5*PRDELP5(JROF,JLEV+1)     *PUT1(JROF,JLEV+1)
          PUT0(JROF,JLEV+1)=PUT0(JROF,JLEV+1)
     &     -ZED5*PRDELP5(JROF,JLEV+1)     *PUT1(JROF,JLEV+1)
          ZED=ZED
     &     +(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV+1)          *PUT1(JROF,JLEV+1)
          PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)
     &     +(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))
     &     *ZED5                          *PUT1(JROF,JLEV+1)

          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)
     &     +ZED5*PRDELP5(JROF,JLEV  )     *PUT1(JROF,JLEV  )
          PUT0(JROF,JLEV+1)=PUT0(JROF,JLEV+1)
     &     -ZED5*PRDELP5(JROF,JLEV  )     *PUT1(JROF,JLEV  )
          ZED=ZED
     &     +(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))
     &     *PRDELP5(JROF,JLEV  )          *PUT1(JROF,JLEV  )
          PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )
     &     +(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))
     &     *ZED5                          *PUT1(JROF,JLEV  )

          PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)
     &     +PDT*.5*ZED
          ZED=0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       1.    TENDENCY OF SURFACE PRESSURE
!              -----------------------------

      DO JROF=KSTART,KPROF
        IF(NLOSP.EQ.0)THEN
          PSDIV(JROF,NFLEVG)=PSDIV(JROF,NFLEVG)
     &     -PDT/PRES5(JROF,NFLEVG)                  *PSPT1(JROF)
          PRES(JROF,NFLEVG)=PRES(JROF,NFLEVG)
     &     +PDT*PSDIV5(JROF,NFLEVG)
     &     /(PRES5(JROF,NFLEVG)*PRES5(JROF,NFLEVG)) *PSPT1(JROF)
        ELSEIF(NLOSP.EQ.1)THEN
          PSDIV(JROF,NFLEVG)=PSDIV(JROF,NFLEVG)
     &     -PDT                                     *PSPT1(JROF)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPDYNAD



