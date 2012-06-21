      SUBROUTINE CPDYNTL(CDCONF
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

!**** *CPDYNTL* - tangent linear dynamic grid point calculations.

!     Purpose.
!     --------
!     Tangent Linear Dynamic computations in grid-point space.

!**   Interface.
!     ----------
!        *CALL* *CPDYNTL(

!        Explicit arguments :
!        --------------------

!              KPROMA,KPROF : horiz. dimensioning, depth of work
!                 NFLEVG     : vert. dimensioning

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
!        Modified : 91-11-01 F Rabier (U V Formulation)
!        Modified : 92-07-08 V.Ducrocq (introduction of a new curvature term
!         in the U equation and KGL1 KGL2 PRATATX in the call)
!        Modified : MARCH 1994 by K. YESSAD: semi-implicit scheme with
!                   not reduced divergence.
!        Modified : 96-02-02 L.Isaksen Message Passing option added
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
      REAL PSDIV  (KPROMA,0:NFLEVG), PRES (KPROMA,0:NFLEVG)
      REAL PEVEL (KPROMA,0:NFLEVG)
      REAL PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
      REAL PTT0  (KPROMA,NFLEVG), PQT0  (KPROMA,NFLEVG)
      REAL PO3T0 (KPROMA,NFLEVG), PRDELP(KPROMA,NFLEVG)
      REAL PKAP  (KPROMA,NFLEVG)
      REAL PGM    (KPROMA      )
      REAL PRATATH(KPROMA      ), PRATATX(KPROMA)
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
      ELSEIF(CDCONF.EQ.'E')THEN
        ZBDT=0.
      ENDIF

!     ------------------------------------------------------------------

!*       1.    TENDENCY OF SURFACE PRESSURE
!              -----------------------------

      DO JROF=KSTART,KPROF
        IF(NLOSP.EQ.0)THEN
          PSPT1 (JROF)=PSPT1 (JROF)
     &     -PDT*PSDIV (JROF,NFLEVG)/PRES5(JROF,NFLEVG)
     &     +PDT*PSDIV5(JROF,NFLEVG)*PRES(JROF,NFLEVG)
     &     /(PRES5(JROF,NFLEVG)*PRES5(JROF,NFLEVG))
        ELSEIF(NLOSP.EQ.1)THEN
          PSPT1 (JROF)=PSPT1 (JROF)
     &     -PDT*PSDIV (JROF,NFLEVG)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------

      DO JLEV=1,NFLEVG-1
        DO JROF=KSTART,KPROF
          ZED=PDT*.5*PEVEL(JROF,JLEV)
          ZED5=PDT*.5*PEVEL5(JROF,JLEV)

          PUT1(JROF,JLEV  )=PUT1(JROF,JLEV  )+
     &     (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))
     &     *ZED5*PRDELP5(JROF,JLEV  )+
     &     (PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))
     &     *ZED*PRDELP5(JROF,JLEV  )+
     &     (PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))
     &     *ZED5*PRDELP(JROF,JLEV  )
          PUT1(JROF,JLEV+1)=PUT1(JROF,JLEV+1)+
     &     (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))
     &     *ZED5*PRDELP5(JROF,JLEV+1)+
     &     (PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))
     &     *ZED *PRDELP5(JROF,JLEV+1)+
     &     (PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))
     &     *ZED5*PRDELP (JROF,JLEV+1)

          PVT1(JROF,JLEV  )=PVT1(JROF,JLEV  )+
     &     (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))
     &     *ZED5*PRDELP5(JROF,JLEV  )+
     &     (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))
     &     *ZED*PRDELP5(JROF,JLEV  )+
     &     (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))
     &     *ZED5*PRDELP(JROF,JLEV  )
          PVT1(JROF,JLEV+1)=PVT1(JROF,JLEV+1)+
     &     (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))
     &     *ZED5*PRDELP5(JROF,JLEV+1)+
     &     (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))
     &     *ZED *PRDELP5(JROF,JLEV+1)+
     &     (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))
     &     *ZED5*PRDELP (JROF,JLEV+1)

          PTT1(JROF,JLEV  )=PTT1(JROF,JLEV  )+
     &     (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))
     &     *ZED5*PRDELP5(JROF,JLEV  )+
     &     (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))
     &     *ZED*PRDELP5(JROF,JLEV  )+
     &     (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))
     &     *ZED5*PRDELP(JROF,JLEV  )
          PTT1(JROF,JLEV+1)=PTT1(JROF,JLEV+1)+
     &     (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))
     &     *ZED5*PRDELP5(JROF,JLEV+1)+
     &     (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))
     &     *ZED *PRDELP5(JROF,JLEV+1)+
     &     (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))
     &     *ZED5*PRDELP (JROF,JLEV+1)

          PQT1(JROF,JLEV  )=PQT1(JROF,JLEV  )+
     &     (PQT0(JROF,JLEV  )-PQT0(JROF,JLEV+1))
     &     *ZED5*PRDELP5(JROF,JLEV  )+
     &     (PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))
     &     *ZED*PRDELP5(JROF,JLEV  )+
     &     (PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))
     &     *ZED5*PRDELP(JROF,JLEV  )
          PQT1(JROF,JLEV+1)=PQT1(JROF,JLEV+1)+
     &     (PQT0(JROF,JLEV  )-PQT0(JROF,JLEV+1))
     &     *ZED5*PRDELP5(JROF,JLEV+1)+
     &     (PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))
     &     *ZED *PRDELP5(JROF,JLEV+1)+
     &     (PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))
     &     *ZED5*PRDELP (JROF,JLEV+1)

          IF (LSPO3) THEN
            PO3T1(JROF,JLEV  )=PO3T1(JROF,JLEV  )+
     &       (PO3T0(JROF,JLEV  )-PO3T0(JROF,JLEV+1))
     &       *ZED5*PRDELP5(JROF,JLEV  )+
     &       (PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))
     &       *ZED*PRDELP5(JROF,JLEV  )+
     &       (PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))
     &       *ZED5*PRDELP(JROF,JLEV  )
            PO3T1(JROF,JLEV+1)=PO3T1(JROF,JLEV+1)+
     &       (PO3T0(JROF,JLEV  )-PO3T0(JROF,JLEV+1))
     &       *ZED5*PRDELP5(JROF,JLEV+1)+
     &       (PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))
     &       *ZED *PRDELP5(JROF,JLEV+1)+
     &       (PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))
     &       *ZED5*PRDELP (JROF,JLEV+1)
          ENDIF

        ENDDO
      ENDDO

!    The vertical advection at bottom level is not yet modified when NDPSI=1,
!     since Physics outputs are needed.

!*        2.1   VERTICAL ADVECTION FOR SCALAR VARIABLES
!               ---------------------------------------

      DO JVAR=1,KFPASS
        DO JLEV=1,NFLEVG-1
          DO JROF=KSTART,KPROF
            ZED=PDT*.5*PEVEL(JROF,JLEV)
            ZED5=PDT*.5*PEVEL5(JROF,JLEV)

            PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)+
     &       (PSVT0(JROF,JLEV,JVAR)-PSVT0(JROF,JLEV+1,JVAR))
     &       *ZED5*PRDELP5(JROF,JLEV)+
     &       (PSVT5(JROF,JLEV,JVAR)-PSVT5(JROF,JLEV+1,JVAR))
     &       *ZED*PRDELP5(JROF,JLEV)+
     &       (PSVT5(JROF,JLEV,JVAR)-PSVT5(JROF,JLEV+1,JVAR))
     &       *ZED5*PRDELP(JROF,JLEV)
            PSVT1(JROF,JLEV+1,JVAR)=PSVT1(JROF,JLEV+1,JVAR)+
     &       (PSVT0(JROF,JLEV,JVAR)-PSVT0(JROF,JLEV+1,JVAR))
     &       *ZED5*PRDELP5(JROF,JLEV+1)+
     &       (PSVT5(JROF,JLEV,JVAR)-PSVT5(JROF,JLEV+1,JVAR))
     &       *ZED *PRDELP5(JROF,JLEV+1)+
     &       (PSVT5(JROF,JLEV,JVAR)-PSVT5(JROF,JLEV+1,JVAR))
     &       *ZED5*PRDELP (JROF,JLEV+1)
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       3.    PRESSURE GRADIENT AND ENERGY CONVERSION.
!              ----------------------------------------


      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV) -PDT*PSGRTL(JROF,JLEV)

          PVT1(JROF,JLEV)=PVT1(JROF,JLEV) -PDT*PSGRTM(JROF,JLEV)

          PTT1(JROF,JLEV)=PTT1(JROF,JLEV)
     &     +PDT*PKAP(JROF,JLEV)*PTT5(JROF,JLEV)*PVVEL5(JROF,JLEV)
     &     +PDT*PKAP5(JROF,JLEV)*PTT0(JROF,JLEV)*PVVEL5(JROF,JLEV)
     &     +PDT*PKAP5(JROF,JLEV)*PTT5(JROF,JLEV)*PVVEL(JROF,JLEV)


!     ------------------------------------------------------------------

!*       4.    HORIZONTAL ADVECTION.
!              ---------------------


          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &     +PDT* ((PVORT5(JROF,JLEV)+PRCORI(JROF))*PVT0(JROF,JLEV)
     &     +PVORT0(JROF,JLEV)               *PVT5(JROF,JLEV)
     &     -PVT5(JROF,JLEV)*PVT0L(JROF,JLEV)
     &     -PVT0(JROF,JLEV)*PVT5L(JROF,JLEV)
     &     -PUT5(JROF,JLEV)*PUT0L(JROF,JLEV)
     &     -PUT0(JROF,JLEV)*PUT5L(JROF,JLEV)
     &     +PKENE(JROF,JLEV)*PRATATX(JROF)
     &     )
!
! Rayleigh friction
          IF(LRFRIC) THEN
            PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &       -PDT* RKRF(JLEV)*PUT0(JROF,JLEV)
          ENDIF

          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &     +PDT* (-PVIDT5(JROF,JLEV)*PVT0(JROF,JLEV)
     &     -PVIDT0(JROF,JLEV)*PVT5(JROF,JLEV)
     &     -PRCORI(JROF)*PUT0(JROF,JLEV)
     &     -PUT5(JROF,JLEV)*PVT0L(JROF,JLEV)
     &     -PUT0(JROF,JLEV)*PVT5L(JROF,JLEV)
     &     +PVT5(JROF,JLEV)*PUT0L(JROF,JLEV)
     &     +PVT0(JROF,JLEV)*PUT5L(JROF,JLEV)
     &     -PKENE(JROF,JLEV)*PRATATH(JROF)
     &     )

          PTT1(JROF,JLEV)=PTT1(JROF,JLEV)
     &     -PDT*             (PTT0L(JROF,JLEV)*PUT5(JROF,JLEV)
     &     +PTT5L(JROF,JLEV)*PUT0(JROF,JLEV)
     &     +PTT0M(JROF,JLEV)*PVT5(JROF,JLEV)
     &     +PTT5M(JROF,JLEV)*PVT0(JROF,JLEV))

          PQT1(JROF,JLEV)=PQT1(JROF,JLEV)
     &     -PDT*             (PQT0L(JROF,JLEV)*PUT5(JROF,JLEV)
     &     +PQT5L(JROF,JLEV)*PUT0(JROF,JLEV)
     &     +PQT0M(JROF,JLEV)*PVT5(JROF,JLEV)
     &     +PQT5M(JROF,JLEV)*PVT0(JROF,JLEV))
          IF (LSPO3) THEN
            PO3T1(JROF,JLEV)=PO3T1(JROF,JLEV)
     &       -PDT*             (PO3T0L(JROF,JLEV)*PUT5(JROF,JLEV)
     &       +PO3T5L(JROF,JLEV)*PUT0(JROF,JLEV)
     &       +PO3T0M(JROF,JLEV)*PVT5(JROF,JLEV)
     &       +PO3T5M(JROF,JLEV)*PVT0(JROF,JLEV))
          ENDIF
        ENDDO
      ENDDO

!*           4.1     HORIZONTAL ADVECTION FOR SCALAR VARIABLES
!                    -----------------------------------------

      DO JVAR=1,KFPASS
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)
     &       -PDT*             (PSVT0L(JROF,JLEV,JVAR)*PUT5(JROF,JLEV)
     &       +PSVT5L(JROF,JLEV,JVAR)*PUT0(JROF,JLEV)
     &       +PSVT0M(JROF,JLEV,JVAR)*PVT5(JROF,JLEV)
     &       +PSVT5M(JROF,JLEV,JVAR)*PVT0(JROF,JLEV))
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       5.    SEMI-IMPLICIT.
!              --------------


      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          IF (LSIDG) THEN
            ZSID(JROF,JLEV)=(PVIDT9(JROF,JLEV)-2.*PVIDT0(JROF,JLEV))
          ELSE
            ZSID(JROF,JLEV)=(PVIDT9(JROF,JLEV)-2.*PVIDT0(JROF,JLEV))
     &       * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))
          ENDIF
          ZSITL(JROF,JLEV)=PTT9L(JROF,JLEV)-2*PTT0L(JROF,JLEV)
          ZSITM(JROF,JLEV)=PTT9M(JROF,JLEV)-2*PTT0M(JROF,JLEV)
        ENDDO
      ENDDO


      DO JROF=KSTART,KPROF
        ZSISPL(JROF)=PSP9L(JROF)-2*PSPL(JROF)
        ZSISPM(JROF)=PSP9M(JROF)-2*PSPM(JROF)
      ENDDO

      IPROFS=KPROF-KSTART+1
      CALL SITNU(KPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),
     &           ZSISP(KSTART),IPROFS)
      CALL SIGAM(KPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),
     &           ZSISPL(KSTART),IPROFS)
      CALL SIGAM(KPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),
     &           ZSISPM(KSTART),IPROFS)

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PUSIC(JROF,JLEV)= -ZBDT*ZSIDL(JROF,JLEV)*PDT*.5
          PVSIC(JROF,JLEV)= -ZBDT*ZSIDM(JROF,JLEV)*PDT*.5
          PTSIC(JROF,JLEV)= -ZBDT*ZSIT(JROF,JLEV)*PDT*.5
        ENDDO
      ENDDO

      DO JROF=KSTART,KPROF
        PSPSIC(JROF)= -ZBDT*ZSISP(JROF)*PDT*.5
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPDYNTL

