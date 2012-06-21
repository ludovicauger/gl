      SUBROUTINE CPDYN(CDCONF
     &    ,KPROMA,KSTART,KPROF,PDT
     &    ,PUT1,PVT1,PTT1,PQT1,PO3T1,PWT1,PST1,PSPT1,PSPD1,PSVD1
     &    ,PSDIV,PRES,PEVEL,PGM
     &    ,PUT0,PVT0,PTT0,PQT0,PO3T0,PWT0,PST0,PSPD0,PSVD0,PRDELP
     &    ,PKAP,PRATATH,PRATATX,PKENE,PSP0L,PSP0M,PVVEL ,PSGRTL,PSGRTM
     &    ,PEVT,PVORT0,PRCORI
     &    ,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M,PWT0L,PWT0M,PST0L,PST0M
     &    ,PSPD0L,PSVD0L,PSPD0M,PSVD0M
     &    ,PVIDT9,PVIDT0,PUT0L,PVT0L
     &    ,PSP9L,PSP9M,PTT9L,PTT9M
     &    ,KFPASS,PSVT1,PSVT0,PSVT0L,PSVT0M
     &    ,PTSOL,PQSOL
     &    ,PUSIC,PVSIC,PTSIC,PSPSIC,PPDSIC,PVDSIC)


      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,LGRAQ    ,LGPO3    ,
     &            LGPL     ,LGPI     ,LSPO3    ,LSPL     ,LSPI
      USE YOMCST   , ONLY : RD       ,RETV
      USE YOMCT0   , ONLY : LSPRT    ,LSIDG    ,LRUBC    ,LRFRIC
      USE YOMDYN   , ONLY : NLOSP    ,BETADT   ,LADVAMV  ,RKRF
      USE YOMGEM   , ONLY : RSTRET
      USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
      USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
      USE YOMVX    , ONLY : VCFL

#ifdef DOC

!**** *CPDYN* - dynamic grid point calculations.

!     Purpose.
!     --------
!           Dynamic non-linear computations in grid-point space.

!**   Interface.
!     ----------
!        *CALL* *CPDYN(

!        Explicit arguments :
!        --------------------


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
!        Modified 91-05-21 by A.Lasserre-Bigorry (scalar variables)
!        Modified 91-11-01 by F Rabier (U V formulation)
!        Modified 92-03-25 by V. Ducrocq and L. Spacek (vertical advection)
!        Modified 92-05-25 by D. Giard (no deltam if adiab. NNMI iteration)
!        Modified 92-07-08 by V. Ducrocq (introduction of a curvature term
!         in the U equation, and KGL1,KGL2,PRATATX in the call)
!        Modified 92-09-16 by D. Giard (deltam with NNMI and physics skipped)
!        Modified 92-10-30 by D. Giard (CDCONF='M' for diab. NNMI iteration)
!        Modified 92-11-16 by M. Hamrud ( semi-implicit corr. returned
!                                        separately, PUSIC etc.)
!        Modified 92-12-11 by K. YESSAD (surface specific humidity
!                necessary to compute vertical advection of q in the case
!                "delta m=1" is now an input dummy argument (PQSOL) computed
!                in CPQSOL).
!        Modified OCT 1993 by K. YESSAD: semi-implicit computations
!                                        with not reduced divergence.
!        Modified 93-09-06 by E.Bazile (Liquid Water)
!        Modified 94-05-13 by C. Temperton : spectral RT option
!        Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!        Modified 96-02-20 by L. Isaksen (Adapted for Message Passing)
!        Modified 98-01-08 by E. Holm (Ozone included)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------
      REAL PUT1  (KPROMA,NFLEVG), PVT1  (KPROMA,NFLEVG)
      REAL PTT1  (KPROMA,NFLEVG), PQT1  (KPROMA,NFLEVG)
      REAL PO3T1 (KPROMA,NFLEVG), PWT1  (KPROMA,NFLEVG)
      REAL PST1  (KPROMA,NFLEVG), PSPD1 (KPROMA,NFLEVG)
      REAL PSVD1 (KPROMA,NFLEVG), PSPT1 (KPROMA       )
      REAL PSDIV (KPROMA,0:NFLEVG), PRES (KPROMA,0:NFLEVG)
      REAL PEVEL (KPROMA,0:NFLEVG), PEVT (KPROMA)
      REAL PGM   (KPROMA)
      REAL PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
      REAL PTT0  (KPROMA,NFLEVG), PQT0  (KPROMA,NFLEVG)
      REAL PO3T0 (KPROMA,NFLEVG), PWT0  (KPROMA,NFLEVG)
      REAL PST0  (KPROMA,NFLEVG), PSPD0 (NPROMA,NFLEVG)
      REAL PSVD0 (NPROMA,NFLEVG), PRDELP(KPROMA,NFLEVG)
      REAL PKAP  (KPROMA,NFLEVG)
      REAL PRATATH(KPROMA),PRATATX(KPROMA)
      REAL PKENE (KPROMA,NFLEVG)
      REAL PSP0L (KPROMA       ), PSP0M (KPROMA       )
      REAL PVVEL (KPROMA,NFLEVG)
      REAL PSGRTL(KPROMA,NFLEVG), PSGRTM(KPROMA,NFLEVG)
      REAL PVORT0(KPROMA,NFLEVG), PRCORI(KPROMA       )
      REAL PTT0L (KPROMA,NFLEVG), PTT0M (KPROMA,NFLEVG)
      REAL PQT0L (KPROMA,NFLEVG), PQT0M (KPROMA,NFLEVG)
      REAL PO3T0L(KPROMA,NFLEVG), PO3T0M(KPROMA,NFLEVG)
      REAL PWT0L (KPROMA,NFLEVG), PWT0M (KPROMA,NFLEVG)
      REAL PSPD0L(NPROMA,NFLEVG), PSPD0M(NPROMA,NFLEVG)
      REAL PSVD0L(NPROMA,NFLEVG), PSVD0M(NPROMA,NFLEVG)
      REAL PST0L (KPROMA,NFLEVG), PST0M (KPROMA,NFLEVG)
      REAL PVIDT9(KPROMA,NFLEVG), PVIDT0(KPROMA,NFLEVG)
      REAL PUT0L (KPROMA,NFLEVG), PVT0L (KPROMA,NFLEVG)
      REAL PSP9L (KPROMA       ), PSP9M (KPROMA       )
      REAL PTT9L (KPROMA,NFLEVG), PTT9M (KPROMA,NFLEVG)

      REAL PSVT1  (KPROMA,NFLEVG,KFPASS), PSVT0  (KPROMA,NFLEVG,KFPASS)
      REAL PSVT0L (KPROMA,NFLEVG,KFPASS), PSVT0M (KPROMA,NFLEVG,KFPASS)

      REAL PTSOL (KPROMA       )
      REAL PQSOL (KPROMA       )
      REAL PUSIC (KPROMA,NFLEVG), PVSIC (KPROMA,NFLEVG)
      REAL PTSIC (KPROMA,NFLEVG)
      REAL PSPSIC(KPROMA       )
      REAL PPDSIC(KPROMA,NFLEVG), PVDSIC(KPROMA,NFLEVG)
      REAL ZSIT  (KPROMA,NFLEVG), ZSID  (KPROMA,NFLEVG)
      REAL ZSITL (KPROMA,NFLEVG), ZSIDL (KPROMA,NFLEVG)
      REAL ZSITM (KPROMA,NFLEVG), ZSIDM (KPROMA,NFLEVG)
      REAL ZSISP (KPROMA       )
      REAL ZSISPL(KPROMA       ), ZSISPM(KPROMA       )
      REAL ZFLAG (KPROMA       )
      REAL ZR0   (KPROMA,NFLEVG)
      REAL ZTT0L (KPROMA,NFLEVG), ZTT0M(KPROMA,NFLEVG)

! NO SEMI-IMPLICIT NOR DELTA-M TERM IF ADIABATIC NNMI ITERATION

      ZBDT=0.
      IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B') THEN
        ZBDT=BETADT
      ELSEIF (CDCONF.EQ.'E'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'M') THEN
        ZBDT=0.
      ENDIF

!     ------------------------------------------------------------------

!*       1.    TENDENCY OF SURFACE PRESSURE
!              -----------------------------

      DO JROF=KSTART,KPROF
        IF(NLOSP.EQ.0)THEN
          ZFLAG(JROF)=1./PRES(JROF,NFLEVG)
        ELSEIF(NLOSP.EQ.1)THEN
          ZFLAG(JROF)=1.
        ENDIF
        IF(LRUBC) THEN
          PSPT1(JROF) =PSPT1 (JROF)-(PDT*PSDIV(JROF,NFLEVG)-
     &                  ABS(PDT)*PEVT(JROF))*ZFLAG(JROF)
        ELSE             
          PSPT1 (JROF)=PSPT1 (JROF)-PDT*PSDIV(JROF,NFLEVG)*ZFLAG(JROF)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------

      DO JLEV=1,NFLEVG-1
        DO JROF=KSTART,KPROF
          ZED=PDT*.5*PEVEL(JROF,JLEV)
          VCFL(JLEV)=MAX(VCFL(JLEV),ABS(ZED*PRDELP(JROF,JLEV)))
          PUT1(JROF,JLEV  )=PUT1(JROF,JLEV  )+
     &     (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))
     &     *ZED*PRDELP(JROF,JLEV  )
          PUT1(JROF,JLEV+1)=PUT1(JROF,JLEV+1)+
     &     (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))
     &     *ZED*PRDELP(JROF,JLEV+1)

          PVT1(JROF,JLEV  )=PVT1(JROF,JLEV  )+
     &     (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))
     &     *ZED*PRDELP(JROF,JLEV  )
          PVT1(JROF,JLEV+1)=PVT1(JROF,JLEV+1)+
     &     (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))
     &     *ZED*PRDELP(JROF,JLEV+1)

          PTT1(JROF,JLEV  )=PTT1(JROF,JLEV  )+
     &     (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))
     &     *ZED*PRDELP(JROF,JLEV  )
          PTT1(JROF,JLEV+1)=PTT1(JROF,JLEV+1)+
     &     (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))
     &     *ZED*PRDELP(JROF,JLEV+1)

          PQT1(JROF,JLEV  )=PQT1(JROF,JLEV  )+
     &     (PQT0(JROF,JLEV  )-PQT0(JROF,JLEV+1))
     &     *ZED*PRDELP(JROF,JLEV  )
          PQT1(JROF,JLEV+1)=PQT1(JROF,JLEV+1)+
     &     (PQT0(JROF,JLEV  )-PQT0(JROF,JLEV+1))
     &     *ZED*PRDELP(JROF,JLEV+1)

          IF (LGPO3.OR.LSPO3) THEN
            PO3T1(JROF,JLEV  )=PO3T1(JROF,JLEV  )+
     &       (PO3T0(JROF,JLEV  )-PO3T0(JROF,JLEV+1))
     &       *ZED*PRDELP(JROF,JLEV  )
            PO3T1(JROF,JLEV+1)=PO3T1(JROF,JLEV+1)+
     &       (PO3T0(JROF,JLEV  )-PO3T0(JROF,JLEV+1))
     &       *ZED*PRDELP(JROF,JLEV+1)
          ENDIF

          IF ((LGPL.OR.LSPL).AND.LADVAMV) THEN
            PWT1(JROF,JLEV  )=PWT1(JROF,JLEV  )+
     &       (PWT0(JROF,JLEV  )-PWT0(JROF,JLEV+1))
     &       *ZED*PRDELP(JROF,JLEV  )
            PWT1(JROF,JLEV+1)=PWT1(JROF,JLEV+1)+
     &       (PWT0(JROF,JLEV  )-PWT0(JROF,JLEV+1))
     &       *ZED*PRDELP(JROF,JLEV+1)
          ENDIF

          IF ((LGPI.OR.LSPI).AND.LADVAMV) THEN
            PST1(JROF,JLEV  )=PST1(JROF,JLEV  )+
     &       (PST0(JROF,JLEV  )-PST0(JROF,JLEV+1))
     &       *ZED*PRDELP(JROF,JLEV  )
            PST1(JROF,JLEV+1)=PST1(JROF,JLEV+1)+
     &       (PST0(JROF,JLEV  )-PST0(JROF,JLEV+1))
     &       *ZED*PRDELP(JROF,JLEV+1)

          ENDIF
        ENDDO
      ENDDO

!     VERTICAL ADVECTION ON THE BOTTOM LEVEL

      IF ((LMPHYS.OR.LEPHYS) .AND. .NOT.LAGPHY) THEN
        IF ( NDPSFI.EQ.1 .AND. CDCONF.NE.'E' .AND. CDCONF.NE.'F' ) THEN
          DO JROF=KSTART,KPROF
            ZED = PDT* PRDELP(JROF,NFLEVG)* PEVEL(JROF,NFLEVG)
            PUT1(JROF,NFLEVG) =PUT1(JROF,NFLEVG) + ZED* PUT0(JROF,
     &       NFLEVG)
            PVT1(JROF,NFLEVG) =PVT1(JROF,NFLEVG) + ZED* PVT0(JROF,
     &       NFLEVG)
            PTT1(JROF,NFLEVG) =PTT1(JROF,NFLEVG) -
     &       ZED* (PTSOL(JROF) - PTT0(JROF,NFLEVG))
            PQT1(JROF,NFLEVG) =PQT1(JROF,NFLEVG) -
     &       ZED* (PQSOL(JROF) - PQT0(JROF,NFLEVG))
            IF (LGPO3.OR.LSPO3) THEN
              PO3T1(JROF,NFLEVG) =PO3T1(JROF,NFLEVG) + ZED*PO3T0(JROF,
     &         NFLEVG)
            ENDIF
            IF ((LGPL.OR.LSPL).AND.LADVAMV) THEN
              PWT1(JROF,NFLEVG) =PWT1(JROF,NFLEVG) + ZED*PWT0(JROF,
     &         NFLEVG)
            ENDIF
            IF ((LGPI.OR.LSPI).AND.LADVAMV) THEN
              PST1(JROF,NFLEVG) =PST1(JROF,NFLEVG) + ZED*PST0(JROF,
     &         NFLEVG)
            ENDIF
          ENDDO

!        END VERTICAL ADVECTION ON THE BOTTOM LEVEL

        ENDIF
      ENDIF

!*        2.1   VERTICAL ADVECTION FOR SCALAR VARIABLES
!               ---------------------------------------

      DO JVAR=1,KFPASS
        DO JLEV=1,NFLEVG-1
          DO JROF=KSTART,KPROF
            ZED=PDT*.5*PEVEL(JROF,JLEV)

            PSVT1(JROF,JLEV  ,JVAR)=PSVT1(JROF,JLEV  ,JVAR)+
     &       (PSVT0(JROF,JLEV  ,JVAR)-PSVT0(JROF,JLEV+1,JVAR))
     &       *ZED*PRDELP(JROF,JLEV  )
            PSVT1(JROF,JLEV+1,JVAR)=PSVT1(JROF,JLEV+1,JVAR)+
     &       (PSVT0(JROF,JLEV  ,JVAR)-PSVT0(JROF,JLEV+1,JVAR))
     &       *ZED*PRDELP(JROF,JLEV+1)
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       3.    PRESSURE GRADIENT AND ENERGY CONVERSION.
!              ----------------------------------------


!     Convert gradients of 'TV' to gradients of T if necessary.
!     If no gradient of Q approximate (for EUL NMI)
      IF (LSPRT) THEN
        CALL GPRCP(KPROMA,KSTART,KPROF,NFLEVG,PQT0,PST0,PWT0,
     &   ZSITL,ZR0,ZSITM)
!        (ZSITL and ZSITM used as scratch space)
        DO JLEV=1,NFLEVG
          IF(LGRAQ) THEN
            DO JROF=KSTART,KPROF
              ZTT0L(JROF,JLEV)=RD*(PTT0L(JROF,JLEV)-RETV*PTT0(JROF,JLEV)
     &         *PQT0L(JROF,JLEV))/ZR0(JROF,JLEV)
              ZTT0M(JROF,JLEV)=RD*(PTT0M(JROF,JLEV)-RETV*PTT0(JROF,JLEV)
     &         *PQT0M(JROF,JLEV))/ZR0(JROF,JLEV)
            ENDDO
          ELSE
            DO JROF=KSTART,KPROF
              ZTT0L(JROF,JLEV)=RD*PTT0L(JROF,JLEV)/ZR0(JROF,JLEV)
              ZTT0M(JROF,JLEV)=RD*PTT0M(JROF,JLEV)/ZR0(JROF,JLEV)
            ENDDO
          ENDIF
        ENDDO
      ELSE
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            ZTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)
            ZTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV) -PDT*PSGRTL(JROF,JLEV)

          PVT1(JROF,JLEV)=PVT1(JROF,JLEV) -PDT*PSGRTM(JROF,JLEV)

          PTT1(JROF,JLEV)=PTT1(JROF,JLEV)
     &     +PDT*PKAP(JROF,JLEV)*PTT0(JROF,JLEV)*PVVEL(JROF,JLEV)

!     ------------------------------------------------------------------

!*       4.    HORIZONTAL ADVECTION.
!              ---------------------


          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &     +PDT* ((PVORT0(JROF,JLEV)+PRCORI(JROF))*PVT0(JROF,JLEV)
     &     -PVT0(JROF,JLEV)*PVT0L(JROF,JLEV)
     &     -PUT0(JROF,JLEV)*PUT0L(JROF,JLEV)
     &     +PKENE(JROF,JLEV)*PRATATX(JROF))
!
! Rayleigh friction
          IF(LRFRIC) THEN
            PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &       -PDT* RKRF(JLEV)*PUT0(JROF,JLEV)
          ENDIF

          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &     +PDT* (-PVIDT0(JROF,JLEV)*PVT0(JROF,JLEV)
     &     -PRCORI(JROF)*PUT0(JROF,JLEV)
     &     -PUT0(JROF,JLEV)*PVT0L(JROF,JLEV)
     &     +PVT0(JROF,JLEV)*PUT0L(JROF,JLEV)
     &     -PKENE(JROF,JLEV)*PRATATH(JROF))

          PTT1(JROF,JLEV)=PTT1(JROF,JLEV)
     &     -PDT*(ZTT0L(JROF,JLEV)*PUT0(JROF,JLEV)
     &     +ZTT0M(JROF,JLEV)*PVT0(JROF,JLEV))

          IF(LGRAQ) THEN
            PQT1(JROF,JLEV)=PQT1(JROF,JLEV)
     &       -PDT*(PQT0L(JROF,JLEV)*PUT0(JROF,JLEV)
     &       +PQT0M(JROF,JLEV)*PVT0(JROF,JLEV))
          ENDIF

          IF (LGPO3.OR.LSPO3) THEN
            PO3T1(JROF,JLEV)=PO3T1(JROF,JLEV)
     &       -PDT*(PO3T0L(JROF,JLEV)*PUT0(JROF,JLEV)
     &       +PO3T0M(JROF,JLEV)*PVT0(JROF,JLEV))
          ENDIF

          IF (LSPL.AND.LGRAQ.AND.LADVAMV) THEN
            PWT1(JROF,JLEV)=PWT1(JROF,JLEV)
     &       -PDT*(PWT0L(JROF,JLEV)*PUT0(JROF,JLEV)
     &       +PWT0M(JROF,JLEV)*PVT0(JROF,JLEV))
          ENDIF

          IF (LSPI.AND.LGRAQ.AND.LADVAMV) THEN
            PST1(JROF,JLEV)=PST1(JROF,JLEV)
     &       -PDT*(PST0L(JROF,JLEV)*PUT0(JROF,JLEV)
     &       +PST0M(JROF,JLEV)*PVT0(JROF,JLEV))
          ENDIF
        ENDDO
      ENDDO

!*           4.1     HORIZONTAL ADVECTION FOR SCALAR VARIABLES
!                    -----------------------------------------

      DO JVAR=1,KFPASS
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)
     &       -PDT*(PSVT0L(JROF,JLEV,JVAR)*PUT0(JROF,JLEV)
     &       +PSVT0M(JROF,JLEV,JVAR)*PVT0(JROF,JLEV))
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       5.    SEMI-IMPLICIT.
!              --------------


      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          IF (LSIDG) THEN
            ZSID(JROF,JLEV)=PVIDT9(JROF,JLEV)-2.*PVIDT0(JROF,JLEV)
          ELSE
            ZSID(JROF,JLEV)=(PVIDT9(JROF,JLEV)-2.*PVIDT0(JROF,JLEV))
     &       * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))
          ENDIF
          ZSITL(JROF,JLEV)=PTT9L(JROF,JLEV)-2*PTT0L(JROF,JLEV)
          ZSITM(JROF,JLEV)=PTT9M(JROF,JLEV)-2*PTT0M(JROF,JLEV)
        ENDDO
      ENDDO

      DO JROF=KSTART,KPROF
        ZSISPL(JROF)=PSP9L(JROF)-2*PSP0L(JROF)
        ZSISPM(JROF)=PSP9M(JROF)-2*PSP0M(JROF)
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

!     For "spectral RT" option, adjust semi-implicit term in
!     T-equation to compensate for later multiplication by R/Rd

      IF (LSPRT) THEN
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PTSIC(JROF,JLEV)=RD*PTSIC(JROF,JLEV)/ZR0(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPDYN
