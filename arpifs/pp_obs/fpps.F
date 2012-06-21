      SUBROUTINE FPPS(CDCONF,KFPROMA,KSTART,KPROF,KOPLEV,
     &                PHLEV,
     &                PVALH,PVBH,KFPLEV,KSLEV,
     &                PFISI,PFISO,PTT0,PQT0,PIT0,PLT0,PSPT0,PTS0,PRES,
     &                PRESH)


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      USE YOMCST   , ONLY : RG

#ifdef DOC

!**** *FPPS*  - FULL-POS INTERFACE TO PPPS (surface pressure post-processing)

!     PURPOSE.
!     --------
!        Full-POS interface to PPPS, to compute pressures corresponding to
!        heights levels or eta levels of post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *FPPS*

!        EXPLICIT ARGUMENTS
!        --------------------
!               INPUT :
!               ------
!        CDCONF    : configuration of work
!        KFPROMA   : horizontal dimension
!        KSTART    : start of work
!        KPROF     : depth of work
!        KOPLEV    : numer of output levels
!        PHLEV     : values of output height levels (if CDCONF='H')
!        PVALH     : output function *A*                       (if CDCONF='E')
!        PVBH      : output function *B*                       (if CDCONF='E')
!        KFPLEV    : number of levels in output eta system     (if CDCONF='E')
!        KSLEV     : output level indexes in output eta system (if CDCONF='E')
!        PFISI     : interpolated surface geopotential
!        PFISO     : output surface geopotential
!        PTT0      : temperature
!        PQT0      : specific moisture
!        PIT0      : ice
!        PLT0      : liquid water
!        PSPT0     : interpolated surface pressure
!        PTS0      : interpolated surface temperature
!               OUTPUT:
!               ------
!        PRES      : pressure of the output levels
!        PRESH     : pressure of the output half levels (if CDCONF='E')
!                    (.,.,0) : top ; (.,.,1) : bottom

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL   : 94-04-08
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!        R. El Khatib : 97-06-26 PRESH
!        R. El Khatib : 98-08-17 Bugfix call GPPRE >> GPPREH+GPXYB+GPPREF
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER CDCONF*1

      REAL PTT0  (KFPROMA,NFLEVG), PQT0  (KFPROMA,NFLEVG)
      REAL PIT0  (KFPROMA,NFLEVG), PLT0  (KFPROMA,NFLEVG)
      REAL ZR0   (KFPROMA,NFLEVG), ZCP0  (KFPROMA,NFLEVG)
      REAL ZDELP (KFPROMA,MAX(NFLEVG,KFPLEV))
      REAL ZRDELP(KFPROMA,MAX(NFLEVG,KFPLEV))
      REAL ZLNPR (KFPROMA,MAX(NFLEVG,KFPLEV))
      REAL ZALPH (KFPROMA,MAX(NFLEVG,KFPLEV))
      REAL ZRTGR (KFPROMA,MAX(NFLEVG,KFPLEV))
      REAL ZRPRE (KFPROMA,MAX(NFLEVG,KFPLEV))
      REAL ZRPP  (KFPROMA,MAX(NFLEVG,KFPLEV))
      REAL ZVDELB(KFPLEV), ZVC(KFPLEV)
      REAL ZKAP0 (KFPROMA,NFLEVG)
      REAL ZGEOPH(KFPROMA,0:NFLEVG), ZGEOPF(KFPROMA,NFLEVG)
      REAL ZPRESH(KFPROMA,0:NFLEVG), ZPRESF(KFPROMA,NFLEVG)
      REAL ZPXPD (KFPROMA,0:NFLEVG,NPPM), ZPXP(KFPROMA,0:NFLEVG,NPPM)
      REAL PTS0  (KFPROMA), PSPT0(KFPROMA)
      REAL PFISI (KFPROMA), PFISO(KFPROMA)

      INTEGER ILEVB (KFPROMA,KOPLEV,NPPM)
      INTEGER ILEV1 (KFPROMA,1     ,NPPM)
      LOGICAL LLBELO(KFPROMA,KOPLEV), LLBLOW(KOPLEV)
      LOGICAL LLBELS(KFPROMA,KOPLEV), LLBLES(KOPLEV)
      REAL    ZGEOP (KFPROMA,KOPLEV), PHLEV (KOPLEV)
      REAL    PRES  (KFPROMA,KOPLEV)
      REAL    PRESH (KFPROMA,KOPLEV,0:1)

      INTEGER KSLEV(KOPLEV)
      REAL    PVALH(0:KFPLEV), PVBH(0:KFPLEV)
      REAL    ZPREHA (KFPROMA,0:KFPLEV), ZPREFU(KFPROMA,KFPLEV)

!     ZPRESH, ZPRESF : HALF LEVEL, FULL LEVEL PRESSURES OF MODEL LEVELS
!     ZGEOPH, ZGEOPF : HALF LEVEL, FULL LEVEL GEOPOTENTIALS
!     ZPXP : HALF,FULL AND LN HALF,FULL LEVEL GEOPOTENTIALS
!     ZPXPD: 1./D(Z) AND 1./D(LN(Z))

!     ZPREHA, ZPREFU : HALF LEVEL, FULL LEVEL PRESSURES OF OUTPUT ETA SYSTEM
!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF Cp, R AND R/Cp FROM Q
!              ------------------------------------

      CALL GPRCP(KFPROMA,KSTART,KPROF,NFLEVG,PQT0,PIT0,PLT0,
     &           ZCP0,ZR0,ZKAP0)


!*       2.    COMPUTATION OF MODEL LEVELS PRESSURES
!              -------------------------------------

      DO JROF=KSTART,KPROF
        ZPRESH(JROF,NFLEVG)=PSPT0(JROF)
      ENDDO
      CALL GPPREH(KFPROMA,KSTART,KPROF,NFLEVG,VAH,VBH,ZPRESH)
      CALL GPXYB(KFPROMA,KSTART,KPROF,NFLEVG,VDELB,VC,ZPRESH,ZDELP,
     & ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
      CALL GPPREF(KFPROMA,KSTART,KPROF,NFLEVG,VAH,VBH,ZALPH,ZPRESH,
     & ZPRESF)


!*       3.    COMPUTATION OF MODEL LEVELS GEOPOTENTIALS
!              -----------------------------------------

      DO JROF=KSTART,KPROF
        ZGEOPH(JROF,NFLEVG)=PFISI(JROF)
      ENDDO
      CALL GPGEO(KFPROMA,KSTART,KPROF,NFLEVG,ZGEOPH,ZGEOPF,PTT0,
     &           ZR0,ZLNPR,ZALPH)


!*       4.    PREPARE FOR INTERPOLATIONS
!              --------------------------

      CALL PPINITZ(KFPROMA,KSTART,KPROF,NFLEVG,ZGEOPH,ZGEOPF,ZPXP,ZPXPD)


!*       5.    COMPUTE OUTPUT PRESSURE LEVELS
!              ------------------------------


      IF (CDCONF.EQ.'Z') THEN

!        5.1   PRESSURES AT HEIGHT LEVELS

        DO JLEVP=1,KOPLEV
          DO JROF=KSTART,KPROF
            ZGEOP(JROF,JLEVP) = RG*PHLEV(JLEVP)+PFISO(JROF)
          ENDDO
        ENDDO
        CALL PPZHLEV(KFPROMA,KSTART,KPROF,NFLEVG,KOPLEV,ZGEOP,ZGEOPH,
     &   ZGEOPF,ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)
        ILOLEV=1
        ISLCT=1
        LLEXTR=.TRUE.
        LLEXTLI=.FALSE.
        CALL PPPS(KFPROMA,KSTART,KPROF,NFLEVG,KOPLEV,ILOLEV,ILEVB,
     &   ISLCT,LLEXTLI,ZGEOP,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   LLEXTR,PFISI,ZGEOPH,ZGEOPF,ZPXP,ZPXPD,ZPRESH,ZPRESF,
     &   PTS0,PRES)

      ELSEIF (CDCONF.EQ.'E') THEN

!        5.2   PRESSURES AT ETA LEVELS


!        5.2.1   PROVISIONAL COMPUTATION OF OUTPUT SURFACE PRESSURE

        DO JROF=KSTART,KPROF
          ZGEOP(JROF,1) = PFISO(JROF)
        ENDDO
        CALL PPZHLEV(KFPROMA,KSTART,KPROF,NFLEVG,1,ZGEOP,ZGEOPH,
     &   ZGEOPF,ILEV1,LLBELO,LLBELS,LLBLOW,LLBLES)
        ILOLEV=1
        ISLCT=1
        LLEXTR=.TRUE.
        LLEXTLI=.FALSE.
        CALL PPPS(KFPROMA,KSTART,KPROF,NFLEVG,1,ILOLEV,ILEV1,
     &   ISLCT,LLEXTLI,ZGEOP,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   LLEXTR,PFISI,ZGEOPH,ZGEOPF,ZPXP,ZPXPD,ZPRESH,ZPRESF,
     &   PTS0,ZPREHA(1,KFPLEV))

!        5.2.2   PRESSURES OF OUTPUT ETA SYSTEM

        DO JLEV=1,KFPLEV
          ZVC(JLEV)=PVALH(JLEV)*PVBH(JLEV-1)-PVALH(JLEV-1)*PVBH(JLEV)
          ZVDELB(JLEV)=PVBH(JLEV)-PVBH(JLEV-1)
        ENDDO
        CALL GPPREH(KFPROMA,KSTART,KPROF,KFPLEV,PVALH,PVBH,ZPREHA)
        CALL GPXYB(KFPROMA,KSTART,KPROF,KFPLEV,ZVDELB,ZVC,ZPREHA,
     &   ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
        CALL GPPREF(KFPROMA,KSTART,KPROF,KFPLEV,PVALH,PVBH,ZALPH,
     &   ZPREHA,ZPREFU)

!        5.2.3   SELECT EFFECTIVE OUTPUT UPPER AIR PRESSURES

        DO JLEV=1,KOPLEV
          DO JROF=KSTART,KPROF
            PRES(JROF,JLEV)=ZPREFU(JROF,KSLEV(JLEV))
            PRESH(JROF,JLEV,1)=ZPREHA(JROF,KSLEV(JLEV))
            PRESH(JROF,JLEV,0)=ZPREHA(JROF,KSLEV(JLEV)-1)
          ENDDO
        ENDDO

      ELSE
        CALL ABOR1 ('UNKNOWN CONFIGURATION')
      ENDIF
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE FPPS
