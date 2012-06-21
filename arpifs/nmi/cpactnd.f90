      SUBROUTINE CPACTND(KSTART,KPROF,PUT1,PVT1,PTT1,PQT1,PLT1,PIT1,
     &                   PUT9,PVT9,PTT9,PQT9,PLT9,PIT9,
     &                   PRES,PSDIVD,PSDIVA,LDTEND)


      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMCST   , ONLY : RD
      USE YOMDYN   , ONLY : NLOSP    ,TDT
      USE YOMPHY   , ONLY : NDPSFI
      USE YOMCT0   , ONLY : LSPRT
      USE YOMCT3   , ONLY : NSTEP
      USE YOMTEND  , ONLY : GTENDU   ,GTENDV   ,GTENDT   ,GTNDPS   ,
     &            NTNDPNT
      USE YOMNMIA  , ONLY : NACUMTS

#ifdef DOC

!**** *CPACTND*  - ACCUMULATION OF DIABATIC TENDENCIES.

!     Purpose.
!     --------

!        Computation of diabatic tendencies :
!           - tendencies for U and V if LDZERO=.FALSE.
!           - tendency for T [or (RT)/Rd]
!           - delta-m terms for Ps

!**   Interface.
!     ----------
!        *CALL* *CPACTND0(..)

!        Explicit arguments :
!        --------------------
!      Input :
!        KSTART    : start adress in buffer
!        KPROF     : end adress in buffer
! appel par CPG
!        PUT1      : U at time t-dt after calls to physics
!        PVT1      : V at time t-dt after calls to physics
!        PTT1      : T at time t-dt after calls to physics
!        PQT1      : Q at time t-dt after calls to physics
!        PLT1      : L at time t-dt after calls to physics
!        PIT1      : I at time t-dt after calls to physics
!        PUT9      : U at time t-dt before calls to physics
!        PVT9      : V at time t-dt before calls to physics
!        PTT9      : T at time t-dt before calls to physics
!        PQT9      : Q at time t-dt before calls to physics
!        PLT9      : L at time t-dt before calls to physics
!        PIT9      : I at time t-dt before calls to physics
! appel par CPGLAG
!        PUT1      : U at time t+dt after calls to physics
!        PVT1      : V at time t+dt after calls to physics
!        PTT1      : T at time t+dt after calls to physics
!        PQT1      : Q at time t+dt after calls to physics
!        PLT1      : L at time t+dt after calls to physics
!        PIT1      : I at time t+dt after calls to physics
!        PUT9      : U at time t+dt before calls to physics
!        PVT9      : V at time t+dt before calls to physics
!        PTT9      : T at time t+dt before calls to physics
!        PQT9      : Q at time t+dt before calls to physics
!        PLT9      : L at time t+dt before calls to physics
!        PIT9      : I at time t+dt before calls to physics
! appel par CPG
!        PSDIVD    : sum of divergence + rain term
!        PSDIVA    : sum of divergence
! appel par CPGLAG (NDPSFI=0 in this case)
!        PSDIVD    : anything
!        PSDIVA    : anything
!        PRES      : half-level pressure
!      Input :
!        LDTEND    : if .TRUE., tendencies for U and V are taken from CPTEND,
!                               delta-m tendency for Ps can computed
!                    if .FALSE., tendencies for U and V have to be computed,
!                               no delta-m tendency for Ps
!                    corresponds to LEZERO (ECMWF physics)

!        Implicit arguments :
!        --------------------
!        NDPSFI in YOMPHY ( delta-m or not )
!      Input / Output :
!        GTENDU    : diabatic tendency for u
!        GTENDV    : diabatic tendency for v
!      Output :
!        GTENDT    : diabatic tendency for T [or (RT)/Rd]
!        GTNDPS    : diabatic tendency for ps

!     Method.
!     -------
!        see CPDYN

!     Externals.
!     ----------
!     Reference.
!     ----------

!     Author.
!     -------
!        L. Isaksen *ECMWF*

!     Modifications.
!     --------------
!      Original   : 95-02-15  Based on cpactnd{0,1,2}
!      L. Isaksen : 96-02-20  NFLEV --> NFLEVG, F90-style
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.

      REAL PUT1(NPROMA,NFLEVG), PUT9(NPROMA,NFLEVG), PVT1(NPROMA,NFLEVG)
      REAL PVT9(NPROMA,NFLEVG), PTT1(NPROMA,NFLEVG), PTT9(NPROMA,NFLEVG)
      REAL PQT1(NPROMA,NFLEVG), PQT9(NPROMA,NFLEVG), PLT1(NPROMA,NFLEVG)
      REAL PLT9(NPROMA,NFLEVG), PIT1(NPROMA,NFLEVG), PIT9(NPROMA,NFLEVG)
      REAL PRES(NPROMA,0:NFLEVG)
      REAL PSDIVA(NPROMA,0:NFLEVG), PSDIVD(NPROMA,0:NFLEVG)

      REAL ZR9(NPROMA,NFLEVG), ZR1(NPROMA,NFLEVG)
      REAL ZDUM1(NPROMA,NFLEVG), ZDUM2(NPROMA,NFLEVG)

!*       1.   INITIALIZE TENDENDIES

      IF (NSTEP.EQ.NACUMTS-1) THEN
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            GTENDT(JROF+NTNDPNT,JLEV)=0.
            GTENDU(JROF+NTNDPNT,JLEV)=0.
            GTENDV(JROF+NTNDPNT,JLEV)=0.
          ENDDO
        ENDDO
        DO JROF=KSTART,KPROF
          GTNDPS(JROF+NTNDPNT)=0.
        ENDDO
      ENDIF

      IF (NSTEP.GE.NACUMTS) THEN

        ZDT = 1./TDT

!*       2.    COMPUTE TENDENCIES FOR T AND PS

        IF (LSPRT) THEN
          CALL GPRCP(NPROMA,KSTART,KPROF,NFLEVG,PQT9,PIT9,PLT9,
     &        ZDUM1,ZR9,ZDUM2)
          CALL GPRCP(NPROMA,KSTART,KPROF,NFLEVG,PQT1,PIT1,PLT1,
     &        ZDUM1,ZR1,ZDUM2)
          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              GTENDT(JROF+NTNDPNT,JLEV)=GTENDT(JROF+NTNDPNT,JLEV) +
     &            (ZR1(JROF,JLEV)*PTT1(JROF,JLEV)-
     &            ZR9(JROF,JLEV)*PTT9(JROF,JLEV))*ZDT/RD
            ENDDO
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              GTENDT(JROF+NTNDPNT,JLEV)=GTENDT(JROF+NTNDPNT,JLEV) +
     &            (PTT1(JROF,JLEV)-PTT9(JROF,JLEV))*ZDT
            ENDDO
          ENDDO
        ENDIF

!*       3.    DELTA-M TERMS

        IF (NDPSFI.EQ.1 .AND. LDTEND) THEN
          DO JROF=KSTART,KPROF
            IF (NLOSP.EQ.0) THEN
              ZFLAG= 1./PRES(JROF,NFLEVG)
            ELSEIF (NLOSP.EQ.1) THEN
              ZFLAG= 1.
            ELSE
              ZFLAG= 0.
            ENDIF
            GTNDPS(JROF+NTNDPNT)=GTNDPS(JROF+NTNDPNT) +
     &          (PSDIVA(JROF,NFLEVG)-PSDIVD(JROF,NFLEVG))*ZFLAG
          ENDDO
        ENDIF

!*       4.    COMPUTE TENDENCIES FOR U AND V IF NEEDED

        IF (.NOT.LDTEND) THEN
          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              GTENDU(JROF+NTNDPNT,JLEV)=GTENDU(JROF+NTNDPNT,JLEV) +
     &            (PUT1(JROF,JLEV)-PUT9(JROF,JLEV)) * ZDT
              GTENDV(JROF+NTNDPNT,JLEV)=GTENDV(JROF+NTNDPNT,JLEV) +
     &            (PVT1(JROF,JLEV)-PVT9(JROF,JLEV)) * ZDT
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPACTND
