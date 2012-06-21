      SUBROUTINE ESPCSM(CDCONF,KM)

!**** *SPCE* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ESPCSM(CDCONF,KM)

!        Explicit arguments :  KM : GLOBAL wavenumber m treated
!        --------------------  CDCONF : Configuration of work


!     Method.
!     -------

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Sylvie Malardel

!     Modifications.
!     --------------
!        Original : 92-03
!        Modified DEC 1992 by K. YESSAD: decentering factor in semi-lag scheme.
!                   95-02-27: Radmila Bubnova - nonhydrostatic dynamics
!                   96-02-01: Andras Horanyi - reordering of spectral arrays
!                                                  new multitasking
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV    ,NFPASS   ,NFLSUR   ,LGPQ
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPSPD    ,SPSVD    ,SPSV     ,SPSP
      USE YOMCST   , ONLY : RPI      ,RG       ,RD       ,RCPD     ,RCVD
      USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
      USE YOMDYN   , ONLY : RCORDIT  ,TSTEP    ,TDT      ,BETADT   ,
     &            SITR     ,VESL     ,FLCCRI   ,RFREIN   ,XIDT     ,
     &            LFREIN
      USE YOMVX    , ONLY : VMAX
      USE YEMDYN   , ONLY : SIEHEL   ,RDIVORE  ,RDIDIVE  ,RDITE    ,
     &            RDIQE    ,RDIPDE   ,RDIVDE   ,RDISVE   ,RDISPE
      USE YEMLAP   , ONLY : NCPL4M   ,NCPLM    ,RLEPDIM  ,NESM0    ,NPME
      USE YEMMUL   , ONLY : NEWRMX
      USE YOMGEM   , ONLY : RSTRET
      USE YEMGEO   , ONLY : ELX      ,ELY
      USE YOMCT3   , ONLY : NSTEP

      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF
      REAL ZSDIV(NFLSUR,NEWRMX)
      REAL ZST(NFLSUR,NEWRMX)
      REAL ZSP(NEWRMX)

      REAL ZSVED(NFLSUR,NEWRMX),  ZR1D (NFLSUR,NEWRMX)
      REAL ZSNHP(NFLSUR,NEWRMX),  ZR2D (NFLSUR,NEWRMX)
      REAL ZSRHS(NFLSUR,NEWRMX),  ZWORK(NFLSUR,NEWRMX)


!     ZCFL   : CFL CRITERION
!     ZCFLSV : CFL CRITERION DEVIDED BY (MAX WIND*MAP FACTOR)
      REAL ZCFL(NFLEV)


!*       1.    Semi-implicit spectral computations
!              ------------------------------------

      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'I' .OR.
     &    CDCONF.EQ.'N' .OR. CDCONF.EQ.'Y') THEN

        IEWRT=NCPL4M(KM)

!*      1.1  Computes right-hand side of Helmholtz equation

        IF (LSLAG) THEN
          IF (LTWOTL) THEN
            ZBDT=(1.+VESL)*0.5*TDT*(1.0+XIDT)
          ELSE
            ZBDT=(1.+VESL)*0.5*TDT*BETADT
          ENDIF
        ELSE
          ZBDT=0.5*TDT*BETADT
        ENDIF
        ZRRT =  1./(RD*SITR)
        ZCC  =  RCPD/RCVD
        ZBTCM=  ZBDT*ZBDT*RD*SITR*ZCC*RSTRET*RSTRET
        ZBTCMH= ZBTCM*RG*RG*ZRRT*ZRRT

        IF(LNHDYN) THEN
          CALL SIDD(1,NFLSUR,ZSDIV,ZSVED,SPSPD(1,NESM0(KM)),
     &     SPT(1,NESM0(KM)),SPSP(NESM0(KM)),IEWRT)
        ELSE
          CALL SIGAM(1,NFLSUR,ZSDIV,
     &     SPT(1,NESM0(KM)),SPSP(NESM0(KM)),IEWRT)
        ENDIF

        DO JLEV=1,NFLEV
#ifdef SX4
*vdir nodep
#endif
          DO JMR=1,IEWRT
            IN=NPME(KM)+(JMR-1)/4
            ZSDIV(JLEV,JMR)=SPDIV(JLEV,NESM0(KM)+JMR-1)
     &                     -ZBDT*RLEPDIM(IN)
     &                     *ZSDIV(JLEV,JMR)
          ENDDO
        ENDDO

        IF(LNHDYN) THEN
          DO JLEV=1,NFLEV
#ifdef SX4
*vdir nodep
#endif
            DO JMR=1,IEWRT
              ZR2D (JLEV,JMR)=SPSVD(JLEV,NESM0(KM)+JMR-1)
     &         -ZBDT*ZSVED(JLEV,JMR)
              ZR1D (JLEV,JMR)=ZSDIV(JLEV,JMR)
            ENDDO
          ENDDO
          CALL SEVE (1,NFLSUR,ZR1D,ZSRHS,IEWRT)
          CALL SITNU(1,NFLSUR,ZR1D,ZST,ZSP,IEWRT)
          CALL SEVE (1,NFLSUR,ZST,ZWORK,IEWRT)
          DO JLEV=1,NFLEV
#ifdef SX4
*vdir nodep
#endif
            DO JMR=1,IEWRT
              IN=NPME(KM)+(JMR-1)/4
              ZWORK(JLEV,JMR)=ZWORK(JLEV,JMR)*RCVD*ZRRT
              ZSVED(JLEV,JMR)=ZR2D(JLEV,JMR)-ZBTCM*ZR2D(JLEV,JMR) *
     &         RLEPDIM(IN)
            ENDDO
          ENDDO
          DO JLEV=1,NFLEV
#ifdef SX4
*vdir nodep
#endif
            DO JMR=1,IEWRT
              ZSRHS(JLEV,JMR)=ZBTCMH*(ZSRHS(JLEV,JMR)-ZWORK(JLEV,JMR))
     &         +ZSVED(JLEV,JMR)
            ENDDO
          ENDDO
        ENDIF

!*       1.2  Solve Helmholtz equation


        DO JN=0,NCPLM(KM)-1


          INBMATP=2*MIN(1,KM)+2
          IEWR=4*JN
          IEVWR=1+4*JN

          IF(LNHDYN) THEN
            CALL MXMAOP(SIEHEL(1,1,NPME(KM)+JN),1,NFLEV,
     &       ZSRHS(1,IEVWR),1,NFLSUR,SPSVD(1,NESM0(KM)+IEWR),1,
     &       NFLSUR,NFLEV,NFLEV,INBMATP)
          ELSE
            CALL MXMAOP(SIEHEL(1,1,NPME(KM)+JN),1,NFLEV,
     &       ZSDIV(1,IEVWR),1,NFLSUR,SPDIV(1,NESM0(KM)+IEWR),1,NFLSUR,
     &       NFLEV,NFLEV,INBMATP)
          ENDIF

        ENDDO

        IF(LNHDYN) THEN
          DO JMR=1,IEWRT
            ZSP(JMR)  =0.
          ENDDO
          CALL SIGAM(1,NFLSUR,ZWORK,
     &     SPSVD(1,NESM0(KM)),ZSP,IEWRT)

          DO JLEV=1,NFLEV
#ifdef SX4
*vdir nodep
#endif
            DO JMR=1,IEWRT
              IN=NPME(KM)+(JMR-1)/4
              ZSRHS(JLEV,JMR)=(SPSVD(JLEV,NESM0(KM)+JMR-1)*RD*ZCC
     &         -ZWORK(JLEV,JMR))*SITR*ZBDT*ZBDT*
     &         RLEPDIM(IN)+ZR1D(JLEV,JMR)
            ENDDO
          ENDDO

          DO JLEV = 1,NFLEV
#ifdef SX4
*vdir nodep
#endif
            DO JMR=1,IEWRT
              IN=NPME(KM)+(JMR-1)/4

              SPDIV(JLEV,NESM0(KM)+JMR-1) = ZSRHS(JLEV,JMR) /
     &         (1.- ZBTCM*RLEPDIM(IN))

            ENDDO
          ENDDO

          DO JLEV=1,NFLEV
#ifdef SX4
*vdir nodep
#endif
            DO JMR=1,IEWRT
              ZWORK(JLEV,JMR) = SPDIV(JLEV,NESM0(KM)+JMR-1) *
     &         RSTRET*RSTRET
            ENDDO
          ENDDO

          CALL SIPTP(1,NFLSUR,ZWORK,
     &     SPSVD(1,NESM0(KM)),ZSNHP,ZST,ZSP,IEWRT)
!JFE w         SPSVD(1,NESM0(KM1)),ZSNHP,ZST,ZSP,IEWRT)

        ELSE

          CALL SITNU(1,NFLSUR,SPDIV(1,NESM0(KM)),
     &     ZST,ZSP,IEWRT)

        ENDIF

!*       1.3  Increment Temperature and surface pressure

        IF(LNHDYN) THEN
          DO JLEV=1,NFLEV
#ifdef SX4
*vdir nodep
#endif
            DO JMR=1,IEWRT
              SPT(JLEV,NESM0(KM)+JMR-1)=SPT(JLEV,NESM0(KM)+JMR-1)
     &         -ZBDT*ZST(JLEV,JMR)
              SPSPD(JLEV,NESM0(KM)+JMR-1)=
     &         SPSPD(JLEV,NESM0(KM)+JMR-1)
     &         -ZBDT*ZSNHP(JLEV,JMR)
            ENDDO
          ENDDO

#ifdef SX4
*vdir nodep
#endif
          DO JMR=1,IEWRT
            SPSP(NESM0(KM)+JMR-1)=SPSP(NESM0(KM)+JMR-1)
     &       -ZBDT*ZSP(JMR)
          ENDDO

        ELSE
          DO JLEV=1,NFLEV
#ifdef VPP
!ocl novrec,noalias
#endif
#ifdef SX4
*vdir nodep
#endif
            DO JMR=1,IEWRT
              SPT(JLEV,NESM0(KM)+JMR-1)=SPT(JLEV,NESM0(KM)+JMR-1)
     &         -ZBDT*ZST(JLEV,JMR)*(RSTRET*RSTRET)
            ENDDO
          ENDDO
#ifdef SX4
*vdir nodep
#endif
          DO JMR=1,IEWRT
            SPSP(NESM0(KM)+JMR-1)=SPSP(NESM0(KM)+JMR-1)
     &       -ZBDT*ZSP(JMR)*(RSTRET*RSTRET)
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*           2.  Spectral "brake"

!                ----------------

      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'I') THEN

        IF (LFREIN) THEN
          DO JLEV=1,NFLEV
            DO JN=0,NCPLM(KM)-1
              ZCFLSV=ABS(TSTEP)*2.*RPI
     &         *SQRT((REAL(JN+2)/ELY)**2+(REAL(KM+2)/ELX)**2)
              ZCFL(JLEV)=ZCFLSV*VMAX(JLEV)
              ZFACFR= 1./(1.+RFREIN*MAX(0.,ZCFL(JLEV)-FLCCRI))
              INCOM=3
              IEWR=4*JN
              DO IEW=IEWR,IEWR+INCOM
                SPVOR(JLEV,NESM0(KM)+IEW)=SPVOR(JLEV,NESM0(KM)+IEW)
     &                   *ZFACFR
                SPDIV(JLEV,NESM0(KM)+IEW)=SPDIV(JLEV,NESM0(KM)+IEW)
     &                   *ZFACFR
                SPT  (JLEV,NESM0(KM)+IEW)=(SPT (JLEV,NESM0(KM)+IEW)
     &         +RCORDIT(JLEV)*SPSP(NESM0(KM)+IEW)*
     &          RFREIN*MAX(0.,ZCFL(JLEV)-FLCCRI))
     &                   *ZFACFR
                IF(.NOT.LGPQ) THEN
                  SPQ  (JLEV,NESM0(KM)+IEW)=SPQ  (JLEV,NESM0(KM)+IEW)
     &                   *ZFACFR
                ENDIF
              ENDDO
            ENDDO
          ENDDO
        ENDIF
      ENDIF


!*       3.    Horizontal diffusion
!              --------------------

      IF (CDCONF.EQ.'A') THEN

        ZDT=ABS(TDT)
        DO JLEV=1,NFLEV
#ifdef VPP
!ocl novrec,noalias
#endif
#ifdef SX4
*vdir nodep
#endif
          DO JMR=1,IEWRT

            SPVOR(JLEV,NESM0(KM)+JMR-1)=SPVOR(JLEV,NESM0(KM)+JMR-1)
     &        /(1.+ZDT*RDIVORE(JLEV,NPME(KM)+(JMR-1)/4))

            SPDIV(JLEV,NESM0(KM)+JMR-1)=SPDIV(JLEV,NESM0(KM)+JMR-1)
     &        /(1.+ZDT*RDIDIVE(JLEV,NPME(KM)+(JMR-1)/4))

            SPT(JLEV,NESM0(KM)+JMR-1)=(SPT(JLEV,NESM0(KM)+JMR-1)
     &        +RCORDIT(JLEV)*SPSP(NESM0(KM)+JMR-1)
     &        *ZDT*RDITE(JLEV,NPME(KM)+(JMR-1)/4))
     &        /(1.+ZDT*RDITE(JLEV,NPME(KM)+(JMR-1)/4))

            IF(.NOT.LGPQ) THEN
              SPQ  (JLEV,NESM0(KM)+JMR-1)=SPQ  (JLEV,NESM0(KM)+JMR-1)
     &         /(1.+ZDT*RDIQE(JLEV,NPME(KM)+(JMR-1)/4))
            ENDIF

            IF(LNHDYN) THEN
              SPSPD(JLEV,NESM0(KM)+JMR-1)=SPSPD(JLEV,NESM0(KM)+JMR-1)
     &         /(1.+ZDT*RDIPDE(JLEV,NPME(KM)+(JMR-1)/4))
              SPSVD(JLEV,NESM0(KM)+JMR-1)=SPSVD(JLEV,NESM0(KM)+JMR-1)
     &         /(1.+ZDT*RDIVDE(JLEV,NPME(KM)+(JMR-1)/4))
            ENDIF

          ENDDO
        ENDDO

#ifdef VPP
!ocl novrec,noalias
#endif
#ifdef SX4
*vdir nodep
#endif
        DO JMR=1,IEWRT
          SPSP(NESM0(KM)+JMR-1)=SPSP(NESM0(KM)+JMR-1)
     &     /(1.+ZDT*RDISPE(NPME(KM)+(JMR-1)/4))
        ENDDO


!*            3.1.1     SCALAR VARIABLES DIFFUSION

        DO JVAR=1,NFPASS
          DO JLEV=1,NFLEV
#ifdef SX4
*vdir nodep
#endif
            DO JMR=1,IEWRT
              SPSV (JLEV,NESM0(KM)+JMR-1,JVAR)=
     &         SPSV (JLEV,NESM0(KM)+JMR-1,JVAR)
     &         /(1.+ZDT*RDISVE(JLEV,NPME(KM)+(JMR-1)/4))
            ENDDO
          ENDDO
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE ESPCSM
