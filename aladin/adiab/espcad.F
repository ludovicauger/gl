      SUBROUTINE ESPCAD(CDCONF,KM)

!**** *ESPCAD* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN - ADJOINT

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ESPCAD(CDCONF,KM)

!        Explicit arguments :  KM: GLOBAL wavenumber m treated
!        -------------------- 
!                           CDCONF: configuration

!     Method.
!     -------

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!                   96-02-15 reordering of spectral arrys, multitasking change
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV    ,NFPASS   ,NFLSUR   ,LGPQ
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPSPD    ,SPSVD    ,SPSV     ,SPSP
      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD
      USE YOMCT0   , ONLY : LSLAG    ,LNHDYN
      USE YOMDYN   , ONLY : RCORDIT  ,TDT      ,BETADT   ,SITR     ,VESL
      USE YEMDYN   , ONLY : SIEHEL   ,RDIVORE  ,RDIDIVE  ,RDITE    ,
     &            RDIQE    ,RDIPDE   ,RDIVDE   ,RDISVE   ,RDISPE
      USE YEMLAP   , ONLY : NCPL4M   ,NCPLM    ,RLEPDIM  ,NESM0    ,NPME
      USE YEMMUL   , ONLY : NEWRMX
      USE YOMGEM   , ONLY : RSTRET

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



      IEWRT = NCPL4M(KM)


!*       0. Initialization of local arrays
!           --------------------------------


      ZSP   = 0.
      ZSDIV = 0.
      ZST   = 0.

!      -------------------------------------------------------------------



!*       3.    Horizontal diffusion
!              --------------------

      IF (CDCONF.EQ.'A') THEN

        DO JMR=1,IEWRT
          SPSP(NESM0(KM)+JMR-1)=SPSP(NESM0(KM)+JMR-1)
     &     /(1.+TDT*RDISPE(NPME(KM)+(JMR-1)/4))
        ENDDO



        DO JLEV=1,NFLEV
          DO JMR=1,IEWRT
            SPVOR(JLEV,NESM0(KM)+JMR-1)=
     &         SPVOR(JLEV,NESM0(KM)+JMR-1)
     &        /(1.+TDT*RDIVORE(JLEV,NPME(KM)+(JMR-1)/4))

            SPDIV(JLEV,NESM0(KM)+JMR-1)=
     &         SPDIV(JLEV,NESM0(KM)+JMR-1)
     &        /(1.+TDT*RDIDIVE(JLEV,NPME(KM)+(JMR-1)/4))

            SPSP(NESM0(KM)+JMR-1)= SPSP(NESM0(KM)+JMR-1)+
     &       RCORDIT(JLEV)*SPT(JLEV,NESM0(KM)+JMR-1)*TDT
     &       *RDITE(JLEV,NPME(KM)+(JMR-1)/4)
     &       /(1.+TDT*RDITE(JLEV,NPME(KM)+(JMR-1)/4))

            SPT(JLEV,NESM0(KM)+JMR-1)=
     &       SPT(JLEV,NESM0(KM)+JMR-1)
     &       /(1.+TDT*RDITE(JLEV,NPME(KM)+(JMR-1)/4))

            IF(.NOT.LGPQ) THEN
              SPQ  (JLEV,NESM0(KM)+JMR-1)=
     &         SPQ  (JLEV,NESM0(KM)+JMR-1)
     &         /(1.+TDT*RDIQE(JLEV,NPME(KM)+(JMR-1)/4))
            ENDIF
            IF(LNHDYN) THEN
              SPSPD(JLEV,NESM0(KM)+JMR-1)=
     &         SPSPD(JLEV,NESM0(KM)+JMR-1)
     &         /(1.+TDT*RDIPDE(JLEV,NPME(KM)+(JMR-1)/4))
              SPSVD(JLEV,NESM0(KM)+JMR-1)=
     &         SPSVD(JLEV,NESM0(KM)+JMR-1)
     &         /(1.+TDT*RDIVDE(JLEV,NPME(KM)+(JMR-1)/4))
            ENDIF
          ENDDO
        ENDDO

!*            3.1.1     SCALAR VARIABLES DIFFUSION

        DO JVAR=1,NFPASS
          DO JLEV=1,NFLEV
            DO JMR=1,IEWRT
              SPSV (JLEV,NESM0(KM)+JMR-1,JVAR)=
     &         SPSV  (JLEV,NESM0(KM)+JMR-1,JVAR)
     &         /(1.+TDT*RDISVE(JLEV,NPME(KM)+(JMR-1)/4))
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!     -------------------------------------------------------------------------------------------


!*           2.  Spectral "brake"
!                ----------------

!      TO BE ACTIVATED LATER AFTER UPDATE OF CPGAD, CPGTL, SCAN2HAD,
!           SCAN2HTL CONCERNING THE DEFINITION OF VMAX IN TL AND ADJOINT
!                   MODEL



!C      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'I') THEN

!C            IF (LFREIN) THEN
!C                DO 215 JLEV=1,NFLEV


!C                DO 215 JN=0,NCPLM(KM)-1


!C                ZCFLSV=ABS(TSTEP)*2.*RPI*SQRT((FLOAT(JN+2)
!C     w                  /(ELY))**2+(FLOAT(KM+2)
!C     w                             /(ELX))**2)
!C                ZCFL(JLEV)=ZCFLSV*VMAX(JLEV)
!C                ZFACFR= 1./(1.+RFREIN*MAX(0.,ZCFL(JLEV)-FLCCRI))
!C                INCOM=3
!C                IEWR=4*JN
!C                DO 212 IEW=IEWR,IEWR+INCOM
!C                SPVOR(JLEV,NESM0(KM)+IEW)=SPVOR(JLEV,NESM0(KM)+IEW)
!C     S                   *ZFACFR
!C                SPDIV(JLEV,NESM0(KM)+IEW)=SPDIV(JLEV,NESM0(KM)+IEW)
!C     S                   *ZFACFR
!C                SPSP(NESM0(KM)+IEW)=SPSP(NESM0(KM)+IEW)
!C     S          +RCORDIT(JLEV)*SPT(JLEV,NESM0(KM)+IEW)*
!C     S          RFREIN*MAX(0.,ZCFL(JLEV)-FLCCRI)*ZFACFR
!C                SPT  (JLEV,NESM0(KM)+IEW)=(SPT (JLEV,NESM0(KM)+IEW)
!C     S         +RCORDIT(JLEV)*SPSP(NESM0(KM)+IEW)*
!C    S          RFREIN*MAX(0.,ZCFL(JLEV)-FLCCRI)
!C     S                   *ZFACFR
!C                IF(.NOT.LGPQ) THEN
!C                   SPQ  (JLEV,NESM0(KM)+IEW)=SPQ  (JLEV,NESM0(KM)+IEW)
!C     S                   *ZFACFR
!C                ENDIF
!C 212            CONTINUE
!C 215            CONTINUE
!C         ENDIF
!C      ENDIF


!     -------------------------------------------------------------------------------------------



!*       1.    Semi-implicit spectral computations
!              ------------------------------------
      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'I'.OR.
     & CDCONF.EQ.'N' .OR. CDCONF.EQ.'Y') THEN



!*       1.3  Increment Temperature and surface pressure


        IF (LSLAG) THEN
          ZBDT=(1.+VESL)*0.5*TDT*BETADT
        ELSE
          ZBDT=0.5*TDT*BETADT
        ENDIF
        ZRRT =  1./(RD*SITR)
        ZCC  =  RCPD/RCVD
        ZBTCM=  ZBDT*ZBDT*RD*SITR*ZCC*RSTRET*RSTRET
        ZBTCMH= ZBTCM*RG*RG*ZRRT*ZRRT




        IF(LNHDYN) THEN
!cc               DO 132 JLEV=1,NFLEV
!cc               DO 132 JMR=1,IEWRT
!cc               SPT(JLEV,NESM0(KM)+JMR-1)=SPT(JLEV,NESM0(KM)+JMR-1)
!cc     w                  -ZBDT*ZST(JLEV,JMR)
!cc               SPSPD(JLEV,NESM0(KM)+JMR-1)=
!cc     w                   SPSPD(JLEV,NESM0(KM)+JMR-1)
!cc     w                  -ZBDT*ZSNHP(JLEV,JMR)
!cc 132           CONTINUE

!cc               DO 133 JMR=1,IEWRT
!cc               SPSP(NESM0(KM)+JMR-1)=SPSP(NESM0(KM)+JMR-1)
!cc     w                  -ZBDT*ZSP(JMR)
!cc 133           CONTINUE

        ELSE
          DO JMR=1,IEWRT
            ZSP(JMR)=ZSP(JMR)-ZBDT*SPSP(NESM0(KM)+JMR-1)*
     &       (RSTRET*RSTRET)
            SPSP(NESM0(KM)+JMR-1)=SPSP(NESM0(KM)+JMR-1)
          ENDDO
          DO JLEV=1,NFLEV
            DO JMR=1,IEWRT
              ZST(JLEV,JMR)=ZST(JLEV,JMR)-ZBDT*
     &         SPT(JLEV,NESM0(KM)+JMR-1)*(RSTRET*RSTRET)
              SPT(JLEV,NESM0(KM)+JMR-1)=SPT(JLEV,NESM0(KM)+JMR-1)
            ENDDO
          ENDDO
        ENDIF



!*       1.2  Solve Helmholtz equation




        IF(LNHDYN) THEN
!cc               DO 123 JMR=1,IEWRT
!cc               ZSP(JMR)  =0.
!cc 123           CONTINUE
!cc               CALL SIGAM(1,NFLSUR,ZWORK,
!cc     w         SPSVD(1,NESM0(KM)),ZSP,IEWRT)

!cc               DO 124 JLEV=1,NFLEV
!cc               DO 124 JMR=1,IEWRT
!cc               ZSRHS(JLEV,JMR)=(SPSVD(JLEV,NESM0(KM)+JMR-1)*RD*ZCC
!cc     w                   -ZWORK(JLEV,JMR))*SITR*ZBDT*ZBDT*
!cc     w                    RLEPDIM(NPME(KM)+(JMR-1)/4)+ZR1D(JLEV,JMR)
!cc 124           CONTINUE

!cc               DO 125 JLEV = 1,NFLEV
!cc               DO 125 JMR=1,IEWRT

!cc               SPDIV(JLEV,NESM0(KM)+JMR-1) = ZSRHS(JLEV,JMR) /
!cc     w                      (1.- ZBTCM*RLEPDIM(NPME(KM)+(JMR-1)/4))

!cc 125           CONTINUE

!cc               DO 126 JLEV=1,NFLEV
!cc               DO 126 JMR=1,IEWRT
!cc               ZWORK(JLEV,JMR) = SPDIV(JLEV,NESM0(KM)+JMR-1) *
!cc     w                           RSTRET*RSTRET
!cc 126           CONTINUE

!cc               CALL SIPTP(1,NFLSUR,ZWORK,
!cc     w         SPSVD(1,NESM0(KM)),ZSNHP,ZST,ZSP,IEWRT)

        ELSE

          CALL SITNUAD(1,NFLSUR,SPDIV(1,NESM0(KM)),
     &     ZST,ZSP,IEWRT)

        ENDIF


        DO JN=0,NCPLM(KM)-1


          INBMATP=2*MIN(1,KM)+2
          IEWR=4*JN
          IEVWR=1+4*JN

          IF(LNHDYN) THEN
!cc               CALL MXMAOP(SIEHEL(1,1,NPME(KM)+JN),1,NFLEV,
!cc     w         ZSRHS(1,IEVWR),1,NFLSUR,SPSVD(1,NESM0(KM)+IEWR),1,
!cc     w         NFLSUR,NFLEV,NFLEV,INBMATP)
          ELSE
            CALL MXMAOP(SIEHEL(1,1,NPME(KM)+JN),NFLEV,1,
     &       SPDIV(1,NESM0(KM)+IEWR),1,NFLSUR,ZSDIV(1,IEVWR),1,NFLSUR,
     &       NFLEV,NFLEV,INBMATP)
          ENDIF

        ENDDO





!*      1.1  Computes right-hand side of Helmholtz equation



        IF(LNHDYN) THEN
!cc               DO 113 JLEV=1,NFLEV
!cc               DO 113 JMR=1,IEWRT
!cc               ZR2D (JLEV,JMR)=SPSVD(JLEV,NESM0(KM)+JMR-1)
!cc     w                        -ZBDT*ZSVED(JLEV,JMR)
!cc               ZR1D (JLEV,JMR)=ZSDIV(JLEV,JMR)
!cc 113           CONTINUE
!cc               CALL SEVE (1,NFLSUR,ZR1D,ZSRHS,IEWRT)
!cc               CALL SITNU(1,NFLSUR,ZR1D,ZST,ZSP,IEWRT)
!cc               CALL SEVE (1,NFLSUR,ZST,ZWORK,IEWRT)
!cc               DO 114 JLEV=1,NFLEV
!cc               DO 114 JMR=1,IEWRT
!cc               ZWORK(JLEV,JMR)=ZWORK(JLEV,JMR)*RCVD*ZRRT
!cc               ZSVED(JLEV,JMR)=ZR2D(JLEV,JMR)-ZBTCM*ZR2D(JLEV,JMR) *
!cc     w                         RLEPDIM(NPME(KM)+(JMR-1)/4)
!cc 114           CONTINUE
!cc               DO 115 JLEV=1,NFLEV
!cc               DO 115 JMR=1,IEWRT
!cc               ZSRHS(JLEV,JMR)=ZBTCMH*(ZSRHS(JLEV,JMR)-ZWORK(JLEV,JMR))
!cc     w                        +ZSVED(JLEV,JMR)
!cc 115           CONTINUE
        ENDIF


        DO JLEV=1,NFLEV
          DO JMR=1,IEWRT
            SPDIV(JLEV,NESM0(KM)+JMR-1)=ZSDIV(JLEV,JMR)
            ZSDIV(JLEV,JMR)=-ZBDT*RLEPDIM(NPME(KM)+(JMR-1)/4)
     &                     *ZSDIV(JLEV,JMR)
          ENDDO
        ENDDO
!C
        IF(LNHDYN) THEN
!cc               CALL SIDD(1,NFLSUR,ZSDIV,ZSVED,SPSPD(1,NESM0(KM)),
!cc     w         SPT(1,NESM0(KM)),SPSP(NESM0(KM)),IEWRT)
        ELSE
          CALL SIGAMAD(1,NFLSUR,ZSDIV,
     &     SPT(1,NESM0(KM)),SPSP(NESM0(KM)),IEWRT)
        ENDIF

!C
!C
      ENDIF
!C
!C
!C
!C

      RETURN
      END SUBROUTINE ESPCAD
