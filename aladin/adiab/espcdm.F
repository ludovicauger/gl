      SUBROUTINE ESPCDM(CDCONF,PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,
     &                  PSPSVG,PSPSPDG,PSPSVDG,KSPCOL)

!**** *ESPCDM* - SPECTRAL SPACE COMPUTATIONS FOR DISTRIBUTED MEMORY
!                FOR ALADIN

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ESPCDM(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KSPCOL - number of columns


!     Method.
!     -------

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Samir Issara

!     Modifications.
!     --------------
!        Original : 96-05
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses

!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NSPEC2V
      USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NSPEC2   ,NUMP     ,LGPQ
      USE YOMCST   , ONLY : RPI      ,RG       ,RD       ,RCPD     ,RCVD
      USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
      USE YOMDYN   , ONLY : RCORDIT  ,TSTEP    ,TDT      ,BETADT   ,
     &            SITR     ,VESL     ,FLCCRI   ,RFREIN   ,XIDT     ,
     &            LFREIN
      USE YOMVX    , ONLY : VMAX
      USE YEMDYN   , ONLY : SIEHEL   ,RDIVORE  ,RDIDIVE  ,RDITE    ,
     &            RDIQE    ,RDIPDE   ,RDIVDE   ,RDISVE   ,RDISPE
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPLM    ,RLEPDIM  ,NESM0    ,NPME
      USE YOMGEM   , ONLY : RSTRET
      USE YEMGEO   , ONLY : ELX      ,ELY
      USE YOMCT3   , ONLY : NSTEP

      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF

      REAL  PSPVORG (NFLEVG,NSPEC2V), PSPDIVG (NFLEVG,NSPEC2V)
      REAL  PSPTG (NFLEVG,NSPEC2V), PSPQG (NFLEVG,NSPEC2V)
      REAL  PSPSVG(NFLEVG,NSPEC2V,NFPASS), PSPSPG (NSPEC2V)

      REAL  PSPSPDG(NFLEVG,NSPEC2V), PSPSVDG(NFLEVG,NSPEC2V)

      REAL ZSDIV(NFLEVG,NSPEC2)
      REAL ZST(NFLEVG,NSPEC2V)
      REAL ZSP(NSPEC2V)

      REAL ZSVED(NFLEVG,NSPEC2V),  ZR1D (NFLEVG,NSPEC2V)
      REAL ZSNHP(NFLEVG,NSPEC2V),  ZR2D (NFLEVG,NSPEC2V)
      REAL ZSRHS(NFLEVG,NSPEC2V),  ZWORK(NFLEVG,NSPEC2V)


!     ZCFL   : CFL CRITERION
!     ZCFLSV : CFL CRITERION DEVIDED BY (MAX WIND*MAP FACTOR)
      REAL ZCFL(NFLEVG)

      INTEGER IESM0(1:NUMP+1)


! The use of nvalue must match the definition in sulap.F

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        IESM0(JMLOC)=NESM0(IM)
      ENDDO
      IESM0(NUMP+1)=KSPCOL+1


!*       1.    Semi-implicit spectral computations
!              ------------------------------------
      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'I'.OR.
     & CDCONF.EQ.'N' .OR. CDCONF.EQ.'Y') THEN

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
          CALL SIDD(1,NFLEVG,ZSDIV,ZSVED,PSPSPDG(1,1),
     &     PSPTG(1,1),PSPSPG(1),KSPCOL)
        ELSE
          CALL SIGAM(1,NFLEVG,ZSDIV(1,1),PSPTG(1,1),
     &     PSPSPG(1),KSPCOL)
        ENDIF

        DO JLEV=1,NFLEVG
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            IROF=0
            DO JSP=IESM0(JMLOC),IESM0(JMLOC+1)-1
              IROF=IROF+1
              IN=NPME(IM)+(IROF-1)/4
              ZSDIV(JLEV,JSP)=PSPDIVG(JLEV,JSP)
     &         -ZBDT*RLEPDIM(IN)
     &         *ZSDIV(JLEV,JSP)
            ENDDO
          ENDDO
        ENDDO

        IF(LNHDYN) THEN
          DO JLEV=1,NFLEVG
            DO JSP=1,KSPCOL
              ZR2D (JLEV,JSP)=PSPSVDG(JLEV,JSP)
     &         -ZBDT*ZSVED(JLEV,JSP)
              ZR1D (JLEV,JSP)=ZSDIV(JLEV,JSP)
            ENDDO
          ENDDO
          CALL SEVE (1,NFLEVG,ZR1D(1,1),ZSRHS(1,1),KSPCOL)
          CALL SITNU(1,NFLEVG,ZR1D(1,1),ZST(1,1),ZSP(1),KSPCOL)
          CALL SEVE (1,NFLEVG,ZST(1,1),ZWORK(1,1),KSPCOL)
          DO JLEV=1,NFLEVG
            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              IROF=0
              DO JSP=IESM0(JMLOC),IESM0(JMLOC+1)-1
                IROF=IROF+1
                IN=NPME(IM)+(IROF-1)/4
                ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)*RCVD*ZRRT
                ZSVED(JLEV,JSP)=ZR2D(JLEV,JSP)-ZBTCM
     &           *ZR2D(JLEV,JSP)*RLEPDIM(IN)
              ENDDO
            ENDDO
          ENDDO
          DO JLEV=1,NFLEVG
            DO JSP=1,KSPCOL
              ZSRHS(JLEV,JSP)=ZBTCMH*(ZSRHS(JLEV,JSP)-
     &         ZWORK(JLEV,JSP))+ZSVED(JLEV,JSP)
            ENDDO
          ENDDO
        ENDIF

!*       1.2  Solve Helmholtz equation

!        Current space --> vertical eigenmodes space.   


        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          IROF=0
          DO JSP=IESM0(JMLOC),IESM0(JMLOC+1)-1,4
            IROF=IROF+1
            IN=NPME(IM)+(IROF-1)
            INBMATP=2*MIN(1,IM)+2
            IF(LNHDYN) THEN
              CALL MXMAOP(SIEHEL(1,1,IN),1,NFLEVG,ZSRHS(1,JSP),1,
     &         NFLEVG,PSPSVDG(1,JSP),1,NFLEVG,NFLEVG,
     &         NFLEVG,INBMATP)
            ELSE
              CALL MXMAOP(SIEHEL(1,1,IN),1,NFLEVG,ZSDIV(1,JSP),1,
     &         NFLEVG,PSPDIVG(1,JSP),1,NFLEVG,NFLEVG,
     &         NFLEVG,INBMATP)
            ENDIF
          ENDDO
        ENDDO

        IF(LNHDYN) THEN
          DO JSP=1,KSPCOL
            ZSP(JSP) = 0.
          ENDDO
          CALL SIGAM(1,NFLEVG,ZWORK(1,1),PSPSVDG(1,1),
     &     ZSP(1),KSPCOL)

          DO JLEV=1,NFLEVG
            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              IROF=0
              DO JSP=IESM0(JMLOC),IESM0(JMLOC+1)-1
                IROF=IROF+1
                IN=NPME(IM)+(IROF-1)/4
                ZSRHS(JLEV,JSP)=(PSPSVDG(JLEV,JSP)*RD*ZCC
     &           -ZWORK(JLEV,JSP))*SITR*ZBDT*ZBDT*
     &           RLEPDIM(IN)+ZR1D(JLEV,JSP)
              ENDDO
            ENDDO
          ENDDO

          DO JLEV=1,NFLEVG
            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              IROF=0
              DO JSP=IESM0(JMLOC),IESM0(JMLOC+1)-1
                IROF=IROF+1
                IN=NPME(IM)+(IROF-1)/4
                PSPDIVG(JLEV,JSP)=ZSRHS(JLEV,JSP) /
     &           (1.- ZBTCM*RLEPDIM(IN))
              ENDDO
            ENDDO
          ENDDO

          DO JLEV=1,NFLEVG
            DO JSP=1,KSPCOL
              ZWORK(JLEV,JSP)=PSPDIVG(JLEV,JSP)*
     &         RSTRET*RSTRET
            ENDDO
          ENDDO

          CALL SIPTP(1,NFLEVG,ZWORK(1,1),PSPSVDG(1,1),
     &     ZSNHP(1,1),ZST(1,1),ZSP(1),KSPCOL)

        ELSE

          CALL SITNU(1,NFLEVG,PSPDIVG(1,1),ZST(1,1),
     &     ZSP(1),KSPCOL)
        ENDIF

!*       1.3  Increment Temperature and surface pressure

        IF(LNHDYN) THEN
          DO JLEV=1,NFLEVG
            DO JSP=1,KSPCOL
              PSPTG (JLEV,JSP) =PSPTG(JLEV,JSP)
     &         -ZBDT*ZST(JLEV,JSP)
              PSPSPDG(JLEV,JSP)=PSPSPDG(JLEV,JSP)
     &         -ZBDT*ZSNHP(JLEV,JSP)
            ENDDO
          ENDDO
          DO JSP=1,KSPCOL
            PSPSPG(JSP)=PSPSPG(JSP)-ZBDT*ZSP(JSP)
          ENDDO 

        ELSE
          DO JLEV=1,NFLEVG
            DO JSP=1,KSPCOL
              PSPTG(JLEV,JSP)=PSPTG(JLEV,JSP)-ZBDT*ZST(JLEV,JSP)
     &         *(RSTRET*RSTRET)
            ENDDO
          ENDDO
          DO JSP=1,KSPCOL
            PSPSPG(JSP)=PSPSPG(JSP)-ZBDT*ZSP(JSP)
     &       *(RSTRET*RSTRET)
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*           2.  Spectral "brake"

!                ----------------

      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'I') THEN

        IF (LFREIN) THEN
          DO JLEV=1,NFLEVG
            DO JMLOC=1, NUMP
              IM=MYMS(JMLOC)
              DO JN=0,NCPLM(IM)-1
                ZCFLSV=ABS(TSTEP)*2.*RPI*SQRT((REAL(JN+2)
     &           /(ELY))**2+(REAL(IM+2)
     &           /(ELX))**2)
                ZCFL(JLEV)=ZCFLSV*VMAX(JLEV)
                ZFACFR= 1./(1.+RFREIN*MAX(0.,ZCFL(JLEV)-FLCCRI))
                INCOM=3
                IEWR=4*JN
                DO IEW=IEWR,IEWR+INCOM
                  JSP=NESM0(IM)+IEW
                  PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)*ZFACFR
                  PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)*ZFACFR
                  PSPTG  (JLEV,JSP)=(PSPTG (JLEV,JSP)+RCORDIT(JLEV)*
     &             PSPSPG(JSP)*RFREIN*MAX(0.,ZCFL(JLEV)-FLCCRI))
     &             *ZFACFR
                  IF(.NOT.LGPQ) THEN
                    PSPQG(JLEV,JSP)=PSPQG(JLEV,JSP)*ZFACFR
                  ENDIF
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDIF
      ENDIF


!*       3.    Horizontal diffusion
!              --------------------

      IF (CDCONF.EQ.'A') THEN

        ZDT=ABS(TDT)

        DO JLEV=1,NFLEVG
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            IROF=0
            DO JSP=IESM0(JMLOC),IESM0(JMLOC+1)-1
              IROF=IROF+1
              IN=NPME(IM)+(IROF-1)/4
              PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)
     &         /(1.+ZDT*RDIVORE(JLEV,IN))

              PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)
     &         /(1.+ZDT*RDIDIVE(JLEV,IN))

              PSPTG  (JLEV,JSP)=(PSPTG  (JLEV,JSP)
     &         +RCORDIT(JLEV)*PSPSPG(JSP)*ZDT*RDITE(JLEV,IN))
     &         /(1.+ZDT*RDITE(JLEV,IN))

              IF(.NOT.LGPQ) THEN
                PSPQG(JLEV,JSP)=PSPQG(JLEV,JSP)
     &           /(1.+ZDT*RDIQE(JLEV,IN))
              ENDIF
              IF(LNHDYN) THEN
                PSPSPDG(JLEV,JSP)=PSPSPDG(JLEV,JSP)
     &           /(1.+ZDT*RDIPDE(JLEV,IN))
                PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)
     &           /(1.+ZDT*RDIVDE(JLEV,IN))
              ENDIF
            ENDDO
          ENDDO
        ENDDO

        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          IROF=0
          DO JSP=IESM0(JMLOC),IESM0(JMLOC+1)-1
            IROF=IROF+1
            IN=NPME(IM)+(IROF-1)/4
            PSPSPG (JSP)=PSPSPG (JSP)/
     &       (1.+ZDT*RDISPE(IN))
          ENDDO
        ENDDO

!*            3.1.1     SCALAR VARIABLES DIFFUSION

        DO JVAR=1,NFPASS
          DO JLEV=1,NFLEVG
            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              IROF=0
              DO JSP=IESM0(JMLOC),IESM0(JMLOC+1)-1
                IROF=IROF+1
                IN=NPME(IM)+(IROF-1)/4
                PSPSVG (JLEV,JSP,JVAR)=PSPSVG (JLEV,JSP,JVAR)
     &           /(1.+ZDT*RDISVE(JLEV,IN))
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE ESPCDM
