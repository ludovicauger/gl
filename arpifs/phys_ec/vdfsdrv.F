      SUBROUTINE VDFSDRV(KIDIA,KFDIA,KLON,KLEV,KLEVS,
     &                   LDLAND,LDSICE,
     &                   PTMST ,PTM1  ,PQM1  ,PAPHM1,PCFH  ,PCFQ  ,
     &                   PTDIF ,PQDIF ,
     &                   PTSKM1M,PWSAM1M,PVGRAT,PCVS  ,
     &                   PCVW  ,PQS   ,PWLMXI,PDQS  ,PCPTS ,PCPTGZ,
     &                   PCAIR ,PCSAT ,PHUM  ,PWET  ,PRS0  ,
     &                   PQSP1 ,PCPTSP1,PAHFS , PAHFLEV,
     &                   PAHFLSB,PEVAP ,PTHFL ,PQHFL ,PDHFT ,PDHFQ ,
     &                   PDHFQW,PDHFQS,PCVGHL,PFWSB)
!     ------------------------------------------------------------------

!**   *VDFSDRV* - COMPUTES DERIVATIVES FOR *SURF* AND STORES SURFACE FL.


!     DERIVED FROM VDIFF (CY34) BY
!     A.C.M. BELJAARS       E.C.M.W.F.    18/01/90.

!     OBUKHOV-L UPDATE      ACMB          26/03/90.

!     PURPOSE
!     -------

!     SURFACE FLUXES OF HEAT AND MOISTURE ARE COMPUTED AND ALSO
!     THEIR DERIVATIVES AGAINST SURFACE VARIABLES FOR LATER USE IN
!     AT THE SURFACE, RELATIVE HUMIDITY OVER BARE LAND AND THE STOMATAL

!     INTERFACE
!     ---------

!     *VDFSDRV* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KLEVS*        NUMBER OF SOIL LAYERS                                [#]


!     INPUT PARAMETER (LOGICAL):

!     *LDLAND*       TRUE OVER LAND
!     *LDSICE*       TRUE OVER SEA ICE


!     INPUT PARAMETERS (REAL):

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PTM1*         TEMPERATURE AT T-1                                   [#]
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1                                      [#]
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT (C,K-STAR IN DOC.)
!     *PCFQ*         IDEM FOR MOISTURE (SURFACE LAYER ONLY)
!     *PTDIF*        S AT T+1
!     *PQDIF         Q AT T+1
!     *PTSKM1M*      SKIN TEMPERATURE
!     *PWSAM1M*      SOIL MOISTURE ALL LAYERS                             [#]
!     *PVGRAT*       VEGETATION RATIO                                     [#]
!     *PCVS*         SNOW COVER                                           [#]
!     *PCVW*         SKIN RESERVOIR COVER (FRACTION)                      [#]
!     *PQS*          SATURATION Q AT SURFACE
!     *PWLMXI*       1./PWLMX  [#]
!     *PDQS*         DERIVATIVE OF SATURATION Q-CURVE AT SURFACE T        [#]
!     *PCPTS*        DRY STATIC ENERGY AT SURFACE
!     *PCPTGZ
!     *PCAIR*        MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                    FOR SURFACE FLUX COMPUTATION
!     *PCSAT*        MULTIPLICATION FACTOR FOR QS AT SURFACE
!                    FOR SURFACE FLUX COMPUTATION
!     *PHUM*         RELATIVE HUMIDITY OVER BARE SOIL                     [#]
!     *PWET*         STOMATAL RESISTANCE                                  [#]
!     *PRS0*         MINIMUM STOMATAL RESISTANCE                          [#]
!     *PQSP1*        SATURATION Q AT SURFACE AT T+1
!     *PCPTSP1*      DRY STATIC ENERGY AT SURFACE AT T+1


!     OUTPUT PARAMETERS (REAL):

!     *PAHFS*        SENSIBLE HEAT FLUX                            W/M2
!     *PAHFLEV*      LATENT HEAT FLUX (SNOW FREE PART)             W/M2   [#]
!     *PAHFLSB*      LATENT HEAT FLUX (SNOW COVERED PART)          W/M2   [#]
!     *PEVAP*        EVAPORATION                             KG/(M**2*S)
!     *PTHFL*        SENSIBLE + LATENT HEAT FLUX                   W/M2   [#]
!     *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)    KG/(SM2)   [#]
!     *PDHFT*        D/DTS (JH)     ;  TS: SURFACE TEMPERATURE       K    [#]
!     *PDHFQ*        D/DWS (JQV+JQG);  WS: SURFACE MOISTURE          M    [#]
!     *PDHFQW*       D/DW1 (JQ1)    ;  W1:SKIN LAYER MOISTURE        M    [#]
!     *PDHFQS*       D/DSN (JQSN)   ;  SN:SNOW COVER                 M    [#]
!     *PCVGHL*       JQV/(JQV+JQG)  ; JH: S.+L. HEAT FLUX         W/M2    [#]
!                                    ; JQV: MOIST.FL. VEGET    KG/(SM2)
!                                    ; JQG: MOIST.FL. BARE S.  KG/(SM2)
!                                    ; JQ1: MOIST.FL. SKIN R.  KG/(SM2)
!                                    ; JQSN:MOIST.FL. SNOW     KG/(SM2)
!     *PFWSB*        SOIL EVAPORATION OF SNOW/ICE            KG/(M**2*S)  [#]


!     REMARK: [#] UNUSED PARAMETERS IN TANGENT LINEAR AND ADJOINT VERSIONS
!     ------

!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

      USE YOEVDF   , ONLY : RVDIFTS
      USE YOEVEG   , ONLY : RCEPSW   ,REPEVAP  ,RVROOTSA
      USE YOESOIL  , ONLY : RWPWP    ,RQWEVAP  ,RQWSBCR
      USE YOMCST   , ONLY : RPI      ,RG       ,RD       ,RCPD     ,
     &            RETV     ,RLVTT    ,RLSTT
      USE YOETHF   , ONLY : RVTMP2   ,RHOH2O

      LOGICAL   LDLAND(KLON),LDSICE(KLON)
      REAL      PTM1(KLON,KLEV) ,PQM1(KLON,KLEV) ,PAPHM1(KLON,KLEV+1),
     &          PCFH(KLON,KLEV)  ,PTDIF(KLON,KLEV) ,PQDIF(KLON,KLEV)
      REAL      PCFQ(KLON)       ,
     &          PTSKM1M(KLON)     ,PWSAM1M(KLON,KLEVS),
     &          PVGRAT(KLON)     ,PCVS(KLON)       ,
     &          PCVW(KLON)       ,PQS(KLON)        ,PWLMXI(KLON)     ,
     &          PDQS(KLON)       ,PCPTS(KLON)      ,PCPTGZ(KLON,KLEV),
     &          PCAIR(KLON)      ,PCSAT(KLON)      ,PHUM(KLON)       ,
     &          PWET(KLON)       ,PRS0(KLON)       ,
     &          PQSP1(KLON)      ,PCPTSP1(KLON)    ,PAHFS(KLON)      ,
     &          PAHFLEV(KLON)    ,PAHFLSB(KLON)    ,
     &          PEVAP(KLON)      ,PTHFL(KLON)      ,PFWSB(KLON)      ,
     &          PQHFL(KLON)      ,PDHFT(KLON)      ,PDHFQ(KLON)      ,
     &          PDHFQW(KLON)     ,PDHFQS(KLON)     ,PCVGHL(KLON)

!*    LOCAL STORAGE
!     ----- -------

      LOGICAL LLO, LLO1
      REAL    ZRHO(KLON),ZCOEFQ(KLON),ZQNLEV(KLON),ZZQS(KLON),
     &        ZCA(KLON),ZCOEFH(KLON)



!     ------------------------------------------------------------------

!*       1.   INITIALIZE CONSTANTS
!             ---------- ----------



      ZCON1  =RVTMP2-RETV
      ZCONS12=RVDIFTS*PTMST*RG
      ZCONS15=1./(RG*PTMST)
      ZCONS16=RCPD*RVTMP2
      ZCONS22=RVROOTSA(1)*RQWEVAP
      Z1DRHO =1./RHOH2O

      ZTPFAC2=1./RVDIFTS
      ZTPFAC3=1.-ZTPFAC2



!     ------------------------------------------------------------------

!        2.   STORAGE OF SURFACE QUANTITIES FOR LATER USE IN SURF
!             ------- -- ------- ---------- --- ----- --- -- ----


!        2.1  STORAGE OF THE SURFACE HEAT (S.+L.) AND MOISTURE
!             FLUXES AND THEIR DERIVATIVES AGAINST SURFACE VARIABLES


      DO JL=KIDIA,KFDIA

!             COMPUTE DENSITY

        ZRHO(JL)=PAPHM1(JL,KLEV+1)/
     &   ( RD*(PTM1(JL,KLEV)*(1.+RETV*PQM1(JL,KLEV))) )

        ZCOEFH(JL)=ZCONS15*PCFH(JL,KLEV)
        ZCOEFQ(JL)=ZCONS15*PCFQ(JL)
        IF(PHUM(JL).LE.PQM1(JL,KLEV)/PQS(JL)) THEN
          PHUM(JL)=0.
          ZCA(JL) =0.
        ELSE
          ZCA(JL) =1.
        ENDIF
        IF(.NOT.LDLAND(JL)) THEN
          PHUM(JL)=1.
          ZCA (JL)=1.
        ENDIF
        IF(PQM1(JL,KLEV).GT.PQS(JL)) THEN
          PHUM(JL)=1.
          ZCA (JL)=1.
        ENDIF
        PHUM(JL)=(1.-PCVS(JL))*(1.-PCVW(JL))*PHUM(JL)
        ZCA(JL)=(1.-PCVS(JL))*(1.-PCVW(JL))*ZCA(JL)
      ENDDO

!        2.1A TRANSFORM TO (Q DOUBLE TILDE)/ALFA AND QS/ALFA
!             COMPUTE RO*QT (MOISTURE FLUX IN KG/M2)

      DO JL=KIDIA,KFDIA
        ZQNLEV(JL)=PQDIF(JL,KLEV)-ZTPFAC3*PQM1(JL,KLEV)
        ZZQS(JL)=PQSP1(JL)-ZTPFAC3*PQS(JL)
        ZROWQ=ZCOEFQ(JL)*(PCAIR(JL)*ZQNLEV(JL)-PCSAT(JL)*ZZQS(JL))

!        2.1B COMPUTE POTENTIAL MOISTURE FLUX;
!             ALSO DERIVATIVE OF MOISTURE FLUX FROM SNOW (JQSN)
!                    WITH RESPECT TO SNOW COVER FRACTION (CSN).
!          DIAGNOSTIC SUBLIMATION FLUX OVER LAND (DIAGNOSTIC UNITS!!)

        PDHFQS(JL)=ZCOEFQ(JL)*(ZQNLEV(JL)-ZZQS(JL))
        PFWSB(JL)=PCVS(JL)*PDHFQS(JL)

!        2.1C TRANSFORM TO (S DOUBLE TILDE)/ALFA AND SS/ALFA
!             COMPUTE RO*CP*WT (SENSIBLE HEAT FLUX IN W/M2)

        ZTNLEV=PTDIF(JL,KLEV)-ZTPFAC3*PCPTGZ(JL,KLEV)
        ZZCPTS=PCPTSP1(JL)-ZTPFAC3*PCPTS(JL)
        ZROWS    =ZCOEFH(JL)*(ZTNLEV-ZZCPTS)

        PDHFT(JL)=-ZCONS16*ZROWQ
        ZROCPWT  =ZROWS+PTSKM1M(JL)*PDHFT(JL)

!        2.1D SENSIBLE HEAT FLUX (W/M2)
!             MOISTURE FLUX (M/M2)
!             BUOYANCY FLUX

        PAHFS(JL) =ZROCPWT
!FLX  PEVAP(JL) =Z1DRHO*ZROWQ
        PEVAP(JL) =ZROWQ

!        2.1E MOISTURE FLUX EXCEPT FROM SNOW (KG/M2)
!             LATENT HEAT FLUX               (W/M2)
!             SENSIBLE + LATENT HEAT FLUX    (W/M2)

        PQHFL(JL)=ZROWQ-PCVS(JL)*PDHFQS(JL)
        IF (LDSICE(JL)) THEN
          PAHFLSB(JL)=RLSTT*PQHFL(JL)
          PAHFLEV(JL)=0.0
        ELSE
          PAHFLEV(JL)=RLVTT*PQHFL(JL)
          PAHFLSB(JL)=RLSTT*PCVS(JL)*PDHFQS(JL)
        ENDIF
        PTHFL(JL)=ZROCPWT+PAHFLEV(JL)+PAHFLSB(JL)
      ENDDO

      DO JL=KIDIA,KFDIA

!        2.1F DERIVATIVE OF MOISTURE FLUX FROM DRY VEGETATION AND BARE
!             SOIL (JQV+JQG) WITH RESPECT TO MOISTURE CONTENT IN
!             SUPERFICIAL LAYER (WS).

        ZCONS=ZCONS12*ZRHO(JL)
        ZZRS0=PRS0(JL)/ZCONS
        IF(LDLAND(JL)) THEN
          ZZWET=1./(1.+PCFQ(JL)*PWET(JL)/ZCONS)
          ZZW  =PCVS(JL)+(1.-PCVS(JL))*(PCVW(JL)+(1.-PCVW(JL))*ZZWET)
        ELSE
          ZZWET=1.
          ZZW  =1.
        ENDIF

        ZWROOT=PWSAM1M(JL,1)*RVROOTSA(1)+
     &   PWSAM1M(JL,2)*RVROOTSA(2)+
     &   PWSAM1M(JL,3)*RVROOTSA(3)+
     &   PWSAM1M(JL,4)*RVROOTSA(4)
        ZSOIL=MAX(RCEPSW,MIN(1.,(ZWROOT-RWPWP)*RQWEVAP))
        LLO=ZSOIL.GT.RCEPSW.AND.ZSOIL.LT.1..AND.ZZW  .LT.1.
     &   .AND.LDLAND(JL)

!             VEGETATED PART;
!             ZDWET : EVAPORATION EFFICIENCY (E)

        IF(LLO) THEN
          ZDWET=ZZRS0*ZCONS22*(ZZWET/ZSOIL)**2*PCFQ(JL)
          PDHFQ(JL)=ZCOEFQ(JL)*ZDWET*(ZQNLEV(JL)-ZZQS(JL))*PVGRAT(JL)
        ELSE
          PDHFQ(JL)=0.
        ENDIF

!             BARE SOIL PART;

        LLO=PHUM(JL).LT.1..AND.LDLAND(JL)
     &   .AND.(PWSAM1M(JL,1)*RQWSBCR.LT.RPI)
        IF(LLO) THEN
          PDHFQ(JL)=PDHFQ(JL)-ZCOEFQ(JL)*
     &     (1.-PVGRAT(JL))*ZZQS(JL)*RQWSBCR*0.5*
     &     SIN(PWSAM1M(JL,1)*RQWSBCR)
        ENDIF
        PDHFQ(JL)=PDHFQ(JL)*(1.-PCVS(JL))*(1.-PCVW(JL))

!        2.1G DERIVATIVE OF MOISTURE FLUX FROM SKIN RESERVOIR (JQ1)
!             WITH RESPECT TO SKIN RESERVOIR WATER CONTENT (W1).

        PDHFQW(JL)=ZCOEFQ(JL)*PWLMXI(JL)*(1.-PCVS(JL))*
     &   (ZQNLEV(JL)-ZZQS(JL))

!        2.1H JQV/(JQV+JQG)

        ZZWET=ZZWET*(1.-PCVS(JL))*(1.-PCVW(JL))
        ZQHFLV=PVGRAT(JL)*ZZWET*(ZQNLEV(JL)-ZZQS(JL))
        ZQHFLB=(1.-PVGRAT(JL))*(ZCA(JL)*ZQNLEV(JL)-PHUM(JL)*ZZQS(JL))
        IF(LDLAND(JL)) THEN
          PCVGHL(JL)=ABS(ZQHFLV)/MAX(REPEVAP,ABS(ZQHFLV)+ABS(ZQHFLB))
        ELSE
          PCVGHL(JL)=1.
        ENDIF
      ENDDO

!        2.2  THE DERIVATIVE OF SENSIBLE + LATENT HEAT FLUX WITH RESPECT
!             TO SURFACE TEMPERATURE

      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN
          ZALVS=RLSTT*PCVS(JL)+RLVTT*(1.-PCVS(JL))
        ELSEIF (LDSICE(JL)) THEN
          ZALVS=RLSTT
        ELSE
          ZALVS=RLVTT
        ENDIF
        PDHFT(JL)=-ZTPFAC2*ZCONS15*(
     &   PCFH(JL,KLEV)*PCPTS(JL)/PTSKM1M(JL)
     &   +(PCFQ(JL)*ZALVS-ZCONS16*PCFH(JL,KLEV)*PTSKM1M(JL))
     &   *PCSAT(JL)*PDQS(JL) )+PDHFT(JL)
      ENDDO

      RETURN
      END SUBROUTINE VDFSDRV
