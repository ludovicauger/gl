#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE VDFPPCFLS(KIDIA,KFDIA,KLON,KLEV,
     &                    PUM1,PVM1,PTM1,PQM1,PAPHM1,PGEOM1,PCPTGZ,
     &                    PCPTS,PQSAM,PZ0MM,PZ0HM,PZ0QM,PBUOM,
! OUPUTS     
     &                    PU10  ,PV10  ,PT2   ,PD2 ,PQ2 )
!     ------------------------------------------------------------------

!**   *VDFPPCFLS* - COMPUTES THE SURFACE (2 M) TEMPERATURE AND HUMIDITY
!                   WITH STABILITY FROM GELEYN'S INTERPOLATION


!     J.F. MAHFOUF                E.C.M.W.F.    04/10/95.

!     PURPOSE
!     -------

!     COMPUTE WIND COMPONENTS, TEMPERATURE AND DEWPOINT TEMPERATURE
!     AT SCREEN LEVEL HEIGHT

!     INTERFACE
!     ---------

!     *VDFPPCFLS* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET

!     INPUT PARAMETERS (REAL):

!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PGEOM1*       GEOPOTENTIAL AT T-1
!     *PCPTGZ*       DRY STATIC ENERGY AT LOWEST MODEL LEVEL
!                    CALLED WITH ZCPTGZ(1,KLEV)
!     *PCPTS*        DRY STATIC ENERGY AT THE SURFACE
!     *PQSAM*        SPECIFIC HUMIDITY AT THE SURFACE
!     *PZ0MM*        AERODYNAMIC ROUGHNESS LENGTH
!     *PZ0HM*        ROUGHNESS LENGTH FOR TEMPERATURE
!     *PZ0QM*        ROUGHNESS LENGTH FOR MOISTURE
!     *PBUOM*        BUOYANCE FLUX AT THE SURFACE

!     OUTPUT PARAMETERS (REAL):

!     *PU10*         U-COMPONENT WIND AT 10 M
!     *PV10*         V-COMPONENT WIND AT 10 M
!     *PT2*          TEMPERATURE AT 2 M
!     *PD2*          DEW POINT TEMPERATURE AT 2 M
!     *PQ2*          SPECIFIC HUMIDITY AT 2 M

!     METHOD
!     ------

!     ANALYTIC INTERPOLATION - GELEYN (1988) TELLUS 40A 347-351

!     ------------------------------------------------------------------
!     REMARK : THE MAIN JUSTIFICATION OF THIS ROUTINE IS 
!              FOR USE IN TL AND AD VERSIONS OF IFS
!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV     ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,RVTMP2
      USE YOEVDF   , ONLY : RKAP     ,REPDU2   ,RPARZI

      LOGICAL  LDINIT
      REAL     PUM1(KLON,KLEV)  ,PVM1(KLON,KLEV)    ,PTM1(KLON,KLEV)  ,
     &         PQM1(KLON,KLEV)  ,PAPHM1(KLON,KLEV+1),PGEOM1(KLON,KLEV),
     &         PCPTGZ(KLON)     ,PCPTS(KLON)        ,PQSAM(KLON)      ,
     &         PZ0MM(KLON)      ,PZ0HM(KLON)        ,PZ0QM(KLON)      ,
     &         PBUOM(KLON)      ,PT2(KLON)          ,PD2(KLON)        ,
     &         PQ2(KLON)        ,PU10(KLON)         ,PV10(KLON)


!*            LOCAL STORAGE
!             ----- -------

      LOGICAL LO
      REAL  Z1DZ0M(KLON)  ,Z1DZ0H(KLON),  Z1DZ0Q(KLON)  ,ZXLNM(KLON) ,
     &      ZXLNH(KLON)   ,ZXLNQ(KLON) ,  ZDU2(KLON)    ,ZNLEV(KLON) ,
     &      Z1DZ1D(KLON)
      REAL  ZRICLS(KLON)      ,
     &      ZCFM(KLON)        ,ZCFH(KLON)          ,ZCFQ(KLON)      ,
     &      ZCDNM(KLON)       ,ZCDNH(KLON)         ,ZCDNQ(KLON) 



!     ------------------------------------------------------------------

!*       1.   INITIALIZE CONSTANTS
!             ---------- ----------


      ZCON1  =RVTMP2-RETV
      ZCON2  =2./3.

!     CONSTANTS FOR THE STABILITY FUNCTIONS

      Z2B=10.
      ZD=5.
      Z3B=15.

!     PBL HEIGHT FOR W* - EFFECT

      ZIPBL=RPARZI

!     THIS SPECIFIES THE HEIGHT FOR U,V (10 M) AND T,Q (2 M)

      Z10M=10.
      Z2M=2.

!     ------------------------------------------------------------------


!*       2.   COMPUTATION OF SURFACE EXCHANGE COEFFICIENTS
!             ---------------------------------------------


      DO JL=KIDIA,KFDIA

!             (W*)**2, WIND SHEAR, RICHARDSON NUMBER,

        IF (PBUOM(JL) .LT. 0.) THEN
          ZWST2=0.
        ELSE
          ZWST2=(PBUOM(JL)*ZIPBL)**ZCON2
        ENDIF
        ZDU2(JL)=MAX(REPDU2,PUM1(JL,KLEV)**2+PVM1(JL,KLEV)**2+ZWST2)
        ZDRORO=2.*(PCPTGZ(JL)-PCPTS(JL))
     &   /(PCPTGZ(JL)+PCPTS(JL)-PGEOM1(JL,KLEV))
     &   -ZCON1*(PQM1(JL,KLEV)-PQSAM(JL))
        ZRICLS(JL)=PGEOM1(JL,KLEV)*ZDRORO/ZDU2(JL)

!             COMMON FACTORS IN NEUTRAL FORMULAE AND
!             DRAG COEFFICIENTS.

        ZNLEV (JL)=PGEOM1(JL,KLEV)/RG+PZ0MM(JL)
        Z1DZ0M(JL)=ZNLEV(JL)/PZ0MM(JL)
        Z1DZ0H(JL)=ZNLEV(JL)/PZ0HM(JL)
        Z1DZ0Q(JL)=ZNLEV(JL)/PZ0QM(JL)
        Z1DZ1D(JL)=Z1DZ0M(JL)/(Z1DZ0M(JL)-1.)
        ZXLNM(JL) =LOG(Z1DZ0M(JL))
        ZXLNH(JL) =LOG(Z1DZ0H(JL))
        ZXLNQ(JL) =LOG(Z1DZ0Q(JL))

!              NEUTRAL DRAG COEFFICIENTS

        ZCDNH(JL) =(RKAP**2)/(ZXLNM(JL)*ZXLNH(JL))
        ZCDNQ(JL) =(RKAP**2)/(ZXLNM(JL)*ZXLNQ(JL))
        ZCDNM(JL) =(RKAP**2)/(ZXLNM(JL)*ZXLNM(JL))

!          PARAMETERS DEPENDING ON RATIO OF ROUGHNESS LENGTHS

        ZMU =  LOG (MAX(100.,PZ0MM(JL)/PZ0HM(JL)))
        ZMUQ = LOG (MAX(100.,PZ0MM(JL)/PZ0QM(JL)))
      
        ZCM0 = (6.8741 + ZMU*( 2.6933 + ZMU*(-0.3601 + ZMU
     &   * 0.0154)))
        ZPM  = (0.5233 + ZMU*(-0.0815 + ZMU*( 0.0135 + ZMU
     &   *(-0.001))))
        ZCH0 = (3.2165 + ZMU*( 4.3431 + ZMU*( 0.5360 + ZMU
     &   *(-0.0781))))
        ZPH  = (0.5802 + ZMU*(-0.1571 + ZMU*( 0.0327 + ZMU
     &   *(-0.0026))))
        ZCQ0 = (3.2165 + ZMUQ*( 4.3431 + ZMUQ*(0.5360 + ZMUQ
     &   *(-0.0781))))
        ZPQ  = (0.5802 + ZMUQ*(-0.1571 + ZMUQ*(0.0327 + ZMUQ
     &   *(-0.0026))))

        ZCM = ZCM0*Z1DZ0M(JL)**ZPM
        ZCH = ZCH0*Z1DZ0H(JL)**ZPH
        ZCQ = ZCQ0*Z1DZ0Q(JL)**ZPQ

!            STABILITY FUNCTIONS 

        IF (ZRICLS(JL).GT.0) THEN
          ZCFM(JL)=ZCDNM(JL)
     &     /(1.+Z2B*ZRICLS(JL)/SQRT(1.+ZD*ZRICLS(JL)))
          ZCFH(JL)=ZCDNH(JL)
     &     /(1.+Z3B*ZRICLS(JL)*SQRT(1.+ZD*ZRICLS(JL)))
          ZCFQ(JL)=ZCDNQ(JL)
     &     /(1.+Z3B*ZRICLS(JL)*SQRT(1.+ZD*ZRICLS(JL)))
        ELSE
          ZCFM(JL)=ZCDNM(JL)*(1.-Z2B*ZRICLS(JL)/
     &     (1.+Z3B*ZCDNM(JL)*ZCM*SQRT(ABS(ZRICLS(JL)))))
          ZCFH(JL)=ZCDNH(JL)*(1.-Z3B*ZRICLS(JL)/
     &     (1.+Z3B*ZCDNH(JL)*ZCH*SQRT(ABS(ZRICLS(JL)))))               
          ZCFQ(JL)=ZCDNQ(JL)*(1.-Z3B*ZRICLS(JL)/
     &     (1.+Z3B*ZCDNQ(JL)*ZCQ*SQRT(ABS(ZRICLS(JL)))))               
        ENDIF

      ENDDO

!     ------------------------------------------------------------------


!*       3.   COMPUTATION OF WIND COMPONENT AND TEMPERATURE
!             ----------------------------------------------

 
      DO JL=KIDIA,KFDIA

        ZBN  = RKAP/SQRT(ZCDNM(JL))
        ZBNH = RKAP*SQRT(ZCDNM(JL))/ZCDNH(JL)
        ZBNQ = RKAP*SQRT(ZCDNM(JL))/ZCDNQ(JL)

        ZBD  = RKAP/SQRT(ZCFM(JL))
        ZBH  = RKAP*SQRT(ZCFM(JL))/ZCFH(JL)
        ZBQ  = RKAP*SQRT(ZCFM(JL))/ZCFQ(JL)
            
        ZRU=Z10M/ZNLEV(JL)
        ZRS=Z2M/ZNLEV(JL)

        ZLOGU=LOG(1.+ZRU*(EXP(ZBN )-1.))
        ZLOGS=LOG(1.+ZRS*(EXP(ZBNH)-1.))
        ZLOGQ=LOG(1.+ZRS*(EXP(ZBNQ)-1.))
        IF (ZRICLS(JL).GT.0.) THEN
          ZCORU=ZRU*(ZBN-ZBD)
          ZCORS=ZRS*(ZBNH-ZBH)
          ZCORQ=ZRS*(ZBNQ-ZBQ)
        ELSE
          ZCORU=LOG(1.+ZRU*(EXP(MAX(0.,ZBN -ZBD))-1.))
          ZCORS=LOG(1.+ZRS*(EXP(MAX(0.,ZBNH-ZBH))-1.))
          ZCORQ=LOG(1.+ZRS*(EXP(MAX(0.,ZBNQ-ZBQ))-1.))
        ENDIF

!     10 M WIND COMPONENT

        Z10UIV=MAX(0.,MIN(1.,(ZLOGU-ZCORU)/ZBD))

        PU10(JL)=PUM1(JL,KLEV)*Z10UIV
        PV10(JL)=PVM1(JL,KLEV)*Z10UIV

!     2M TEMPERATURE AND 2M SPECIFIC HUMIDITY

        Z2SIV=MAX(0.,MIN(1.,(ZLOGS-ZCORS)/ZBH))
        Z2QIV=MAX(0.,MIN(1.,(ZLOGQ-ZCORQ)/ZBQ))

        ZCPT2M=PCPTS(JL)+ (PCPTGZ(JL)-PCPTS(JL))*Z2SIV
      
        ZZQM1=MAX(1.E-12,PQM1(JL,KLEV))
        PQ2(JL)=PQSAM(JL) + (ZZQM1-PQSAM(JL))*Z2QIV

!     APPROXIMATE MOISTURE CORRECTION IN CP WITH QNLEV

        PT2(JL)=(ZCPT2M-RG*Z2M)/( RCPD*(1.+RVTMP2*ZZQM1) )

      ENDDO

!     ------------------------------------------------------------------

!        4.   COMPUTE  DEW POINT TEMPERATURE
!             ------------------------------


      DO JL=KIDIA,KFDIA
        ZDELTA=MAX(0.,SIGN(1.,RTT-PT2(JL)))
        ZZQM1=MAX(1.E-12,PQM1(JL,KLEV))
        ZAPH2M=PAPHM1(JL,KLEV+1)*
     &   (1.-Z2M/(RD*PT2(JL)*(1.+RETV*ZZQM1)))
        ZCVM3=R3LES*(1.-ZDELTA)+R3IES*ZDELTA
        ZCVM4=R4LES*(1.-ZDELTA)+R4IES*ZDELTA
        ZFRAC=LOG(ZAPH2M*PQ2(JL)/(R2ES*(1.+RETV*PQ2(JL))))/ZCVM3
        PD2(JL)=(RTT-ZFRAC*ZCVM4)/(1.-ZFRAC)

!     LIMIT DEW POINT TEMPERATURE < TEMPERATURE

        PD2(JL)=MIN(PT2(JL),PD2(JL))
      ENDDO

      RETURN
      END SUBROUTINE VDFPPCFLS
