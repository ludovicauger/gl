#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE VDFEXCSTL (KIDIA,KFDIA,KLON,KLEV,PTMST,
     &                      PUM15  ,PVM15  , PTM15  ,PQM15, 
     &                      PAPHM15,PGEOM15, PCPTGZ5,PCPTS5, 
     &                      PQSAM5 ,PZ0MM5 , PZ0HM5 ,PZ0QM5, 
     &                      PBUOM5 ,PRICLS5, 
     &                      PCDN5  ,PCFM5  , PCFH5  ,PCFQ5, 
     &                      PUM1   ,PVM1   , PTM1   ,PQM1, 
     &                      PAPHM1 ,PGEOM1 , PCPTGZ ,PCPTS, 
     &                      PQSAM  ,PZ0MM  , PZ0HM  ,PZ0QM, 
     &                      PBUOM  ,PRICLS , 
     &                      PCDN   ,PCFM   , PCFH   ,PCFQ)
!     ------------------------------------------------------------------

!**   *VDFEXCSTL* - DETERMINES THE EXCHANGE COEFFICIENTS BETWEEN THE
!                   SURFACE AND THE LOWEST MODEL LEVEL WITH HELP OF
!                   STABILITY AS FUNCTION OF RICHARDSON NUMBER.
!                   (Tangent linear)

!     J.F. MAHFOUF                E.C.M.W.F.    02/10/95


!     PURPOSE
!     -------

!     DETERMINE EXCHANGE COEFFICIENTS BETWEEN THE SURFACE AND THE
!     LOWEST MODEL LEVEL

!     INTERFACE
!     ---------

!     *VDFEXCSTL* IS CALLED BY *VDFMAINTL*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET

!     INPUT PARAMETERS (REAL):

!     *PUM15*        X-VELOCITY COMPONENT AT T-1      (Trajectory)
!     *PVM15*        Y-VELOCITY COMPONENT AT T-1      (Trajectory)
!     *PTM15*        TEMPERATURE AT T-1               (Trajectory)
!     *PQM15*        SPECIFIC HUMUDITY AT T-1         (Trajectory)
!     *PAPHM15*      PRESSURE AT T-1                  (Trajectory)
!     *PGEOM15*      GEOPOTENTIAL AT T-1              (Trajectory) 
!     *PCPTGZ5*      DRY STATIC ENERGY AT LOWEST MODEL LEVEL
!                    CALLED WITH ZCPTGZ(1,KLEV)       (Trajectory)
!     *PCPTS5*       DRY STATIC ENERGY AT THE SURFACE (Trajectory)
!     *PQSAM5*       SPECIFIC HUMIDITY AT THE SURFACE (Trajectory)
!     *PZ0MM5*       AERODYNAMIC ROUGHNESS LENGTH     (Trajectory)
!     *PZ0HM5*       ROUGHNESS LENGTH FOR TEMPERATURE (Trajectory)
!     *PZ0QM5*       ROUGHNESS LENGTH FOR MOISTURE    (Trajectory)
!     *PBUOM5*       BUOYANCY FLUX AT THE SURFACE     (Trajectory)

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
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

!     *PRICLS5*      BULK RICHARDSON N. BETWEEN SURFACE AND LOWEST LEVEL
!                                                       (Trajectory)
!     *PCDN5*         ((VK/LOG(Z/Z0+1) )**2             (Trajectory)
!     *PCFM5*        PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!                    AT LOWEST MODEL LEVEL; CALLED WITH ZCFM5(1,KLEV)
!                                                       (Trajectory)
!     *PCFH5*        PROP. TO EXCH. COEFF. FOR HEAT     (C-STAR IN DOC.)
!                    AT LOWEST MODEL LEVEL; CALLED WITH ZCFM5(1,KLEV)
!                                                       (Trajectory)
!     *PCFQ5*        PROP. TO EXCH. COEFF. FOR MOISTURE (C-STAR IN DOC.)
!                    (THIS ARRAY APPLIES TO BOTTOM LAYER ONLY)
!                                                       (Trajectory)

!     *PRICLS*       BULK RICHARDSON N. BETWEEN SURFACE AND LOWEST LEVEL
!     *PCDN*         ((VK/LOG(Z/Z0+1) )**2
!     *PCFM*         PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!                    AT LOWEST MODEL LEVEL; CALLED WITH ZCFM(1,KLEV)
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT     (C-STAR IN DOC.)
!                    AT LOWEST MODEL LEVEL; CALLED WITH ZCFM(1,KLEV)
!     *PCFQ*         PROP. TO EXCH. COEFF. FOR MOISTURE (C-STAR IN DOC.)
!                    (THIS ARRAY APPLIES TO BOTTOM LAYER ONLY)

!     METHOD
!     ------

!     STABILITY FUNCTIONS ARE EXPLICIT FUNCTIONS OF THE BULK RICHARDSON
!     NUMBER ACCORDING TO LOUIS ET AL. (1982) AND GENERALIZED TO THE
!     SITUATION OF DIFFERENT ROUGHNESS LENGTHS FOR HEAT AND MOMENTUM

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RD       ,RETV
      USE YOETHF   , ONLY : RVTMP2
      USE YOEVDF   , ONLY : RKAP     ,RVDIFTS  ,REPDU2   ,RPARZI
      USE YOEPHLI  , ONLY : RLPBB    ,RLPCC    ,RLPDD
      USE YOPHNC   , ONLY : LEKPERT

      LOGICAL   LDINIT
      REAL  PUM15(KLON,KLEV)  ,PVM15(KLON,KLEV)    ,PTM15(KLON,KLEV)  ,
     &      PQM15(KLON,KLEV)  ,PAPHM15(KLON,KLEV+1),PGEOM15(KLON,KLEV),
     &      PCPTGZ5(KLON)     ,PCPTS5(KLON)        ,PQSAM5(KLON)      ,
     &      PZ0MM5(KLON)      ,PZ0HM5(KLON)        ,PZ0QM5(KLON)      ,
     &      PBUOM5(KLON)
      REAL  PRICLS5(KLON)     ,PCDN5(KLON)         ,
     &      PCFM5(KLON)       ,PCFH5(KLON)         ,PCFQ5(KLON)  

      REAL  PUM1(KLON,KLEV)  ,PVM1(KLON,KLEV)    ,PTM1(KLON,KLEV)  ,
     &      PQM1(KLON,KLEV)  ,PAPHM1(KLON,KLEV+1),PGEOM1(KLON,KLEV),
     &      PCPTGZ(KLON)     ,PCPTS(KLON)        ,PQSAM(KLON)      ,
     &      PZ0MM(KLON)      ,PZ0HM(KLON)        ,PZ0QM(KLON)      ,
     &      PBUOM(KLON)
      REAL  PRICLS(KLON)     ,PCDN(KLON)         ,
     &      PCFM(KLON)       ,PCFH(KLON)         ,PCFQ(KLON)       

!*            LOCAL STORAGE
!             ----- -------

      LOGICAL LO
      REAL  Z1DZ0M5(KLON),Z1DZ0H5(KLON), Z1DZ0Q5(KLON) ,ZXLNM5(KLON) ,
     &      ZXLNH5(KLON) ,ZXLNQ5(KLON) , ZDU25(KLON)   ,ZNLEV5(KLON) 

      REAL  Z1DZ0M(KLON)  ,Z1DZ0H(KLON),  Z1DZ0Q(KLON)  ,ZXLNM(KLON) ,
     &      ZXLNH(KLON)   ,ZXLNQ(KLON) ,  ZDU2(KLON)    ,ZNLEV(KLON)  




!     ------------------------------------------------------------------

!*       1.   INITIALIZE CONSTANTS
!             ---------- ----------


      ZTPFAC1 = RVDIFTS
      ZCONS12 = (ZTPFAC1*PTMST*RG)/RD
      ZCON1 = RVTMP2-RETV
      ZCON2 = 2./3.
      ZRIMIN = 1.E-3

!     CONSTANTS FOR THE STABILITY FUNCTIONS

      Z2B = 2.*RLPBB
      ZD = RLPDD
      ZC = RLPCC
      Z3B = 3.*RLPBB

!     PBL HEIGHT FOR W* - EFFECT

      ZIPBL = RPARZI

!     ------------------------------------------------------------------


!*       2.   COMPUTATION OF BASIC QUANTITIES
!             ----------- -- ----- ----------


      DO JL = KIDIA, KFDIA

!             (W*)**2, WIND SHEAR, RICHARDSON NUMBER,

        IF (PBUOM5(JL).LE.0.) THEN
          ZWST2  = 0.
          ZWST25 = 0.
        ELSE
          ZWST2  = ZCON2*ZIPBL*PBUOM(JL)*(ZIPBL*PBUOM5(JL))**(ZCON2-1.)
          ZWST25 =                       (ZIPBL*PBUOM5(JL))** ZCON2
        ENDIF
        Z1S  = 2.*PUM1(JL,KLEV)*PUM15(JL,KLEV)+
     &   2.*PVM1(JL,KLEV)*PVM15(JL,KLEV)+ZWST2
        Z1S5 = PUM15(JL,KLEV)**2+PVM15(JL,KLEV)**2+ZWST25
        IF (REPDU2.GE.Z1S5) THEN
          ZDU2 (JL) = 0.
          ZDU25(JL) = REPDU2
        ELSE
          ZDU2 (JL) = Z1S
          ZDU25(JL) = Z1S5
        ENDIF
        ZDRORO  =  PGEOM1 (JL,KLEV)*
     &   (2.*(PCPTGZ5(JL)-PCPTS5(JL)))/
     &   (PCPTGZ5(JL)+PCPTS5(JL)-PGEOM15(JL,KLEV))**2 +
     &   PCPTGZ (JL)*
     &   2.*(2.*PCPTS5(JL)-PGEOM15(JL,KLEV))/
     &   (PCPTGZ5(JL)+PCPTS5(JL)-PGEOM15(JL,KLEV))**2 -
     &   PCPTS  (JL)*           
     &   2.*(2.*PCPTGZ5(JL)-PGEOM15(JL,KLEV))/   
     &   (PCPTGZ5(JL)+PCPTS5(JL)-PGEOM15(JL,KLEV))**2 -
     &   ZCON1*(PQM1 (JL,KLEV)-PQSAM (JL))
        ZDRORO5 = (2.*(PCPTGZ5(JL)-PCPTS5(JL)))/
     &   (PCPTGZ5(JL)+PCPTS5(JL)-PGEOM15(JL,KLEV))-
     &   ZCON1*(PQM15(JL,KLEV)-PQSAM5(JL))
        PRICLS (JL) =  (PGEOM1 (JL,KLEV)*ZDRORO5)/ZDU25(JL) +
     &   (PGEOM15(JL,KLEV)*ZDRORO )/ZDU25(JL) -
     &   (PGEOM15(JL,KLEV)*ZDRORO5)*ZDU2 (JL)/
     &   ZDU25(JL)**2
        PRICLS5(JL) =  (PGEOM15(JL,KLEV)*ZDRORO5)/ZDU25(JL)

!             COMMON FACTORS IN NEUTRAL FORMULAE AND
!             DRAG COEFFICIENTS.

        ZNLEV (JL) = PGEOM1 (JL,KLEV)/RG+PZ0MM (JL)
        ZNLEV5(JL) = PGEOM15(JL,KLEV)/RG+PZ0MM5(JL)
        Z1DZ0M (JL) = (ZNLEV (JL)*PZ0MM5(JL)-
     &   ZNLEV5(JL)*PZ0MM (JL))/PZ0MM5(JL)**2
        Z1DZ0M5(JL) =  ZNLEV5(JL)/PZ0MM5(JL)
        Z1DZ0H (JL) = (ZNLEV (JL)*PZ0HM5(JL)-
     &   ZNLEV5(JL)*PZ0HM (JL))/PZ0HM5(JL)**2
        Z1DZ0H5(JL) =  ZNLEV5(JL)/PZ0HM5(JL)
        Z1DZ0Q (JL) = (ZNLEV (JL)*PZ0QM5(JL)-
     &   ZNLEV5(JL)*PZ0QM (JL))/PZ0QM5(JL)**2
        Z1DZ0Q5(JL) =  ZNLEV5(JL)/PZ0QM5(JL)
        ZXLNM (JL) = Z1DZ0M(JL)/Z1DZ0M5(JL)
        ZXLNM5(JL) = LOG(Z1DZ0M5(JL))
        ZXLNH (JL) = Z1DZ0H(JL)/Z1DZ0H5(JL)
        ZXLNH5(JL) = LOG(Z1DZ0H5(JL))
        ZXLNQ (JL) = Z1DZ0Q(JL)/Z1DZ0Q5(JL)
        ZXLNQ5(JL) = LOG(Z1DZ0Q5(JL))

        ZCDNH  = -(ZXLNH(JL)*ZXLNM5(JL)+ZXLNH5(JL)*ZXLNM(JL))/
     &   (ZXLNM5(JL)*ZXLNH5(JL))**2
        ZCDNH5 = 1./(ZXLNM5(JL)*ZXLNH5(JL))
        ZCDNQ  =  -(ZXLNQ(JL)*ZXLNM5(JL)+ZXLNQ5(JL)*ZXLNM(JL))/
     &   (ZXLNM5(JL)*ZXLNQ5(JL))**2
        ZCDNQ5 = 1./(ZXLNM5(JL)*ZXLNQ5(JL))
        ZCDNM  = -(ZXLNM(JL)*ZXLNM5(JL)+ZXLNM5(JL)*ZXLNM(JL))/
     &   (ZXLNM5(JL)*ZXLNM5(JL))**2
        ZCDNM5 = 1./(ZXLNM5(JL)*ZXLNM5(JL))

        ZCM  = Z1DZ0M(JL)*ZC/(2.*SQRT(Z1DZ0M5(JL)))
        ZCM5 = ZC*SQRT(Z1DZ0M5(JL))
        ZCH  = Z1DZ0H(JL)*ZC/(2.*SQRT(Z1DZ0H5(JL)))
        ZCH5 = ZC*SQRT(Z1DZ0H5(JL))
        ZCQ  = Z1DZ0Q(JL)*ZC/(2.*SQRT(Z1DZ0Q5(JL)))
        ZCQ5 = ZC*SQRT(Z1DZ0Q5(JL))

!           STABILITY FUNCTIONS 

        IF (PRICLS5(JL).GT.0) THEN
          Z2S  = ZD*PRICLS(JL)/(2.*SQRT(1.+ZD*PRICLS5(JL)))
          Z2S5 = SQRT(1.+ZD*PRICLS5(JL))
          PCFM (JL) = ZCDNM /(1. + Z2B*PRICLS5(JL)/Z2S5) -
     &     ZCDNM5*Z2B*PRICLS (JL)/Z2S5/
     &     (1. + Z2B*PRICLS5(JL)/Z2S5)**2 +
     &     ZCDNM5*Z2B*PRICLS5(JL)*Z2S/Z2S5**2/
     &     (1. + Z2B*PRICLS5(JL)/Z2S5)**2 
          PCFM5(JL) = ZCDNM5/(1. + Z2B*PRICLS5(JL)/Z2S5)
          PCFH (JL) = ZCDNH /(1. + Z3B*PRICLS5(JL)*Z2S5) -
     &     ZCDNH5*Z3B*PRICLS (JL)*Z2S5/
     &     (1. + Z3B*PRICLS5(JL)*Z2S5)**2 -
     &     ZCDNH5*Z3B*PRICLS5(JL)*Z2S /
     &     (1. + Z3B*PRICLS5(JL)*Z2S5)**2 
          PCFH5(JL) = ZCDNH5/(1. + Z3B*PRICLS5(JL)*Z2S5)
          PCFQ (JL) = ZCDNQ /(1. + Z3B*PRICLS5(JL)*Z2S5) -
     &     ZCDNQ5*Z3B*PRICLS (JL)*Z2S5/
     &     (1. + Z3B*PRICLS5(JL)*Z2S5)**2 -
     &     ZCDNQ5*Z3B*PRICLS5(JL)*Z2S /
     &     (1. + Z3B*PRICLS5(JL)*Z2S5)**2 
          PCFQ5(JL) = ZCDNQ5/(1. + Z3B*PRICLS5(JL)*Z2S5)
        ELSE
          Z2S5 = SQRT(-PRICLS5(JL))

!  Threshold for minimum Richardson number

          Z2S  = -PRICLS(JL)/(2.*SQRT(MAX(-PRICLS5(JL),ZRIMIN)))
          Z5S  = Z3B*RKAP*RKAP*(ZCDNM *ZCM5 + ZCDNM5*ZCM)
          Z5S5 = Z3B*RKAP*RKAP* ZCDNM5*ZCM5
          PCFM (JL) = ZCDNM *(1.-(Z2B*PRICLS5(JL))/(1.+Z5S5*Z2S5)) -
     &     ZCDNM5*PRICLS(JL)*Z2B/(1.+Z5S5*Z2S5) +
     &     ZCDNM5*Z2B*Z2S5*Z5S*PRICLS5(JL)/
     &     (1.+Z5S5*Z2S5)**2 +
     &     ZCDNM5*Z2B*Z5S5*Z2S*PRICLS5(JL)/
     &     (1.+Z5S5*Z2S5)**2
          PCFM5(JL) = ZCDNM5*(1.-(Z2B*PRICLS5(JL))/(1.+Z5S5*Z2S5))
          Z6S  = Z3B*RKAP*RKAP*(ZCDNH *ZCH5 + ZCDNH5*ZCH)
          Z6S5 = Z3B*RKAP*RKAP* ZCDNH5*ZCH5
          PCFH (JL) = ZCDNH *(1.-(Z3B*PRICLS5(JL))/(1.+Z6S5*Z2S5)) -
     &     ZCDNH5*PRICLS(JL)*Z3B/(1.+Z6S5*Z2S5) +
     &     ZCDNH5*Z3B*Z2S5*Z6S*PRICLS5(JL)/
     &     (1.+Z6S5*Z2S5)**2 +
     &     ZCDNH5*Z3B*Z6S5*Z2S*PRICLS5(JL)/
     &     (1.+Z6S5*Z2S5)**2
          PCFH5(JL) = ZCDNH5*(1.-(Z3B*PRICLS5(JL))/(1.+Z6S5*Z2S5))
          Z7S  = Z3B*RKAP*RKAP*(ZCDNQ *ZCQ5 + ZCDNQ5*ZCQ)
          Z7S5 = Z3B*RKAP*RKAP* ZCDNQ5*ZCQ5
          PCFQ (JL) = ZCDNQ *(1.-(Z3B*PRICLS5(JL))/(1.+Z7S5*Z2S5)) -
     &     ZCDNQ5*PRICLS(JL)*Z3B/(1.+Z7S5*Z2S5) +
     &     ZCDNQ5*Z3B*Z2S5*Z7S*PRICLS5(JL)/
     &     (1.+Z6S5*Z2S5)**2 +
     &     ZCDNQ5*Z3B*Z7S5*Z2S*PRICLS5(JL)/
     &     (1.+Z7S5*Z2S5)**2
          PCFQ5(JL) = ZCDNQ5*(1.-(Z3B*PRICLS5(JL))/(1.+Z7S5*Z2S5))
        ENDIF

        ZAUX1  = ((ZCONS12*PAPHM1(JL,KLEV+1))*
     &   (PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV)))-
     &   (ZCONS12*PAPHM15(JL,KLEV+1))*
     &   ((RETV*PQM1(JL,KLEV))*PTM15(JL,KLEV)+
     &   (1.+RETV*PQM15(JL,KLEV))*PTM1(JL,KLEV)))/
     &   (PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV)))**2
        ZAUX15 = (ZCONS12*PAPHM15(JL,KLEV+1))/
     &   (PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV)))
        ZUABS  = ZDU2(JL)/(2.*SQRT(ZDU25(JL)))
        ZUABS5 =              SQRT(ZDU25(JL))

        ZAUX2  = RKAP**2*(ZUABS*ZAUX15+ZUABS5*ZAUX1)
        ZAUX25 = RKAP**2*ZAUX15*ZUABS5
        PCFM (JL) = PCFM(JL)*ZAUX25+PCFM5(JL)*ZAUX2
        PCFM5(JL) = ZAUX25*PCFM5(JL)
        PCFH (JL) = PCFH(JL)*ZAUX25+PCFH5(JL)*ZAUX2
        PCFH5(JL) = ZAUX25*PCFH5(JL)
        PCFQ (JL) = PCFQ(JL)*ZAUX25+PCFQ5(JL)*ZAUX2
        PCFQ5(JL) = ZAUX25*PCFQ5(JL)

!             ARRAY'S NEEDED BY *VDFT2M*

        PCDN (JL) = -2.*RKAP*RKAP*ZXLNM (JL)/ZXLNM5(JL)**3
        PCDN5(JL) =         (RKAP/ZXLNM5(JL))**2

      ENDDO

      IF (.NOT.LEKPERT) THEN
        PCFM (:) = 0.
        PCFH (:) = 0.
        PCFQ (:) = 0.
      ENDIF  

      RETURN
      END SUBROUTINE VDFEXCSTL



