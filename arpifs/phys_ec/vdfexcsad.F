#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE VDFEXCSAD (KIDIA,KFDIA,KLON,KLEV,PTMST,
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

!**   *VDFEXCSAD* - DETERMINES THE EXCHANGE COEFFICIENTS BETWEEN THE
!                   SURFACE AND THE LOWEST MODEL LEVEL WITH HELP OF
!                   STABILITY AS FUNCTION OF RICHARDSON NUMBER.
!                   (Adjoint)

!     J.F. MAHFOUF                E.C.M.W.F.    07/02/96


!     PURPOSE
!     -------

!     DETERMINE EXCHANGE COEFFICIENTS BETWEEN THE SURFACE AND THE
!     LOWEST MODEL LEVEL

!     INTERFACE
!     ---------

!     *VDFEXCS2AD* IS CALLED BY *VDFMAINAD*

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


!------------------------------------------------------------------------

!*                ------- TRAJECTORY COMPUTATIONS ---------

!------------------------------------------------------------------------


!*       2.   COMPUTATION OF BASIC QUANTITIES
!             ----------- -- ----- ----------


      DO JL = KIDIA, KFDIA

!             (W*)**2, WIND SHEAR, RICHARDSON NUMBER,

        IF (PBUOM5(JL).LE.0.) THEN
          ZWST25 = 0.
        ELSE
          ZWST25 = (ZIPBL*PBUOM5(JL))**ZCON2
        ENDIF
        Z1S5 = PUM15(JL,KLEV)**2+PVM15(JL,KLEV)**2+ZWST25
        IF (REPDU2.GE.Z1S5) THEN
          ZDU25(JL) = REPDU2
        ELSE
          ZDU25(JL) = Z1S5
        ENDIF
        ZDRORO5 = (2.*(PCPTGZ5(JL)-PCPTS5(JL)))/
     &   (PCPTGZ5(JL)+PCPTS5(JL)-PGEOM15(JL,KLEV))-
     &   ZCON1*(PQM15(JL,KLEV)-PQSAM5(JL))
        PRICLS5(JL) = (PGEOM15(JL,KLEV)*ZDRORO5)/ZDU25(JL)

!             COMMON FACTORS IN NEUTRAL FORMULAE AND
!             DRAG COEFFICIENTS.

        ZNLEV5(JL) = PGEOM15(JL,KLEV)/RG+PZ0MM5(JL)
        Z1DZ0M5(JL) = ZNLEV5(JL)/PZ0MM5(JL)
        Z1DZ0H5(JL) = ZNLEV5(JL)/PZ0HM5(JL)
        Z1DZ0Q5(JL) = ZNLEV5(JL)/PZ0QM5(JL)
        ZXLNM5(JL) = LOG(Z1DZ0M5(JL))
        ZXLNH5(JL) = LOG(Z1DZ0H5(JL))
        ZXLNQ5(JL) = LOG(Z1DZ0Q5(JL))

        ZCDNH5 = 1./(ZXLNM5(JL)*ZXLNH5(JL))
        ZCDNQ5 = 1./(ZXLNM5(JL)*ZXLNQ5(JL))
        ZCDNM5 = 1./(ZXLNM5(JL)*ZXLNM5(JL))

!          PARAMETERS DEPENDING ON RATIO OF ROUGHNESS LENGTHS

        ZCM5 = ZC*SQRT(Z1DZ0M5(JL))
        ZCH5 = ZC*SQRT(Z1DZ0H5(JL))
        ZCQ5 = ZC*SQRT(Z1DZ0Q5(JL))

!           STABILITY FUNCTIONS 

        IF (PRICLS5(JL).GE.0) THEN
          Z2S5 = SQRT(1.+ZD*PRICLS5(JL))
          PCFM5(JL) = ZCDNM5/(1. + Z2B*PRICLS5(JL)/Z2S5)
          PCFH5(JL) = ZCDNH5/(1. + Z3B*PRICLS5(JL)*Z2S5)
          PCFQ5(JL) = ZCDNQ5/(1. + Z3B*PRICLS5(JL)*Z2S5)
        ELSE
          Z2S5 = SQRT(-PRICLS5(JL))
          Z5S5 = Z3B*RKAP*RKAP*ZCDNM5*ZCM5
          PCFM5(JL) = ZCDNM5*(1.-(Z2B*PRICLS5(JL))/(1.+Z5S5*Z2S5))
          Z6S5 = Z3B*RKAP*RKAP*ZCDNH5*ZCH5
          PCFH5(JL) = ZCDNH5*(1.-(Z3B*PRICLS5(JL))/(1.+Z6S5*Z2S5))
          Z7S5 = Z3B*RKAP*RKAP*ZCDNQ5*ZCQ5
          PCFQ5(JL) = ZCDNQ5*(1.-(Z3B*PRICLS5(JL))/(1.+Z7S5*Z2S5))
        ENDIF

        ZAUX15 = (ZCONS12*PAPHM15(JL,KLEV+1))/
     &   (PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV)))
        ZUABS5 = SQRT(ZDU25(JL))
        ZAUX25 = ZUABS5*ZAUX15*RKAP**2

        ZCFM5 = PCFM5(JL)
        PCFM5(JL) = ZAUX25*PCFM5(JL)
        ZCFH5 = PCFH5(JL)
        PCFH5(JL) = ZAUX25*PCFH5(JL)
        ZCFQ5 = PCFQ5(JL)
        PCFQ5(JL) = ZAUX25*PCFQ5(JL)

!             ARRAY'S NEEDED BY *VDFT2M*

        PCDN5(JL) = (RKAP/ZXLNM5(JL))**2

!------------------------------------------------------------------------

!*                ------- ADJOINT COMPUTATIONS ---------

!------------------------------------------------------------------------

!*                          INITIALISATIONS
!                           ---------------

        ZXLNQ  (JL) = 0.
        ZXLNH  (JL) = 0.
        ZXLNM  (JL) = 0.
        ZDU2   (JL) = 0.
        Z1DZ0Q (JL) = 0.
        Z1DZ0H (JL) = 0.
        Z1DZ0M (JL) = 0.
        ZNLEV  (JL) = 0.
         
        ZAUX2  = 0.
        ZUABS  = 0.
        ZAUX1  = 0.
        ZCDNQ  = 0.
        Z7S    = 0.
        Z2S    = 0.
        ZCQ    = 0.
        ZCDNH  = 0.
        Z6S    = 0.
        ZCH    = 0.
        ZCDNM  = 0.
        Z5S    = 0.
        ZCM    = 0.
        ZWST2  = 0.
        Z1S    = 0.
        ZDRORO = 0.

        IF (.NOT.LEKPERT) THEN
          PCFM(JL) = 0.
          PCFH(JL) = 0.
          PCFQ(JL) = 0.
        ENDIF

!             ARRAY'S NEEDED BY *VDFT2M*

        ZXLNM(JL) = ZXLNM(JL) - 2.*RKAP**2*PCDN(JL)/ZXLNM5(JL)**3
        PCDN(JL)  = 0.

!             STABILITY FUNCTIONS 

        ZAUX2 =  ZAUX2 + PCFQ(JL)*ZCFQ5
        PCFQ(JL) = ZAUX25*PCFQ(JL) 
        ZAUX2 =  ZAUX2 + PCFH(JL)*ZCFH5
        PCFH(JL) = ZAUX25*PCFH(JL) 
        ZAUX2 =  ZAUX2 + PCFM(JL)*ZCFM5
        PCFM(JL) = ZAUX25*PCFM(JL) 

        ZUABS = ZUABS + ZAUX2*ZAUX15*RKAP**2
        ZAUX1 = ZAUX1 + ZAUX2*ZUABS5*RKAP**2
        ZAUX2 = 0.

        ZDU2 (JL) = ZDU2(JL) + ZUABS/(2.*SQRT(ZDU25(JL)))
        ZUABS =0.

        PAPHM1 (JL,KLEV+1) = PAPHM1 (JL,KLEV+1) + ZCONS12*ZAUX1/
     &   (PTM15(JL,KLEV)   *(1.+RETV*PQM15(JL,KLEV)))
        PTM1 (JL,KLEV) = PTM1 (JL,KLEV) - ZCONS12*ZAUX1*
     &   PAPHM15(JL,KLEV+1)/
     &   (PTM15(JL,KLEV)**2*(1.+RETV*PQM15(JL,KLEV)))
        PQM1 (JL,KLEV) = PQM1 (JL,KLEV) - ZCONS12*ZAUX1*RETV*
     &   PAPHM15(JL,KLEV+1)/
     &   (PTM15(JL,KLEV)   *(1.+RETV*PQM15(JL,KLEV))**2)
        ZAUX1 = 0.
        IF (PRICLS5(JL).LT.0) THEN
          ZCDNQ = ZCDNQ + PCFQ(JL)*(1.-(Z3B*PRICLS5(JL))/
     &     (1.+Z7S5*Z2S5))
          PRICLS (JL) = PRICLS (JL) - ZCDNQ5*Z3B*PCFQ(JL)/
     &     (1.+Z7S5*Z2S5)
          Z7S = Z7S + ZCDNQ5*Z3B*Z2S5*PCFQ(JL)*PRICLS5(JL)/
     &     (1.+Z7S5*Z2S5)**2
          Z2S = Z2S + ZCDNQ5*Z3B*Z7S5*PCFQ(JL)*PRICLS5(JL)/ 
     &     (1.+Z7S5*Z2S5)**2
          PCFQ(JL) = 0.
          ZCDNQ = ZCDNQ + Z3B*RKAP*RKAP*Z7S*ZCQ5
          ZCQ = ZCQ + Z3B*RKAP*RKAP*Z7S*ZCDNQ5 
          Z7S = 0.
          ZCDNH = ZCDNH + PCFH(JL)*(1.-(Z3B*PRICLS5(JL))/
     &     (1.+Z6S5*Z2S5))
          PRICLS (JL) = PRICLS (JL) - ZCDNH5*Z3B*PCFH(JL)/
     &     (1.+Z6S5*Z2S5)
          Z6S = Z6S + ZCDNH5*Z3B*Z2S5*PCFH(JL)*PRICLS5(JL)/
     &     (1.+Z6S5*Z2S5)**2
          Z2S = Z2S + ZCDNH5*Z3B*Z6S5*PCFH(JL)*PRICLS5(JL)/ 
     &     (1.+Z6S5*Z2S5)**2
          PCFH(JL) = 0.
          ZCDNH = ZCDNH + Z3B*RKAP*RKAP*Z6S*ZCH5
          ZCH = ZCH + Z3B*RKAP*RKAP*Z6S*ZCDNH5 
          Z6S = 0.
          ZCDNM = ZCDNM + PCFM(JL)*(1.-(Z2B*PRICLS5(JL))/
     &     (1.+Z5S5*Z2S5))
          PRICLS (JL) = PRICLS (JL) - ZCDNM5*Z2B*PCFM(JL)/
     &     (1.+Z5S5*Z2S5)
          Z5S = Z5S + ZCDNM5*Z2B*Z2S5*PCFM(JL)*PRICLS5(JL)/
     &     (1.+Z5S5*Z2S5)**2
          Z2S = Z2S + ZCDNM5*Z2B*Z5S5*PCFM(JL)*PRICLS5(JL)/
     &     (1.+Z5S5*Z2S5)**2
          PCFM(JL) = 0.
          ZCDNM = ZCDNM + Z3B*RKAP*RKAP*Z5S*ZCM5
          ZCM = ZCM + Z3B*RKAP*RKAP*Z5S*ZCDNM5 
          Z5S = 0.

!  Threshold for minimum Richardson number

          PRICLS (JL) = PRICLS (JL) - 
     &     Z2S/(2.*SQRT(MAX(-PRICLS5(JL),ZRIMIN)))
          Z2S = 0.
        ELSE
          ZCDNQ = ZCDNQ + PCFQ(JL)/(1. + Z3B*PRICLS5(JL)*Z2S5)
          Z2S = Z2S - PCFQ(JL)*ZCDNQ5*Z3B*PRICLS5(JL)/
     &     (1. + Z3B*PRICLS5(JL)*Z2S5)**2
          PRICLS (JL) = PRICLS (JL) - PCFQ(JL)*ZCDNQ5*Z3B*Z2S5/
     &     (1. + Z3B*PRICLS5(JL)*Z2S5)**2
          PCFQ (JL) = 0.    
          ZCDNH = ZCDNH + PCFH(JL)/(1. + Z3B*PRICLS5(JL)*Z2S5)
          Z2S = Z2S - PCFH(JL)*ZCDNH5*Z3B*PRICLS5(JL)/
     &     (1. + Z3B*PRICLS5(JL)*Z2S5)**2
          PRICLS (JL) = PRICLS (JL) - PCFH(JL)*ZCDNH5*Z3B*Z2S5/
     &     (1. + Z3B*PRICLS5(JL)*Z2S5)**2
          PCFH (JL) = 0.    
          ZCDNM = ZCDNM + PCFM(JL)/(1. + Z2B*PRICLS5(JL)/Z2S5)
          Z2S = Z2S + PCFM(JL)*ZCDNM5*Z2B*PRICLS5(JL)/Z2S5**2/
     &     (1. + Z2B*PRICLS5(JL)/Z2S5)**2
          PRICLS (JL) = PRICLS (JL) - PCFM(JL)*ZCDNM5*Z2B/Z2S5/
     &     (1. + Z2B*PRICLS5(JL)/Z2S5)**2
          PCFM (JL) = 0.    
          PRICLS (JL) = PRICLS (JL) + Z2S*ZD/
     &     (2.*SQRT(1.+ZD*PRICLS5(JL)))
          Z2S = 0.
        ENDIF

!          PARAMETERS DEPENDING ON RATIO OF ROUGHNESS LENGTHS

        Z1DZ0Q (JL) = Z1DZ0Q (JL) + ZC*ZCQ/(2.*SQRT(Z1DZ0Q5(JL)))
        ZCQ = 0.
        Z1DZ0H (JL) = Z1DZ0H (JL) + ZC*ZCH/(2.*SQRT(Z1DZ0H5(JL)))
        ZCH = 0.
        Z1DZ0M (JL) = Z1DZ0M (JL) + ZC*ZCM/(2.*SQRT(Z1DZ0M5(JL)))
        ZCM = 0.

!             COMMON FACTORS IN NEUTRAL FORMULAE AND
!             DRAG COEFFICIENTS.

        ZXLNM (JL) = ZXLNM (JL) - ZCDNM/(ZXLNM5(JL)**2*ZXLNM5(JL)) 
        ZXLNM (JL) = ZXLNM (JL) - ZCDNM/(ZXLNM5(JL)*ZXLNM5(JL)**2)
        ZCDNM = 0.
        ZXLNM (JL) = ZXLNM (JL) - ZCDNQ/(ZXLNM5(JL)**2*ZXLNQ5(JL)) 
        ZXLNQ (JL) = ZXLNQ (JL) - ZCDNQ/(ZXLNM5(JL)*ZXLNQ5(JL)**2)
        ZCDNQ = 0.
        ZXLNM (JL) = ZXLNM (JL) - ZCDNH/(ZXLNM5(JL)**2*ZXLNH5(JL)) 
        ZXLNH (JL) = ZXLNH (JL) - ZCDNH/(ZXLNM5(JL)*ZXLNH5(JL)**2)
        ZCDNH = 0.

        Z1DZ0Q (JL) = Z1DZ0Q (JL) + ZXLNQ(JL)/Z1DZ0Q5(JL)
        ZXLNQ (JL) = 0.
        Z1DZ0H (JL) = Z1DZ0H (JL) + ZXLNH(JL)/Z1DZ0H5(JL)
        ZXLNH (JL) = 0.
        Z1DZ0M (JL) = Z1DZ0M (JL) + ZXLNM(JL)/Z1DZ0M5(JL)
        ZXLNM (JL) = 0.
        ZNLEV(JL) =  ZNLEV(JL)  + Z1DZ0Q(JL)/PZ0QM5(JL)
        PZ0QM(JL) =  PZ0QM(JL)  - Z1DZ0Q(JL)*ZNLEV5(JL)/PZ0QM5(JL)**2
        Z1DZ0Q(JL) = 0.
        ZNLEV(JL) =  ZNLEV(JL)  + Z1DZ0H(JL)/PZ0HM5(JL)
        PZ0HM(JL) =  PZ0HM(JL)  - Z1DZ0H(JL)*ZNLEV5(JL)/PZ0HM5(JL)**2
        Z1DZ0H(JL) = 0.
        ZNLEV(JL) =  ZNLEV(JL)  + Z1DZ0M(JL)/PZ0MM5(JL)
        PZ0MM(JL) =  PZ0MM(JL)  - Z1DZ0M(JL)*ZNLEV5(JL)/PZ0MM5(JL)**2
        Z1DZ0M(JL) = 0.
        PGEOM1 (JL,KLEV)  = PGEOM1 (JL,KLEV) + ZNLEV(JL)/RG
        PZ0MM (JL) = PZ0MM (JL) + ZNLEV(JL)
        ZNLEV (JL) = 0.

!             (W*)**2, WIND SHEAR, RICHARDSON NUMBER,

        ZDRORO = ZDRORO + PGEOM15(JL,KLEV)*PRICLS(JL)/ZDU25(JL)
        PGEOM1(JL,KLEV) = PGEOM1(JL,KLEV) + PRICLS(JL)*ZDRORO5/
     &   ZDU25(JL)    
        ZDU2(JL) = ZDU2(JL) - PGEOM15(JL,KLEV)*ZDRORO5*PRICLS(JL)/
     &   ZDU25(JL)**2    
        PRICLS(JL) = 0.
        PQM1 (JL,KLEV) = PQM1 (JL,KLEV) - ZCON1*ZDRORO
        PQSAM (JL) = PQSAM (JL) + ZCON1*ZDRORO
        PGEOM1 (JL,KLEV) = PGEOM1 (JL,KLEV) + ZDRORO*
     &   (2.*(PCPTGZ5(JL)-PCPTS5(JL)))/
     &   (PCPTGZ5(JL)+PCPTS5(JL)-PGEOM15(JL,KLEV))**2 
        PCPTGZ (JL) = PCPTGZ (JL) + ZDRORO*
     &   2.*(2.*PCPTS5(JL)-PGEOM15(JL,KLEV))/
     &   (PCPTGZ5(JL)+PCPTS5(JL)-PGEOM15(JL,KLEV))**2 
        PCPTS  (JL) = PCPTS  (JL) - ZDRORO*           
     &   2.*(2.*PCPTGZ5(JL)-PGEOM15(JL,KLEV))/   
     &   (PCPTGZ5(JL)+PCPTS5(JL)-PGEOM15(JL,KLEV))**2 
        ZDRORO = 0.
        IF (REPDU2.GE.Z1S5) THEN
          ZDU2 (JL) = 0.
        ELSE
          Z1S = Z1S + ZDU2 (JL)
          ZDU2 (JL) = 0.
        ENDIF
        PUM1 (JL,KLEV) = PUM1 (JL,KLEV) + 2.*Z1S*PUM15(JL,KLEV)
        PVM1 (JL,KLEV) = PVM1 (JL,KLEV) + 2.*Z1S*PVM15(JL,KLEV)
        ZWST2 = ZWST2 + Z1S
        Z1S = 0.
        IF (PBUOM5(JL).LE.0.) THEN
          ZWST2 = 0.
        ELSE
          PBUOM (JL) = PBUOM (JL) + ZWST2*ZCON2*ZIPBL*
     &     (ZIPBL*PBUOM5(JL))**(ZCON2-1.)
          ZWST2 = 0.
        ENDIF
      ENDDO
      RETURN
      END SUBROUTINE VDFEXCSAD



