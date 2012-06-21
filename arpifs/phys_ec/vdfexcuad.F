#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE VDFEXCUAD (KIDIA, KFDIA, KLON, KLEV, PTMST,
     &                      PZ0MM5 ,
     &                      PUM15  ,PVM15  ,PTM15  ,PQM15 , 
     &                      PAPHM15,PGEOM15,PCPTGZ5,PCFM5 ,PCFH5, 
     &                      PZ0MM  , 
     &                      PUM1   ,PVM1   ,PTM1   ,PQM1 , 
     &                      PAPHM1 ,PGEOM1 ,PCPTGZ ,PCFM ,PCFH)
!     ------------------------------------------------------------------

!**   *VDFEXCUAD* - DETERMINES THE EXCHANGE COEFFICIENTS BETWEEN THE
!                   UPPER MODEL LEVELS WITH STABILITY AS A FUNCTION OF
!                   RICHARDSON NUMBER
!                   (Adjoint)

!     J.F. MAHFOUF         E.C.M.W.F.    09/02/96


!     PURPOSE
!     -------

!     DETERMINE EXCHANGE COEFFICIENTS BETWEEN THE UPPER MODEL LEVELS

!     INTERFACE
!     ---------

!     *VDFEXCUAD* IS CALLED BY *VDFMAINAD*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET



!     INPUT PARAMETERS (REAL):

!     *PUM15*        X-VELOCITY COMPONENT AT T-1  (Trajectory)
!     *PVM15*        Y-VELOCITY COMPONENT AT T-1  (Trajectory)
!     *PTM15*        TEMPERATURE AT T-1           (Trajectory)
!     *PQM15*        SPECIFIC HUMUDITY AT T-1     (Trajectory)
!     *PAPHM15*      PRESSURE AT T-1              (Trajectory)
!     *PGEOM15*      GEOPOTENTIAL AT T-1          (Trajectory)
!     *PCPTGZ5*      DRY STATIC ENERGY            (Trajectory)

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PGEOM1*       GEOPOTENTIAL AT T-1
!     *PCPTGZ*       DRY STATIC ENERGY


!     OUTPUT PARAMETERS (REAL):

!     *PCFM5*        PROP. TO EXCH. COEFF. FOR MOMENTUM     (Trajectory)
!     *PCFH5*        PROP. TO EXCH. COEFF. FOR HEAT         (Trajectory)
!                    (ONLY PCFM(*,1:KLEV-1) AND
!                          PCFH(*,1:KLEV-1) ARE COMPUTED)
!     *PCFM*         PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT     (C-STAR IN DOC.)
!                    (ONLY PCFM(*,1:KLEV-1) AND
!                          PCFH(*,1:KLEV-1) ARE COMPUTED)


!     METHOD
!     ------

!     SEE DOCUMENTATION

!     THE EXCHANGE COEFFICIENTS ARE EXPRESSED ACCORDING TO 
!     LOUIS et al. (1982) PROPOSAL.
!     THE MIXING LENGTH IS EXPRESSED FROM BLACKADAR (1962)
!     BUT IS REDUCED IN FREE ATMOSPHERE

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RD       ,RETV
      USE YOETHF   , ONLY : RVTMP2
      USE YOEVDF   , ONLY : RLAM     ,RKAP     ,RVDIFTS  ,REPDU2
      USE YOEPHLI  , ONLY : RLPCC    ,RLPMIXL  ,RLPBETA
      USE YOPHNC   , ONLY : LEKPERT

      REAL   PZ0MM5(KLON)
      REAL   PUM15(KLON,KLEV) ,PVM15(KLON,KLEV)   , PTM15(KLON,KLEV),
     &       PQM15(KLON,KLEV) ,PAPHM15(KLON,KLEV+1),PGEOM15(KLON,KLEV),
     &       PCPTGZ5(KLON,KLEV)
      REAL   PCFM5(KLON,KLEV)  ,PCFH5(KLON,KLEV)

      REAL   PZ0MM(KLON)
      REAL   PUM1(KLON,KLEV) ,PVM1(KLON,KLEV)   , PTM1(KLON,KLEV),
     &       PQM1(KLON,KLEV) ,PAPHM1(KLON,KLEV+1),PGEOM1(KLON,KLEV),
     &       PCPTGZ(KLON,KLEV)
      REAL   PCFM(KLON,KLEV)  ,PCFH(KLON,KLEV)
!*            LOCAL STORAGE
!             ----- -------

      LOGICAL LLDONE(KLON), LO
      
      REAL    ZRI5(KLON),ZDU25(KLON),ZMGEOM5(KLON)
      REAL    ZRI (KLON),ZDU2 (KLON),ZMGEOM (KLON)

!            EXTRA LOCAL STORAGE FOR TRAJECTORY
!            ----------------------------------

      REAL ZDU255    (KLON,KLEV), ZDRORO55 (KLON,KLEV),
     &     ZMGEOM55  (KLON,KLEV), ZRI55    (KLON,KLEV), 
     &     Z2GEOMF55 (KLON,KLEV), ZLIM55   (KLON,KLEV),
     &     ZLIM255   (KLON,KLEV), ZALM255  (KLON,KLEV),
     &     ZALH255   (KLON,KLEV), ZCFNC155 (KLON,KLEV),
     &     ZCFNC55   (KLON,KLEV), ZSCF55   (KLON,KLEV),
     &     Z1S55     (KLON,KLEV), Z2S55    (KLON,KLEV),
     &     Z3S55     (KLON,KLEV), Z4S55    (KLON,KLEV),
     &     Z5S55     (KLON,KLEV), Z6S55    (KLON,KLEV),
     &     ZZI55     (KLON,KLEV), ZZI255   (KLON,KLEV)


!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


      ZTPFAC1 = RVDIFTS

      ZCONS2 = (0.5*RKAP)/RG
      ZCONS3 = 1./RLAM
      ZCONS10 = (ZTPFAC1*PTMST*RG**2)/(0.5*RD)
      ZCONS23 = ZCONS2*ZCONS3
      ZCON1 = RVTMP2-RETV
      ZRIMIN = 1.E-3

      ZCD = 1.
      ZCB = 5.
      ZCC = RLPCC
      ZCONS4 = 1./(RLAM*SQRT(1.5*ZCD))
      ZCONS8 = 2.*ZCB
      ZCONS9 = 3.*ZCB
      ZCONS11 = (3.*ZCB*ZCC)/SQRT(27.)
      ZUMBETA = 1. - RLPBETA
      ZCONS24 = ZCONS2*ZCONS4
      ZCONSHG = 2.*RG
      ZHLM  = ZCONSHG*RLPMIXL
      ZHLM2 = ZHLM*ZHLM

      ILEVM1 = -1+KLEV
!     ------------------------------------------------------------------

!        3. VERTICAL LOOP
!           -------- ----


!--------------------------------------------------------------------------

!*                 ------ TRAJECTORY COMPUTATIONS --------

!--------------------------------------------------------------------------  

!***  
      DO JK = ILEVM1, 1, -1
!***

        DO JL = KIDIA, KFDIA
          PCFM5(JL,JK) = 0.
          PCFH5(JL,JK) = 0.
        ENDDO

        DO JL = KIDIA, KFDIA

!*          COMPUTE RI-NUMBER

          Z1S5 = (PUM15(JL,JK)-PUM15(JL,JK+1))**2+
     &     (PVM15(JL,JK)-PVM15(JL,JK+1))**2
          Z1S55 (JL,JK) = Z1S5
          IF (REPDU2.GE.Z1S5) THEN
            ZDU25(JL) = REPDU2
          ELSE
            ZDU25(JL) = Z1S5
          ENDIF
          ZDU255 (JL,JK) = ZDU25(JL)
          ZDRORO5 = 2.*(PCPTGZ5(JL,JK)-PCPTGZ5(JL,JK+1))/
     &     (PCPTGZ5(JL,JK)+PCPTGZ5(JL,JK+1)-PGEOM15(JL,JK)-
     &     PGEOM15(JL,JK+1))-
     &     ZCON1*(PQM15(JL,JK)-PQM15(JL,JK+1))
          ZDRORO55 (JL,JK) = ZDRORO5 
          ZMGEOM5(JL) = PGEOM15(JL,JK)-PGEOM15(JL,JK+1)
          ZMGEOM55 (JL,JK) = ZMGEOM5 (JL)
          ZRI5(JL) = ZMGEOM5(JL)*ZDRORO5/ZDU25(JL)
          ZRI55 (JL,JK) = ZRI5(JL)
        ENDDO

        DO JL = KIDIA, KFDIA

!          COMMON FACTORS FOR STABLE AND UNSTABLE

          Z2GEOMF5 =
     &     PGEOM15(JL,JK)+PGEOM15(JL,JK+1)+ZCONSHG*PZ0MM5(JL)
          Z2GEOMF55 (JL,JK) = Z2GEOMF5
          ZLIM5 = RLPBETA+ZUMBETA/(1.+(Z2GEOMF5*Z2GEOMF5)/ZHLM2)
          ZLIM55 (JL,JK) = ZLIM5
          ZLIM25 = ZLIM5*ZLIM5
          ZLIM255 (JL,JK) = ZLIM25
          ZALM25 =
     &     ZLIM25*((ZCONS2*Z2GEOMF5)/(1.+ZCONS23*Z2GEOMF5))**2
          ZALM255(JL,JK) = ZALM25
          ZALH25 =
     &     ZLIM25*((ZCONS2*Z2GEOMF5)/(1.+ZCONS24*Z2GEOMF5))**2
          ZALH255(JL,JK) = ZALH25 
          ZCFNC15 =
     &     (ZCONS10*PAPHM15(JL,JK+1))/(ZMGEOM5(JL)*
     &     (PTM15(JL,JK)*(1.+RETV*PQM15(JL,JK))+PTM15(JL,JK+1)*
     &     (1.+RETV*PQM15(JL,JK+1))))
          ZCFNC155 (JL,JK) = ZCFNC15
          ZCFNC5 = RG*ZCFNC15*SQRT(ZDU25(JL))/ZMGEOM5(JL)
          ZCFNC55(JL,JK) = ZCFNC5

!         DIMENSIONLESS COEFFICIENTS MULTIPLIED BY PRESSURE
!         THICKNESSES FOR MOMENTUM AND HEAT EXCHANGE.

          IF (ZRI5(JL).GE.0.) THEN
            ZSCF5 = SQRT(1.+ZCD*ZRI5(JL))
            ZSCF55(JL,JK) = ZSCF5
            PCFM5(JL,JK) = (ZCFNC5*ZALM25)/(1.+ZCONS8*ZRI5(JL)/ZSCF5)
            PCFH5(JL,JK) = (ZCFNC5*ZALH25)/(1.+ZCONS9*ZRI5(JL)*ZSCF5)
          ELSE
            ZZI5 = ZCONSHG/Z2GEOMF5
            ZZI55 (JL,JK) = ZZI5
            ZZI25 = ZZI5*ZZI5
            ZZI255 (JL,JK) = ZZI25
            Z2S5 = SQRT(-ZRI5(JL))
            Z2S55 (JL,JK) = Z2S5
            Z3S5 = ZCONS11*ZALM25*ZZI25
            Z3S55 (JL,JK) = Z3S5
            Z4S5 = ZCONS11*ZALH25*ZZI25
            Z4S55 (JL,JK) = Z4S5
            Z5S5 = ZCFNC5*ZALM25
            Z5S55 (JL,JK) = Z5S5
            PCFM5(JL,JK) = Z5S5*(1.-(ZCONS8*ZRI5(JL))/(1.+Z3S5*Z2S5))
            Z6S5 = ZCFNC5*ZALH25
            Z6S55 (JL,JK) = Z6S5
            PCFH5(JL,JK) = Z6S5*(1.-(ZCONS9*ZRI5(JL))/(1.+Z4S5*Z2S5))
          ENDIF

        ENDDO

!***  
      ENDDO
!***  
!--------------------------------------------------------------------------

!*                 ------ ADJOINT COMPUTATIONS --------

!--------------------------------------------------------------------------  

      DO JL=KIDIA,KFDIA
        ZRI (JL) = 0.
        ZMGEOM (JL) = 0.
        ZDU2 (JL) = 0.
      ENDDO  

      IF (.NOT.LEKPERT) THEN 
        PCFM (:,:) = 0.
        PCFH (:,:) = 0.
      ENDIF     

!***  
      DO JK = 1,ILEVM1 
!***
        DO JL = KIDIA, KFDIA


!         INITIALISATIONS OF LOCAL VARIABLES


          ZCFNC   = 0.
          ZALH2   = 0.
          ZSCF    = 0.        
          ZALM2   = 0.
          Z6S     = 0.
          Z4S     = 0.
          Z3S     = 0.
          Z2S     = 0.
          Z5S     = 0.
          ZZI2    = 0.  
          ZZI     = 0.
          Z2GEOMF = 0.
          ZCFNC1  = 0. 
          ZLIM    = 0.
          ZLIM2   = 0.


!         DIMENSIONLESS COEFFICIENTS MULTIPLIED BY PRESSURE
!         THICKNESSES FOR MOMENTUM AND HEAT EXCHANGE.

          IF (ZRI55(JL,JK).GE.0.) THEN
            ZCFNC = ZCFNC + PCFH(JL,JK)*ZALH255(JL,JK)/
     &       (1. + ZCONS9*ZRI55(JL,JK)*ZSCF55(JL,JK))
            ZALH2 = ZALH2 + PCFH(JL,JK)*ZCFNC55(JL,JK)/
     &       (1. + ZCONS9*ZRI55(JL,JK)*ZSCF55(JL,JK))
            ZRI(JL) = ZRI(JL) - PCFH(JL,JK)*ZCFNC55(JL,JK)*
     &       ZALH255(JL,JK)*ZCONS9*ZSCF55(JL,JK)/
     &       (1.+ZCONS9*ZRI55(JL,JK)*ZSCF55(JL,JK))**2
            ZSCF = ZSCF - PCFH(JL,JK)*ZCFNC55(JL,JK)*ZALH255(JL,JK)*
     &       ZCONS9*ZRI55(JL,JK)/
     &       (1. + ZCONS9*ZRI55(JL,JK)*ZSCF55(JL,JK))**2
            PCFH(JL,JK) = 0.
            ZCFNC = ZCFNC + PCFM(JL,JK)*ZALM255(JL,JK)/
     &       (1.+ZCONS8*ZRI55(JL,JK)/ZSCF55(JL,JK))
            ZALM2 = ZALM2 + PCFM(JL,JK)*ZCFNC55(JL,JK)/
     &       (1.+ZCONS8*ZRI55(JL,JK)/ZSCF55(JL,JK))
            ZRI (JL) = ZRI (JL) - PCFM(JL,JK)*ZCFNC55(JL,JK)*
     &       ZALM255(JL,JK)*ZCONS8/ZSCF55(JL,JK)/
     &       (1.+ZCONS8*ZRI55(JL,JK)/ZSCF55(JL,JK))**2
            ZSCF = ZSCF + PCFM(JL,JK)*ZCFNC55(JL,JK)*
     &       ZALM255(JL,JK)*ZCONS8*ZRI55(JL,JK)/
     &       (ZSCF55(JL,JK)+ZCONS8*ZRI55(JL,JK))**2
            PCFM(JL,JK) = 0.                           
            ZRI (JL) = ZRI (JL) + ZSCF*ZCD/
     &       (2.*SQRT(1.+ZCD*ZRI55(JL,JK)))
          ELSE
            Z6S = Z6S + PCFH(JL,JK)*(1.-(ZCONS9*ZRI55(JL,JK))/
     &       (1.+Z4S55(JL,JK)*Z2S55(JL,JK))) 
            ZRI (JL) = ZRI (JL) - PCFH(JL,JK)*Z6S55(JL,JK)*ZCONS9/
     &       (1.+Z4S55(JL,JK)*Z2S55(JL,JK))
            Z4S = Z4S + PCFH(JL,JK)*Z6S55(JL,JK)*ZCONS9*Z2S55(JL,JK)*
     &       ZRI55(JL,JK)/(1.+Z4S55(JL,JK)*Z2S55(JL,JK))**2
            Z2S = Z2S + PCFH(JL,JK)*Z6S55(JL,JK)*ZCONS9*Z4S55(JL,JK)*
     &       ZRI55(JL,JK)/(1.+Z4S55(JL,JK)*Z2S55(JL,JK))**2
            PCFH(JL,JK) = 0.
            ZALH2 = ZALH2 + ZCFNC55(JL,JK)*Z6S
            ZCFNC = ZCFNC + ZALH255(JL,JK)*Z6S
            Z5S = Z5S + PCFM(JL,JK)*(1.-(ZCONS8*ZRI55(JL,JK))/
     &       (1.+Z3S55(JL,JK)*Z2S55(JL,JK))) 
            ZRI (JL) = ZRI (JL) - PCFM(JL,JK)*Z5S55(JL,JK)*ZCONS8/
     &       (1.+Z3S55(JL,JK)*Z2S55(JL,JK))
            Z3S = Z3S + PCFM(JL,JK)*Z5S55(JL,JK)*ZCONS8*Z2S55(JL,JK)*
     &       ZRI55(JL,JK)/(1.+Z3S55(JL,JK)*Z2S55(JL,JK))**2
            Z2S = Z2S + PCFM(JL,JK)*Z5S55(JL,JK)*ZCONS8*Z3S55(JL,JK)*
     &       ZRI55(JL,JK)/(1.+Z3S55(JL,JK)*Z2S55(JL,JK))**2
            PCFM(JL,JK) = 0.
            ZALM2 = ZALM2 + ZCFNC55(JL,JK)*Z5S
            ZCFNC = ZCFNC + ZALM255(JL,JK)*Z5S
            ZALM2 = ZALM2 + Z3S*ZCONS11*ZZI255(JL,JK)
            ZZI2  = ZZI2 +  Z3S*ZCONS11*ZALM255(JL,JK)
            ZALH2 = ZALH2 + Z4S*ZCONS11*ZZI255(JL,JK)
            ZZI2  = ZZI2 +  Z4S*ZCONS11*ZALH255(JL,JK)

!   Threshold for minimum Richardson number

            ZRI(JL) = ZRI(JL) - Z2S/(2.*
     &       SQRT(MAX(-ZRI55(JL,JK),ZRIMIN)))
            ZZI  = ZZI + 2.*ZZI2*ZZI55(JL,JK)
            Z2GEOMF = Z2GEOMF - ZZI*ZCONSHG/Z2GEOMF55(JL,JK)**2
          ENDIF

!          COMMON FACTORS FOR STABLE AND UNSTABLE

          ZCFNC1 = ZCFNC1 + ZCFNC*RG*SQRT(ZDU255(JL,JK))/
     &     ZMGEOM55(JL,JK)
          ZMGEOM(JL) = ZMGEOM(JL) - ZCFNC*RG*ZCFNC155(JL,JK)*
     &     SQRT(ZDU255(JL,JK))/
     &     ZMGEOM55(JL,JK)**2
          ZDU2(JL) = ZDU2(JL) + ZCFNC*RG*ZCFNC155(JL,JK)/
     &     (2.*SQRT(ZDU255(JL,JK))*ZMGEOM55(JL,JK))
          ZZD5 =  PTM15(JL,JK  )*(1.+RETV*PQM15(JL,JK  ))+
     &     PTM15(JL,JK+1)*(1.+RETV*PQM15(JL,JK+1))
          PAPHM1 (JL,JK+1) = PAPHM1(JL,JK+1) + ZCONS10*ZCFNC1/
     &     (ZMGEOM55(JL,JK)*ZZD5)
          ZMGEOM(JL) = ZMGEOM(JL) - (ZCONS10*PAPHM15(JL,JK+1)*
     &     ZCFNC1)/(ZMGEOM55(JL,JK)**2*ZZD5)
          PTM1(JL,JK) = PTM1(JL,JK) - (ZCONS10*PAPHM15(JL,JK+1)* 
     &     (1.+RETV*PQM15(JL,JK  ))*         
     &     ZCFNC1)/(ZMGEOM55(JL,JK)*ZZD5**2)
          PQM1(JL,JK) = PQM1(JL,JK) - (ZCONS10*PAPHM15(JL,JK+
     &     1)*            
     &     ZCFNC1*RETV*PTM15(JL,JK))/
     &     (ZMGEOM55(JL,JK)*ZZD5**2)
          PTM1(JL,JK+1) = PTM1(JL,JK+1) - (ZCONS10*PAPHM15(JL,JK+1)*
     &     (1.+RETV*PQM15(JL,JK+1))*
     &     ZCFNC1)/(ZMGEOM55(JL,JK)*ZZD5**2)
          PQM1(JL,JK+1) = PQM1(JL,JK+1) - (ZCONS10*PAPHM15(JL,JK+
     &     1)*            
     &     ZCFNC1*RETV*PTM15(JL,JK+1))/
     &     (ZMGEOM55(JL,JK)*ZZD5**2)
          ZLIM2 = ZLIM2 + ZALH2*((ZCONS2*Z2GEOMF55(JL,JK))/
     &     (1.+ZCONS24*Z2GEOMF55(JL,JK)))**2
          Z2GEOMF = Z2GEOMF +  2.*ZALH2*ZLIM255(JL,JK)*
     &     ZCONS2*ZCONS2*Z2GEOMF55(JL,JK)/
     &     (1.+ZCONS24*Z2GEOMF55(JL,JK))**3
          ZLIM2 = ZLIM2 + ZALM2*((ZCONS2*Z2GEOMF55(JL,JK))/
     &     (1.+ZCONS23*Z2GEOMF55(JL,JK)))**2
          Z2GEOMF = Z2GEOMF +  2.*ZALM2*ZLIM255(JL,JK)*
     &     ZCONS2*ZCONS2*Z2GEOMF55(JL,JK)/
     &     (1.+ZCONS23*Z2GEOMF55(JL,JK))**3
          ZLIM = ZLIM + 2.*ZLIM2*ZLIM55(JL,JK)
          Z2GEOMF = Z2GEOMF - 2.*ZLIM*ZUMBETA*Z2GEOMF55(JL,JK)/ZHLM2/
     &     (1.+Z2GEOMF55(JL,JK)*Z2GEOMF55(JL,JK)/ZHLM2)**2        
          PGEOM1 (JL,JK  ) = PGEOM1 (JL,JK  ) + Z2GEOMF
          PGEOM1 (JL,JK+1) = PGEOM1 (JL,JK+1) + Z2GEOMF
          PZ0MM  (JL)      = PZ0MM  (JL)      + Z2GEOMF*ZCONSHG
        ENDDO

        DO JL = KIDIA, KFDIA

!         INITIALISATIONS OF LOCAL VARIABLES


          ZDRORO   = 0.
          Z1S      = 0.

!*          COMPUTE RI-NUMBER

          ZDRORO = ZDRORO + ZRI(JL)*ZMGEOM55(JL,JK)/ZDU255(JL,JK)
          ZMGEOM(JL) = ZMGEOM(JL) + ZRI(JL)*ZDRORO55(JL,JK)/
     &     ZDU255(JL,JK)
          ZDU2 (JL) = ZDU2 (JL) - ZRI(JL)*ZMGEOM55(JL,JK)*
     &     ZDRORO55(JL,JK)/ZDU255(JL,JK)**2
          ZRI (JL) = 0.
          PGEOM1 (JL,JK) = PGEOM1 (JL,JK) + ZMGEOM (JL)
          PGEOM1 (JL,JK+1) = PGEOM1 (JL,JK+1) - ZMGEOM (JL)
          ZMGEOM (JL) = 0.
          PQM1 (JL,JK) = PQM1 (JL,JK) - ZCON1*ZDRORO
          PQM1 (JL,JK+1) = PQM1(JL,JK+1) + ZCON1*ZDRORO
          PGEOM1(JL,JK) = PGEOM1(JL,JK) + ZDRORO*
     &     2.*(PCPTGZ5(JL,JK)-PCPTGZ5(JL,JK+1))/
     &     (PCPTGZ5(JL,JK)+PCPTGZ5(JL,JK+1)-
     &     PGEOM15(JL,JK)-PGEOM15(JL,JK+1))**2
          PGEOM1(JL,JK+1) = PGEOM1(JL,JK+1) + ZDRORO*
     &     2.*(PCPTGZ5(JL,JK)-PCPTGZ5(JL,JK+1))/
     &     (PCPTGZ5(JL,JK)+PCPTGZ5(JL,JK+1)-
     &     PGEOM15(JL,JK)-PGEOM15(JL,JK+1))**2     
          PCPTGZ(JL,JK) = PCPTGZ(JL,JK) + ZDRORO*
     &     2.*(2.*PCPTGZ5(JL,JK+1)-PGEOM15(JL,JK)-
     &     PGEOM15(JL,JK+1))/
     &     (PCPTGZ5(JL,JK)+PCPTGZ5(JL,JK+1)-
     &     PGEOM15(JL,JK)-PGEOM15(JL,JK+1))**2              
          PCPTGZ(JL,JK+1) = PCPTGZ(JL,JK+1) - ZDRORO*
     &     2.*(2.*PCPTGZ5(JL,JK)-PGEOM15(JL,JK)-
     &     PGEOM15(JL,JK+1))/
     &     (PCPTGZ5(JL,JK)+PCPTGZ5(JL,JK+1)-
     &     PGEOM15(JL,JK)-PGEOM15(JL,JK+1))**2              
          IF (REPDU2.GE.Z1S55(JL,JK)) THEN
            ZDU2(JL) = 0.
          ELSE
            Z1S = Z1S + ZDU2(JL)
            ZDU2(JL) = 0.
          ENDIF
          PUM1 (JL,JK) = PUM1(JL,JK) + 2.*Z1S*
     &     (PUM15(JL,JK)-PUM15(JL,JK+1))
          PUM1 (JL,JK+1) = PUM1 (JL,JK+1) - 2.*Z1S*
     &     (PUM15(JL,JK)-PUM15(JL,JK+1))
          PVM1 (JL,JK) = PVM1(JL,JK) + 2.*Z1S*
     &     (PVM15(JL,JK)-PVM15(JL,JK+1))
          PVM1 (JL,JK+1) = PVM1 (JL,JK+1) - 2.*Z1S*
     &     (PVM15(JL,JK)-PVM15(JL,JK+1))
        ENDDO

        DO JL = KIDIA, KFDIA
          PCFM (JL,JK) = 0.
          PCFH (JL,JK) = 0.
        ENDDO

      ENDDO

      RETURN
      END SUBROUTINE VDFEXCUAD



