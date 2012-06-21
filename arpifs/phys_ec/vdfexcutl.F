#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE VDFEXCUTL (KIDIA, KFDIA, KLON, KLEV, PTMST,
     &                      PZ0MM5 ,
     &                      PUM15  ,PVM15  ,PTM15  ,PQM15 , 
     &                      PAPHM15,PGEOM15,PCPTGZ5,PCFM5 ,PCFH5, 
     &                      PZ0MM  , 
     &                      PUM1   ,PVM1   ,PTM1   ,PQM1 , 
     &                      PAPHM1 ,PGEOM1 ,PCPTGZ ,PCFM ,PCFH)
!     ------------------------------------------------------------------

!**   *VDFEXCUTL* - DETERMINES THE EXCHANGE COEFFICIENTS BETWEEN THE
!                   UPPER MODEL LEVELS WITH STABILITY AS A FUNCTION OF
!                   RICHARDSON NUMBER
!                   (Tangent linear)

!     J.F. MAHFOUF         E.C.M.W.F.    02/10/95


!     PURPOSE
!     -------

!     DETERMINE EXCHANGE COEFFICIENTS BETWEEN THE UPPER MODEL LEVELS

!     INTERFACE
!     ---------

!     *VDFEXCUTL* IS CALLED BY *VDFMAINTL*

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
      ZHLM = ZCONSHG*RLPMIXL
      ZHLM2 = ZHLM*ZHLM

      ILEVM1 = -1+KLEV
!     ------------------------------------------------------------------

!        3. VERTICAL LOOP
!           -------- ----


!***  
      DO JK = ILEVM1, 1, -1
!***

        DO JL = KIDIA, KFDIA
          PCFM (JL,JK) = 0.
          PCFM5(JL,JK) = 0.
          PCFH (JL,JK) = 0.
          PCFH5(JL,JK) = 0.
        ENDDO

        DO JL = KIDIA, KFDIA

!*          COMPUTE RI-NUMBER

          Z1S  = 2.*((PUM1 (JL,JK)-PUM1 (JL,JK+1))*
     &     (PUM15(JL,JK)-PUM15(JL,JK+1))+
     &     (PVM1 (JL,JK)-PVM1 (JL,JK+1))*
     &     (PVM15(JL,JK)-PVM15(JL,JK+1)))
          Z1S5 = (PUM15(JL,JK)-PUM15(JL,JK+1))**2+
     &     (PVM15(JL,JK)-PVM15(JL,JK+1))**2
          IF (REPDU2.GE.Z1S5) THEN
            ZDU2 (JL) = 0.
            ZDU25(JL) = REPDU2
          ELSE
            ZDU2 (JL) = Z1S 
            ZDU25(JL) = Z1S5
          ENDIF
          ZDRORO  = 2.*(
     &     (2.*PCPTGZ5(JL,JK+1)-PGEOM15(JL,JK)-
     &     PGEOM15(JL,JK+1))*PCPTGZ(JL,JK  )/
     &     (PCPTGZ5(JL,JK)+PCPTGZ5(JL,JK+1)-PGEOM15(JL,JK)-
     &     PGEOM15(JL,JK+1))**2 -                          
     &     (2.*PCPTGZ5(JL,JK  )-PGEOM15(JL,JK)-
     &     PGEOM15(JL,JK+1))*PCPTGZ(JL,JK+1)/
     &     (PCPTGZ5(JL,JK)+PCPTGZ5(JL,JK+1)-PGEOM15(JL,JK)-
     &     PGEOM15(JL,JK+1))**2 +
     &     (PGEOM1 (JL,JK)+PGEOM1 (JL,JK+1))*
     &     (PCPTGZ5(JL,JK)-PCPTGZ5(JL,JK+1))/ 
     &     (PCPTGZ5(JL,JK)+PCPTGZ5(JL,JK+1)-PGEOM15(JL,JK)-
     &     PGEOM15(JL,JK+1))**2 ) -
     &     ZCON1*(PQM1 (JL,JK)-PQM1 (JL,JK+1)) 
          ZDRORO5 = 2.*(PCPTGZ5(JL,JK)-PCPTGZ5(JL,JK+1))/
     &     (PCPTGZ5(JL,JK)+PCPTGZ5(JL,JK+1)-PGEOM15(JL,JK)-
     &     PGEOM15(JL,JK+1))-
     &     ZCON1*(PQM15(JL,JK)-PQM15(JL,JK+1))
          ZMGEOM (JL) = PGEOM1 (JL,JK)-PGEOM1 (JL,JK+1)
          ZMGEOM5(JL) = PGEOM15(JL,JK)-PGEOM15(JL,JK+1)
          ZRI (JL) = ZMGEOM (JL)*ZDRORO5/ZDU25(JL) +
     &     ZMGEOM5(JL)*ZDRORO /ZDU25(JL) -
     &     ZMGEOM5(JL)*ZDRORO5*ZDU2 (JL)/ZDU25(JL)**2
          ZRI5(JL) = ZMGEOM5(JL)*ZDRORO5/ZDU25(JL)
        ENDDO

        DO JL = KIDIA, KFDIA

!          COMMON FACTORS FOR STABLE AND UNSTABLE

          Z2GEOMF  =
     &     PGEOM1 (JL,JK)+PGEOM1 (JL,JK+1)+ZCONSHG*PZ0MM (JL)
          Z2GEOMF5 =
     &     PGEOM15(JL,JK)+PGEOM15(JL,JK+1)+ZCONSHG*PZ0MM5(JL)
          ZLIM  = -    2.*ZUMBETA*     Z2GEOMF *Z2GEOMF5 /ZHLM2/
     &     (1.+(Z2GEOMF5*Z2GEOMF5)/ZHLM2)**2
          ZLIM5 = RLPBETA+ZUMBETA/(1.+(Z2GEOMF5*Z2GEOMF5)/ZHLM2)
          ZLIM2  = 2.*ZLIM *ZLIM5
          ZLIM25 =    ZLIM5*ZLIM5
          ZALM2  =
     &     ZLIM2 *((ZCONS2*Z2GEOMF5)/(1.+ZCONS23*Z2GEOMF5))**2+
     &     2.*ZLIM25*ZCONS2*ZCONS2*Z2GEOMF*Z2GEOMF5/
     &     (1.+ZCONS23*Z2GEOMF5)**3
          ZALM25 =
     &     ZLIM25*((ZCONS2*Z2GEOMF5)/(1.+ZCONS23*Z2GEOMF5))**2
          ZALH2  =
     &     ZLIM2 *((ZCONS2*Z2GEOMF5)/(1.+ZCONS24*Z2GEOMF5))**2+
     &     2.*ZLIM25*ZCONS2*ZCONS2*Z2GEOMF*Z2GEOMF5/
     &     (1.+ZCONS24*Z2GEOMF5)**3
          ZALH25 =
     &     ZLIM25*((ZCONS2*Z2GEOMF5)/(1.+ZCONS24*Z2GEOMF5))**2
          ZCFNC1  =
     &     (ZCONS10*PAPHM1 (JL,JK+1))/(ZMGEOM5(JL)*
     &     (PTM15(JL,JK)*(1.+RETV*PQM15(JL,JK))+PTM15(JL,JK+1)*
     &     (1.+RETV*PQM15(JL,JK+1)))) -
     &     (ZCONS10*PAPHM15(JL,JK+1))*ZMGEOM(JL)/(ZMGEOM5(JL)**2*
     &     (PTM15(JL,JK)*(1.+RETV*PQM15(JL,JK))+PTM15(JL,JK+1)*
     &     (1.+RETV*PQM15(JL,JK+1)))) -
     &     (ZCONS10*PAPHM15(JL,JK+1))*PTM1 (JL,JK)*
     &     (1.+RETV*PQM15(JL,JK))/(ZMGEOM5(JL)*
     &     (PTM15(JL,JK)*(1.+RETV*PQM15(JL,JK))+PTM15(JL,JK+1)*
     &     (1.+RETV*PQM15(JL,JK+1)))**2) -
     &     (ZCONS10*PAPHM15(JL,JK+1))*PTM1 (JL,JK+1)*
     &     (1.+RETV*PQM15(JL,JK+1))/(ZMGEOM5(JL)*
     &     (PTM15(JL,JK)*(1.+RETV*PQM15(JL,JK))+PTM15(JL,JK+1)*
     &     (1.+RETV*PQM15(JL,JK+1)))**2) -
     &     (ZCONS10*PAPHM15(JL,JK+1))*RETV*PQM1 (JL,JK+1)*
     &     PTM15(JL,JK+1)/(ZMGEOM5(JL)*
     &     (PTM15(JL,JK)*(1.+RETV*PQM15(JL,JK))+PTM15(JL,JK+1)*
     &     (1.+RETV*PQM15(JL,JK+1)))**2) -
     &     (ZCONS10*PAPHM15(JL,JK+1))*RETV*PQM1 (JL,JK)*
     &     PTM15(JL,JK)/(ZMGEOM5(JL)*
     &     (PTM15(JL,JK)*(1.+RETV*PQM15(JL,JK))+PTM15(JL,JK+1)*
     &     (1.+RETV*PQM15(JL,JK+1)))**2)
          ZCFNC15 =
     &     (ZCONS10*PAPHM15(JL,JK+1))/(ZMGEOM5(JL)*
     &     (PTM15(JL,JK)*(1.+RETV*PQM15(JL,JK))+PTM15(JL,JK+1)*
     &     (1.+RETV*PQM15(JL,JK+1))))
          ZCFNC  = RG*ZCFNC1 *SQRT(ZDU25(JL))/ZMGEOM5(JL) +
     &     RG*ZCFNC15*ZDU2(JL)/(2.*SQRT(ZDU25(JL)))/
     &     ZMGEOM5(JL) -
     &     RG*ZCFNC15*SQRT(ZDU25(JL))*ZMGEOM (JL)/
     &     ZMGEOM5(JL)**2
          ZCFNC5 = RG*ZCFNC15*SQRT(ZDU25(JL))/ZMGEOM5(JL)

!         DIMENSIONLESS COEFFICIENTS MULTIPLIED BY PRESSURE
!         THICKNESSES FOR MOMENTUM AND HEAT EXCHANGE.

          IF (ZRI5(JL).GE.0.) THEN
            ZSCF  = ZCD*ZRI(JL)/(2.*SQRT(1.+ZCD*ZRI5(JL)))
            ZSCF5 = SQRT(1.+ZCD*ZRI5(JL))
            PCFM (JL,JK) = (ZCFNC *ZALM25 +ZCFNC5*ZALM2)/
     &       (1.+ZCONS8*ZRI5(JL)/ZSCF5) -
     &       (ZCFNC5*ZALM25)*(ZCONS8*ZRI(JL)/ZSCF5)/
     &       (1.+ZCONS8*ZRI5(JL)/ZSCF5)**2 +
     &       (ZCFNC5*ZALM25)*ZCONS8*ZRI5(JL)*ZSCF/
     &       (ZSCF5+ZCONS8*ZRI5(JL))**2
            PCFM5(JL,JK) = (ZCFNC5*ZALM25)/(1.+ZCONS8*ZRI5(JL)/ZSCF5)
            PCFH (JL,JK) = (ZCFNC *ZALH25 +ZCFNC5*ZALH2)/
     &       (1.+ZCONS9*ZRI5(JL)*ZSCF5) -
     &       (ZCFNC5*ZALH25)*(ZCONS9*ZRI (JL)*ZSCF5)/
     &       (1.+ZCONS9*ZRI5(JL)*ZSCF5)**2 -
     &       (ZCFNC5*ZALH25)*(ZCONS9*ZRI5(JL)*ZSCF )/
     &       (1.+ZCONS9*ZRI5(JL)*ZSCF5)**2
            PCFH5(JL,JK) = (ZCFNC5*ZALH25)/(1.+ZCONS9*ZRI5(JL)*ZSCF5)
          ELSE
            ZZI  = -ZCONSHG*Z2GEOMF/Z2GEOMF5**2
            ZZI5 =  ZCONSHG/Z2GEOMF5
            ZZI2  = 2.*ZZI *ZZI5
            ZZI25 =    ZZI5*ZZI5
            Z2S  = -ZRI(JL)/(2.*SQRT(MAX(-ZRI5(JL),ZRIMIN)))
            Z2S5 = SQRT(-ZRI5(JL))
            Z3S  = ZCONS11*ZALM2 *ZZI25 +
     &       ZCONS11*ZALM25*ZZI2 
            Z3S5 = ZCONS11*ZALM25*ZZI25
            Z4S  = ZCONS11*ZALH2 *ZZI25 +
     &       ZCONS11*ZALH25*ZZI2 
            Z4S5 = ZCONS11*ZALH25*ZZI25
            Z5S  = ZCFNC *ZALM25 + ZCFNC5*ZALM2
            Z5S5 = ZCFNC5*ZALM25
            PCFM (JL,JK) = Z5S *(1.-(ZCONS8*ZRI5(JL))/
     &       (1.+Z3S5*Z2S5)) -
     &       Z5S5*ZCONS8*ZRI (JL)/(1.+Z3S5*Z2S5) +
     &       Z5S5*ZCONS8*ZRI5(JL)*
     &       (Z3S *Z2S5 + Z3S5*Z2S)/(1.+Z3S5*Z2S5)**2
            PCFM5(JL,JK) = Z5S5*(1.-(ZCONS8*ZRI5(JL))/(1.+Z3S5*Z2S5))
            Z6S  = ZCFNC *ZALH25 + ZCFNC5*ZALH2
            Z6S5 = ZCFNC5*ZALH25
            PCFH (JL,JK) = Z6S *(1.-(ZCONS9*ZRI5(JL))/
     &       (1.+Z4S5*Z2S5)) -
     &       Z6S5*ZCONS9*ZRI (JL)/(1.+Z4S5*Z2S5) +
     &       Z6S5*ZCONS9*ZRI5(JL)*
     &       (Z4S *Z2S5 + Z4S5*Z2S)/(1.+Z4S5*Z2S5)**2
            PCFH5(JL,JK) = Z6S5*(1.-(ZCONS9*ZRI5(JL))/(1.+Z4S5*Z2S5))
          ENDIF

        ENDDO

!***  
      ENDDO
!***

      IF (.NOT.LEKPERT) THEN 
        PCFM (:,:) = 0.
        PCFH (:,:) = 0.
      ENDIF   

      RETURN
      END SUBROUTINE VDFEXCUTL



