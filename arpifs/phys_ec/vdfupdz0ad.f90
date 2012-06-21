!OPTIONS XOPT(HSFUN)
      SUBROUTINE VDFUPDZ0AD (KIDIA  , KFDIA  , KLON  ,  KLEV, 
     &                       LDLAND , LDSICE ,
     &                       PUM15  , PVM15  , PTM15  , PQM15,
     &                       PAPHM15, PGEOM15, PUSTR5 , PVSTR5,
     &                       PAHFS5 , PEVAP5 , PTSM1M5, PZ0M5,
     &                       PZ0H5  , PZ0Q5  , PBUO5  , PZDL5,
     &                       PUM1   , PVM1   , PTM1   , PQM1, 
     &                       PAPHM1 , PGEOM1 , PUSTR  , PVSTR, 
     &                       PAHFS  , PEVAP  , PTSM1M , PZ0M , 
     &                       PZ0H   , PZ0Q   , PBUO   , PZDL)
!     ------------------------------------------------------------------

!**   *VDFUPDZ0AD*- COMPUTES Z0M,Z0H,Z0Q OVER SEA; SETS Z0H,Z0Q OVER LAND
!                   (Adjoint)

!     J.F. MAHFOUF          E.C.M.W.F.    05/02/96

!     adapted from

!     A.C.M. BELJAARS       E.C.M.W.F.    26/03/90.

!     PURPOSE
!     -------

!     DERIVE Z0M,Z0H AND Z0Q FROM SURFACE FLUXES OVER SEA, SET Z0H AND
!     Z0Q OVER LAND AND DERIVE THE BUOYANCY FLUX.
!     (THE T-1 VALUES ARE UPDATED WITH FLUXES FROM THE PREVIOUS TIME
!      STEP)

!     INTERFACE
!     ---------

!     *VDFUPDZ0TL* IS CALLED BY *VDFMAINTL*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START OF LOOPS
!     *KFDIA*        END OF LOOPS
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF POINTS IN PACKET


!     INPUT PARAMETER (LOGICAL):

!     *LDLAND*       TRUE OVER LAND
!     *LDSICE*       TRUE OVER SEA ICE


!     INPUT PARAMETERS (REAL):

!     *PUM15*        WIND X-COMPONENT AT T-1  (trajectory)
!     *PVM15*        WIND Y-COMPONENT AT T-1  (trajectory)
!     *PTM15*        TEMPERATURE AT T-1       (trajectory)
!     *PQM15*        SPECIFIC HUMUDITY AT T-1 (trajectory)
!     *PAPHM15*      PRESSURE AT T-1          (trajectory)
!     *PGEOM15*      GEOPOTENTIAL T-1         (trajectory)
!     *PUSTR5*       X-STRESS                 (trajectory)
!     *PVSTR5*       Y-STRESS                 (trajectory)
!     *PAHFS5*       SENSIBLE HEAT FLUX       (trajectory)
!     *EVAP5*        MOISTURE FLUX            (trajectory)
!     *PTSM1M5*      SURFACE TEMPERATURE      (trajectory)

!     *PUM1*         WIND X-COMPONENT AT T-1
!     *PVM1*         WIND Y-COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PGEOM1*       GEOPOTENTIAL T-1
!     *PUSTR*        X-STRESS
!     *PVSTR*        Y-STRESS
!     *PAHFS*        SENSIBLE HEAT FLUX
!     *EVAP*         MOISTURE FLUX
!     *PTSM1M*       SURFACE TEMPERATURE


!     OUTPUT PARAMETERS (REAL):

!     *PZ0M5*        NEW AERODYNAMIC ROUGHNESS LENGTH  (trajectory)
!     *PZ0H5*        NEW ROUGHNESS LENGTH FOR HEAT     (trajectory)
!     *PZ0Q5*        NEW ROUGHNESS LENGTH FOR MOISTURE (trajectory)
!     *PBUO5*        BUOYANCY FLUX                     (trajectory)
!     *PZDL5*        Z/L AT LOWEST MODEL LEVEL         (trajectory)

!     *PZ0M*         NEW AERODYNAMIC ROUGHNESS LENGTH
!     *PZ0H*         NEW ROUGHNESS LENGTH FOR HEAT
!     *PZ0Q*         NEW ROUGHNESS LENGTH FOR MOISTURE
!     *PBUO*         BUOYANCY FLUX
!     *PZDL*         Z/L AT LOWEST MODEL LEVEL


!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

      USE YOEVDF   , ONLY : RKAP     ,RCHAR    ,RZ0ICE   ,REPDU2   ,
     &            REPUST   ,RNUM     ,RNUH     ,RNUQ     ,RPARZI
      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV

      LOGICAL LDLAND(KLON), LDSICE(KLON)
      REAL PUM1(KLON,KLEV),PVM1(KLON,KLEV)    ,PTM1(KLON,KLEV)  ,
     &     PQM1(KLON,KLEV),PAPHM1(KLON,KLEV+1),PGEOM1(KLON,KLEV),
     &     PUSTR(KLON)    ,PVSTR(KLON)        ,PAHFS(KLON)      ,
     &     PEVAP(KLON)    ,PTSM1M(KLON)       ,PZ0M(KLON)       ,
     &     PZ0H(KLON)     ,PZ0Q(KLON)         ,PBUO(KLON)       ,
     &     PZDL(KLON)
      REAL PUM15(KLON,KLEV),PVM15(KLON,KLEV)    ,PTM15(KLON,KLEV)  ,
     &     PQM15(KLON,KLEV),PAPHM15(KLON,KLEV+1),PGEOM15(KLON,KLEV),
     &     PUSTR5(KLON)    ,PVSTR5(KLON)        ,PAHFS5(KLON)      ,
     &     PEVAP5(KLON)    ,PTSM1M5(KLON)       ,PZ0M5(KLON)       ,
     &     PZ0H5(KLON)     ,PZ0Q5(KLON)         ,PBUO5(KLON)       ,
     &     PZDL5(KLON)

      REAL ZCHAR(KLON)     


!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


      ZCHAR(:) = RCHAR

      ZCON2 = 2./3.

!     PBL HEIGHT FOR W* - EFFECT

      ZIPBL = RPARZI


!--------------------------------------------------------------------------

!                -------- TRAJECTORY COMPUTATIONS --------

!--------------------------------------------------------------------------


!*         2.      STABILITY PARAMETERS AND UPDATING OF SEA SURFACE
!                  ROUGHNESS LENGTHS


      DO JL = KIDIA, KFDIA
        ZRO5 = PAPHM15(JL,KLEV+1)/
     &   (RD*PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV)))
        ZROWQ5 = PEVAP5(JL)
        ZROWT5 = PAHFS5(JL)/RCPD
        PBUO5(JL) = -(RG*(RETV*ZROWQ5+ZROWT5/PTSM1M5(JL)))/ZRO5
        ZUST45 = PUSTR5(JL)**2+PVSTR5(JL)**2

!     APPLY W* CORRECTION

        IF (PBUO5(JL).GT.0.) THEN
          ZWST25 = (ZIPBL*PBUO5(JL))**ZCON2
          Z1S5 = PUM15(JL,KLEV)**2+PVM15(JL,KLEV)**2
          Z1S55A = Z1S5
          IF (REPDU2.GE.Z1S5) THEN
            ZDU25 = REPDU2
          ELSE
            ZDU25 = Z1S5
          ENDIF
          ZUST455 = ZUST45
          ZUST45 =  ZUST45*((ZDU25+ZWST25)/ZDU25)**2
!MH     This ELSE clause is only there to help vectorization 
        ELSE
          ZWST25 = 0.0
          Z1S55A = 0.0
          ZDU25 = 0.0
          ZUST455 = 0.0
        ENDIF

        Z1S5 = SQRT(ZUST45)
        Z1S55B = Z1S5
        ZUST25 = Z1S5/ZRO5
        Z1S5 = SQRT(ZUST25)
        Z1S55C = Z1S5
        IF (Z1S5.GE.REPUST) THEN
          ZUST5 = Z1S5
        ELSE
          ZUST5 = REPUST
        ENDIF
        Z1S5 = -RKAP*PGEOM15(JL,KLEV)
        Z1S55D = Z1S5
        PZDL5(JL) = (Z1S5*PBUO5(JL))/(RG*ZUST5**3)

        IF (LDLAND(JL)) THEN

!        PZ0M RETAINS ITS LAND VALUE
!        PZ0H RETAINS ITS LAND VALUE

          PZ0Q5(JL) = PZ0H5(JL)
        ELSE
          IF (LDSICE(JL)) THEN
            PZ0M5(JL) = RZ0ICE
            PZ0H5(JL) = RZ0ICE
            PZ0Q5(JL) = RZ0ICE
          ELSE

!        C :  - VERTICAL DIFFUSION AT ALL MODEL LEVELS
!             - Z0M, Z0H, Z0Q WITH NU/U* SCALING AT LOW WIND SPEEDS
!               AND Z0M=0.018(U*)**2/G AT HIGH WIND SPEED

            PZ0M5(JL) = RNUM/ZUST5+(ZCHAR(JL)/RG)*ZUST25
            PZ0H5(JL) = RNUH/ZUST5
            PZ0Q5(JL) = RNUQ/ZUST5
          ENDIF
        ENDIF
!---------------------------------------------------------------------------

!                   -------- ADJOINT COMPUTATIONS --------  

!---------------------------------------------------------------------------

!*                             INITIALISATIONS
!                              ---------------

        ZUST   = 0.
        Z1S    = 0.
        ZUST2  = 0.
        ZUST4  = 0.
        ZDU2   = 0.
        ZWST2  = 0.
        ZROWT  = 0.
        ZROWQ  = 0.
        ZRO    = 0.

        IF (LDLAND(JL)) THEN

!        PZ0M RETAINS ITS LAND VALUE
!        PZ0H RETAINS ITS LAND VALUE

          PZ0H(JL) = PZ0H(JL)  +  PZ0Q(JL) 
          PZ0Q(JL) = 0.
        ELSE
          IF (LDSICE(JL)) THEN
            PZ0M(JL) = 0.
            PZ0H(JL) = 0.
            PZ0Q(JL) = 0.
          ELSE

!        C :  - VERTICAL DIFFUSION AT ALL MODEL LEVELS
!             - Z0M, Z0H, Z0Q WITH NU/U* SCALING AT LOW WIND SPEEDS
!               AND Z0M=0.018(U*)**2/G AT HIGH WIND SPEED

            ZUST = ZUST - RNUQ*PZ0Q(JL)/ZUST5**2
            PZ0Q(JL) = 0.
            ZUST = ZUST - RNUH*PZ0H(JL)/ZUST5**2
            PZ0H(JL) = 0.
            ZUST = ZUST - RNUM*PZ0M(JL)/ZUST5**2
            ZUST2 = ZUST2 + (ZCHAR(JL)/RG)*PZ0M(JL)
            PZ0M(JL) = 0.
          ENDIF
        ENDIF
        Z1S = Z1S + PZDL(JL)*PBUO5(JL)/(RG*ZUST5**3)
        PBUO(JL) = PBUO(JL) + PZDL(JL)*Z1S55D/(RG*ZUST5**3)
        ZUST = ZUST - 3.*PZDL(JL)*PBUO5(JL)*Z1S55D/(RG*ZUST5**4)
        PZDL(JL) = 0. 
        PGEOM1(JL,KLEV)  = PGEOM1(JL,KLEV) - Z1S*RKAP  
        Z1S = 0.       
        IF (Z1S55C.GE.REPUST) THEN
          Z1S = Z1S + ZUST
          ZUST = 0.
        ELSE
          ZUST = 0.
        ENDIF
        ZUST2 = ZUST2 + Z1S/(2*SQRT(ZUST25))
        Z1S = 0.
        Z1S = Z1S + ZUST2/ZRO5
        ZRO = ZRO - ZUST2*Z1S55B/ZRO5**2 
        ZUST2 = 0.
        ZUST4 = ZUST4 + Z1S/(2*SQRT(ZUST45))
        Z1S = 0.

!     APPLY W* CORRECTION

        IF (PBUO5(JL).GT.0.) THEN
          ZDU2 = ZDU2 - 2.*ZUST4*ZUST455*ZWST25*(ZDU25+ZWST25)/ZDU25**3
          ZWST2 = ZWST2 + 2.*ZUST4*ZUST455*(ZDU25+ZWST25)/ZDU25**2
          ZUST4 = ZUST4*((ZDU25+ZWST25)/ZDU25)**2
          IF (REPDU2.GE.Z1S55A) THEN
            ZDU2 = 0.
          ELSE
            Z1S = Z1S + ZDU2
            ZDU2 = 0.
          ENDIF
          PUM1(JL,KLEV) = PUM1(JL,KLEV) + 2.*Z1S*PUM15(JL,KLEV)
          PVM1(JL,KLEV) = PVM1(JL,KLEV) + 2.*Z1S*PVM15(JL,KLEV)
          Z1S = 0. 
          PBUO(JL) = PBUO(JL) + ZWST2*ZCON2*ZIPBL*
     &     (ZIPBL*PBUO5(JL))**(ZCON2-1.)
          ZWST2 = 0.
        ENDIF

        PUSTR(JL) = PUSTR(JL) + 2.*ZUST4*PUSTR5(JL)    
        PVSTR(JL) = PVSTR(JL) + 2.*ZUST4*PVSTR5(JL)
        ZUST4 = 0.
        ZRO = ZRO + RG*PBUO(JL)*(RETV*ZROWQ5+ZROWT5/PTSM1M5(JL))/ZRO5**2
        ZROWQ = ZROWQ - RG*RETV*PBUO(JL)/ZRO5
        ZROWT = ZROWT - RG*PBUO(JL)/(PTSM1M5(JL)*ZRO5)
        PTSM1M(JL) = PTSM1M(JL) + RG*ZROWT5*PBUO(JL)/
     &   (PTSM1M5(JL)**2*ZRO5)   
        PBUO(JL) = 0.
        PAHFS(JL) = PAHFS(JL) + ZROWT/RCPD
        ZROWT = 0.
        PEVAP(JL) = PEVAP(JL) + ZROWQ
        ZROWQ = 0.
        PAPHM1(JL,KLEV+1) = PAPHM1(JL,KLEV+1) + ZRO/
     &   (RD*PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV)))    
        PTM1(JL,KLEV) = PTM1(JL,KLEV) - ZRO*PAPHM15(JL,KLEV+1)/
     &   (RD*PTM15(JL,KLEV)**2*(1.+RETV*PQM15(JL,KLEV)))   
        PQM1(JL,KLEV) = PQM1 (JL,KLEV) - ZRO*RETV*PAPHM15(JL,KLEV+1)/
     &   (RD*PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV))**2)
        ZRO = 0.

      ENDDO

      RETURN
      END SUBROUTINE VDFUPDZ0AD



