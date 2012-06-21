      SUBROUTINE VDFEVAPAD (KIDIA,KFDIA,KLON,KLEV,
     &                      LDLAND, PTMST ,
     &                      PTM15 , PQM15 , PAPHM15, PTSM1M5,
     &                      PVGRAT, PCVS5 , PCVW5  , PQS5,
     &                      PCFQ5 , PHUM5 , PWET5  , PCPTS5, 
     &                      PCSAT5, PCAIR5, 
     &                      PTM1  , PQM1  , PAPHM1 , PTSM1M, 
     &                      PCVS  , PCVW  , PQS, 
     &                      PCFQ  , PHUM  , PWET   , PCPTS,
     &                      PCSAT , PCAIR)
!     ------------------------------------------------------------------

!**   *VDFEVAPTL* - COMPUTE EQUIVALENT EVAPOTRANSPIRATION EFFICIENCY
!                   (Adjoint)

!     J.F. MAHFOUF          E.C.M.W.F     08/02/96

!     adapted from

!     A.C.M. BELJAARS       E.C.M.W.F.    18/01/90.

!     OBUKHOV-L UPDATE      ACMB          26/03/90.
!     (MAINLY TECHNICAL; TO MAKE CODE MORE READABLE)

!     PURPOSE
!     -------

!     COMPUTE EQUIVALENT EVAPOTRANSPIRATION EFFICIENCY

!     INTERFACE
!     ---------

!     *VDFEVAPAD IS CALLED BY *VDFMAINAD*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET

!     INPUT PARAMETER (LOGICAL):

!     *LDLAND*       TRUE OVER LAND


!     INPUT PARAMETERS (REAL):

!     *PTM15*        TEMPERATURE AT T-1                    (Trajectory)
!     *PQM15*        SPECIFIC HUMUDITY AT T-1              (Trajectory)
!     *PAPHM15*      PRESSURE AT T-1                       (Trajectory)
!     *PTSM1M5*      SURFACE TEMPERATURE                   (Trajectory)
!     *PCVS5*        SNOW COVER (FRACTION)                 (Trajectory)
!     *PCVW5*        SKIN RESERVOIR COVER (FRACTION)       (Trajectory)
!     *PQS5*         SATURATION Q AT SURFACE               (Trajectory)
!     *PCFQ5*        PROP. TO EXCH. COEFF. FOR MOISTURE(C-STAR IN DOC.)
!                    (SURFACE LAYER ONLY)                  (Trajectory)
!     *PHUM5*        RELATIVE HUMIDITY OVER BARE SOIL      (Trajectory)
!     *PWET5*        STOMATAL RESISTANCE                   (Trajectory) 

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PTSM1M*       SURFACE TEMPERATURE
!     *PVGRAT*       VEGETATION RATIO
!     *PCVS*         SNOW COVER (FRACTION)
!     *PCVW*         SKIN RESERVOIR COVER (FRACTION)
!     *PQS*          SATURATION Q AT SURFACE
!     *PCFQ*         PROP. TO EXCH. COEFF. FOR MOISTURE(C-STAR IN DOC.)
!                    (SURFACE LAYER ONLY)
!     *PHUM*         RELATIVE HUMIDITY OVER BARE SOIL
!     *PWET*         STOMATAL RESISTANCE

!     OUTPUT PARAMETERS (REAL):

!     *PCPTS5*       DRY STATIC ENRGY AT SURFACE           (Trajectory)
!     *PCSAT5*       MULTIPLICATION FACTOR FOR QS AT SURFACE
!                    FOR SURFACE FLUX COMPUTATION          (Trajectory)
!     *PCAIR5*       MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                    FOR SURFACE FLUX COMPUTATION          (Trajectory)

!     *PCPTS*        DRY STATIC ENRGY AT SURFACE
!     *PCSAT*        MULTIPLICATION FACTOR FOR QS AT SURFACE
!                    FOR SURFACE FLUX COMPUTATION
!     *PCAIR*        MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                    FOR SURFACE FLUX COMPUTATION

!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

      USE YOEVDF   , ONLY : RVDIFTS
      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV
      USE YOETHF   , ONLY : RVTMP2

      LOGICAL LDLAND(KLON)
      REAL      PTM15(KLON,KLEV),PQM15(KLON,KLEV),PAPHM15(KLON,KLEV+1)
      REAL      PTSM1M5(KLON)                    ,PCVS5(KLON)         ,
     &          PCVW5(KLON)      ,PQS5(KLON)
      REAL      PCFQ5(KLON)
      REAL      PHUM5(KLON)      ,PWET5(KLON)      ,PCPTS5(KLON)     ,
     &          PCSAT5(KLON)     ,PCAIR5(KLON)

      REAL      PTM1(KLON,KLEV),PQM1(KLON,KLEV),PAPHM1(KLON,KLEV+1)
      REAL      PTSM1M(KLON)    ,PVGRAT(KLON)    ,PCVS(KLON)         ,
     &          PCVW(KLON)      ,PQS(KLON)
      REAL      PCFQ(KLON)
      REAL      PHUM(KLON)      ,PWET(KLON)      ,PCPTS(KLON)     ,
     &          PCSAT(KLON)     ,PCAIR(KLON)


!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


      ZCONS12 = (RVDIFTS*PTMST*RG)/RD

!     ------------------------------------------------------------------

!          2.    COMPUTE EQUIVALENT EFFICIENCY FOR EVAPORATION
!                ------- ---------- ---------- --- -----------


!-------------------------------------------------------------------------

!                ------- TRAJECTORY COMPUTATIONS -------- 

!-------------------------------------------------------------------------

      DO JL = KIDIA, KFDIA
        IF (LDLAND(JL).AND.PQM15(JL,KLEV).LE.PQS5(JL)) THEN
          ZCONS5 = ZCONS12*PAPHM15(JL,KLEV+1)/
     &     (PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV)))
          ZZWET5 = PWET5(JL)/ZCONS5

!             COMPUTE SURFACE FRACTIONS:
!             ZFR12: SNOW+WET SKIN   ; FLUX PROP. TO (QS-Q1)
!             ZFR3 : DRY VEGETATION  ; FLUX PROP. TO (QS-Q1)/(1+CQ*U*R)
!             ZFR4 : BARE SOIL       ; FLUX PROP. TO (H*QS-Q1) (IF POS.)

          ZFR125 = PCVS5(JL)+(1.-PCVS5(JL))*PCVW5(JL)
          ZFR345 = (1.-PCVS5(JL))*(1.-PCVW5(JL))
          ZFR35 = PVGRAT(JL)*ZFR345
          ZFR45 = (1.-PVGRAT(JL))*ZFR345
          IF (PHUM5(JL).LE.PQM15(JL,KLEV)/PQS5(JL)) THEN
            PCSAT5(JL) = ZFR125+ZFR35/(1.+PCFQ5(JL)*ZZWET5)
            PCAIR5(JL) = ZFR125+ZFR35/(1.+PCFQ5(JL)*ZZWET5)
          ELSE
            PCSAT5(JL) =
     &       ZFR125+ZFR35/(1.+PCFQ5(JL)*ZZWET5)+ZFR45*PHUM5(JL)
            PCAIR5(JL) = ZFR125+ZFR35/(1.+PCFQ5(JL)*ZZWET5)+ZFR45
          ENDIF
        ELSE
          PCSAT5(JL) = 1.
          PCAIR5(JL) = 1.
        ENDIF
        Z1S5 = RCPD*PTSM1M5(JL)
        PCPTS5(JL) = Z1S5*(1.+RVTMP2*(PCSAT5(JL)*PQS5(JL)+
     &   (1.-PCAIR5(JL))*PQM15(JL,KLEV)))

!--------------------------------------------------------------------------

!*                -------- ADJOINT COMPUTATIONS --------

!--------------------------------------------------------------------------    

!*                          INITIALISATIONS
!                           ---------------

        Z1S   = 0.
        ZFR12 = 0.
        ZFR3  = 0.
        ZFR4  = 0.
        ZFR34 = 0.
        ZZWET = 0.
        ZCONS = 0.


        Z1S = Z1S + PCPTS(JL)*(1.+RVTMP2*(PCSAT5(JL)*PQS5(JL)+
     &   (1.-PCAIR5(JL))*PQM15(JL,KLEV)))
        PCSAT(JL) = PCSAT(JL) + PCPTS(JL)*Z1S5*RVTMP2*PQS5(JL)
        PQS (JL) = PQS (JL) + PCPTS(JL)*Z1S5*RVTMP2*PCSAT5(JL)
        PCAIR(JL) = PCAIR(JL) - PCPTS(JL)*Z1S5*RVTMP2*PQM15(JL,KLEV)
        PQM1(JL,KLEV) = PQM1(JL,KLEV) + PCPTS(JL)*Z1S5*RVTMP2*
     &   (1.-PCAIR5(JL))
        PCPTS(JL) = 0.
        PTSM1M(JL) = PTSM1M(JL) + RCPD*Z1S 
        IF (LDLAND(JL).AND.PQM15(JL,KLEV).LE.PQS5(JL)) THEN
          IF (PHUM5(JL).LE.PQM15(JL,KLEV)/PQS5(JL)) THEN
            ZFR12 = ZFR12 + PCAIR(JL)
            ZFR3  = ZFR3  + PCAIR(JL)/(1.+PCFQ5(JL)*ZZWET5)
            PCFQ(JL) = PCFQ(JL) - PCAIR(JL)*ZZWET5*ZFR35/
     &       (1.+PCFQ5(JL)*ZZWET5)**2
            ZZWET = ZZWET - PCAIR(JL)*PCFQ5(JL)*ZFR35/
     &       (1.+PCFQ5(JL)*ZZWET5)**2
            PCAIR (JL) = 0.
            ZFR12 = ZFR12 + PCSAT(JL)
            ZFR3  = ZFR3  + PCSAT(JL)/(1.+PCFQ5(JL)*ZZWET5)
            PCFQ(JL) = PCFQ(JL) - PCSAT(JL)*ZZWET5*ZFR35/
     &       (1.+PCFQ5(JL)*ZZWET5)**2
            ZZWET = ZZWET - PCSAT(JL)*PCFQ5(JL)*ZFR35/
     &       (1.+PCFQ5(JL)*ZZWET5)**2
            PCSAT (JL) = 0.
          ELSE
            ZFR12 = ZFR12 + PCAIR(JL)
            ZFR3  = ZFR3  + PCAIR(JL)/(1.+PCFQ5(JL)*ZZWET5)
            PCFQ(JL) = PCFQ(JL) - PCAIR(JL)*ZZWET5*ZFR35/
     &       (1.+PCFQ5(JL)*ZZWET5)**2
            ZZWET = ZZWET - PCAIR(JL)*PCFQ5(JL)*ZFR35/
     &       (1.+PCFQ5(JL)*ZZWET5)**2
            ZFR4 = ZFR4 + PCAIR(JL)
            PCAIR (JL) = 0.
            ZFR12 = ZFR12 + PCSAT(JL)
            ZFR3  = ZFR3  + PCSAT(JL)/(1.+PCFQ5(JL)*ZZWET5)
            PCFQ(JL) = PCFQ(JL) - PCSAT(JL)*ZZWET5*ZFR35/
     &       (1.+PCFQ5(JL)*ZZWET5)**2
            ZZWET = ZZWET - PCSAT(JL)*PCFQ5(JL)*ZFR35/
     &       (1.+PCFQ5(JL)*ZZWET5)**2
            ZFR4 = ZFR4 + PCSAT(JL)*PHUM5(JL)
            PHUM (JL) = PHUM (JL) + PCSAT(JL)*ZFR45
            PCSAT (JL) = 0.
          ENDIF
          ZFR34 = ZFR34 + (1.-PVGRAT(JL))*ZFR4
          ZFR34 = ZFR34 + PVGRAT(JL)*ZFR3
          PCVS(JL) = PCVS(JL) - (1.-PCVW5(JL))*ZFR34
          PCVW(JL) = PCVW(JL) - (1.-PCVS5(JL))*ZFR34
          PCVW(JL) =  PCVW(JL) + ZFR12*(1.-PCVS5(JL))
          PCVS(JL) =  PCVS(JL) + ZFR12*(1.-PCVW5(JL))
          PWET(JL) = PWET(JL) + ZZWET/ZCONS5
          ZCONS = ZCONS - ZZWET*PWET5(JL)/ZCONS5**2
          PAPHM1(JL,KLEV+1) = PAPHM1(JL,KLEV+1) +  ZCONS12*ZCONS/
     &     (PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV)))
          PTM1 (JL,KLEV) = PTM1 (JL,KLEV) - ZCONS12*ZCONS*
     &     PAPHM15(JL,KLEV+1)/
     &     (PTM15(JL,KLEV)**2*(1.+RETV*PQM15(JL,KLEV)))
          PQM1 (JL,KLEV) = PQM1 (JL,KLEV) - ZCONS12*ZCONS*RETV*
     &     PAPHM15(JL,KLEV+1)/
     &     (PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV))**2)
        ELSE
          PCSAT(JL) = 0.
          PCAIR(JL) = 0.
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE VDFEVAPAD



