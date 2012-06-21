#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE SWSURFSTL
     &  (  KIDIA   , KFDIA   , KLON   , KTDIA  , KLEV 
     &  ,  PAPHM15 , PAPM15  , PTM15  , PQM15
     &  ,  PCLC5   , PCT5    , PQLWP5 , PQIWP5  
     &  ,  PMU0    , PALB
     &  ,  PAPHM1  , PAPM1   , PTM1   , PQM1
     &  ,  PCLC    , PCT     , PQLWP  , PQIWP  
     &  ,  PFRSON5 , PFRSOD5
     &  ,  PFRSON  , PFRSOD                            )

!**** *SWSURFSTL* - SIMPLIFIED SURFACE SOLAR RADIATION 
!                   (Tangent linear)

!     PURPOSE.
!     --------

!     COMPUTATION OF THE SOLAR RADIATION AT THE SURFACE
!     FROM ATWATER AND BALL (1981) FORMULATION (FOR TL/AD PURPOSES)


!**   INTERFACE.
!     ----------

!          *SWSURFSTL* IS CALLED FROM *CALLPARTL*.


!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (REAL):

!    *PAPHM15*      PRESSURE AT HALF LEVELS                    (Trajectory)
!    *PAPM15*       PRESSURE AT FULL LEVELS                    (Trajectory) 
!    *PTM15*        TEMPERATURE AT T-1                         (Trajectory)
!    *PQM15*        SPECIFIC HUMIDITY AT T-1                   (Trajectory) 
!    *PCLC5*        CLOUD COVER                                (Trajectory)
!    *PCT5*         TOTAL CLOUD COVER                          (Trajectory)
!    *PQLWP5*       CLOUD LIQUID WATER CONTENT                 (Trajectory) 
!    *PQIWP5*       CLOUD ICE WATER CONTENT                    (Trajectory)
!    *PMU0*         COSINE OF SOLAR ZENITH ANGLE               (Trajectory)
!    *PALB*         SURFACE ALBEDO                             (Trajectory)
!    *PAPHM1*       PRESSURE AT HALF LEVELS                         PA
!    *PAPM1*        PRESSURE AT FULL LEVELS                         PA 
!    *PTM1*         TEMPERATURE AT T-1                              K
!    *PQM1*         SPECIFIC HUMIDITY AT T-1                      KG/KG
!    *PCLC*         CLOUD COVER
!    *PCT*          TOTAL CLOUD COVER
!    *PQLWP*        CLOUD LIQUID WATER CONTENT                    KG/KG
!    *PQIWP*        CLOUD ICE WATER CONTENT                       KG/KG

!    OUTPUT PARAMETERS (REAL):

!    *PFRSON5*      NET      SOLAR RADIATION AT THE SURFACE    (Trajectory)
!    *PFRSOD5*      DOWNWARD SOLAR RADIATION AT THE SURFACE    (Trajectory)
!    *PFRSON*       NET      SOLAR RADIATION AT THE SURFACE       W/M**2
!    *PFRSOD*       DOWNWARD SOLAR RADIATION AT THE SURFACE       W/M**2

!     METHOD.
!     -------

!     ATWATER AND BALL (1981) J.A.M. VOL 109 878-888

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!          SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION FOR DETAILS
!     ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     AUTHOR.
!     -------
!     J.-F. MAHFOUF     E.C.M.W.F.    96/07/01.

!-----------------------------------------------------------------------

      USE YOMPHY3  , ONLY : RII0
      USE YOMCST   , ONLY : RG       ,R
      USE YOERDI   , ONLY : RRAE
      USE YOECLOP  , ONLY : RYFWCA   ,RYFWCB   ,RYFWCC   ,RYFWCF   ,
     &            REBCUA   ,REBCUB   ,REBCUC   ,REBCUD   ,REBCUE   ,
     &            REBCUF   ,REFFIA

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PAPHM15(KLON,KLEV+1) ,  PAPM15(KLON,KLEV)
     &  ,  PCLC5(KLON,KLEV)    
     &  ,  PQLWP5(KLON,KLEV)    ,  PQIWP5(KLON,KLEV)
     &  ,  PCT5(KLON)           ,  PALB(KLON)
     &  ,  PMU0(KLON)           ,  PFRSON5(KLON)
     &  ,  PFRSOD5(KLON)
     &  ,  PQM15(KLON,KLEV)     ,  PTM15(KLON,KLEV)   
      REAL PAPHM1(KLON,KLEV+1)  ,  PAPM1(KLON,KLEV)
     &  ,  PCLC(KLON,KLEV)    
     &  ,  PQLWP(KLON,KLEV)     ,  PQIWP(KLON,KLEV)
     &  ,  PCT(KLON)            ,  PFRSON(KLON)
     &  ,  PFRSOD(KLON)
     &  ,  PQM1(KLON,KLEV)      ,  PTM1(KLON,KLEV)   

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      REAL ZMM    (KLON)       , ZMMM   (KLON,KLEV)
     &  ,  ZPRWV5 (KLON)       , ZTRWV5 (KLON)
     &  ,  ZTRCL5 (KLON)       , ZTRAY5 (KLON) 
     &  ,  ZATMR5 (KLON)       , ZI0    (KLON)   , ZMU0(KLON)
     &  ,  ZFLWP5 (KLON)       , ZFIWP5 (KLON)
     &  ,  ZRADLP5(KLON)       , ZRADIP5(KLON)
     &  ,  ZTRC05(KLON,KLEV)   , ZQM15  (KLON,KLEV)

      REAL ZPRWV (KLON)       , ZTRWV (KLON)
     &  ,  ZTRCL (KLON)       , ZTRAY (KLON) 
     &  ,  ZATMR (KLON)       
     &  ,  ZFLWP (KLON)       , ZFIWP (KLON)
     &  ,  ZRADLP(KLON)       , ZRADIP(KLON)
     &  ,  ZTRC0(KLON,KLEV)   , ZQM1  (KLON,KLEV)

      LOGICAL LLFLAG (KLON)     

!     ------------------------------------------------------------------

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

      ZCONS1=RRAE*(RRAE+2.)
      ZRII0=RII0
      ZCONS2=949.E-8

! --  REFERENCE TEMPERATURE AND PRESSURE

      ZT00 = 273.16
      ZP00 = 101325.

! --  DIFFUSIVITY FACTOR

      ZDIF = 5./3.

!     ------------------------------------------------------------------

!*         1.     SECURITIES.
!                 -----------


      ZEPSI = 1.E-10

!     ------------------------------------------------------------------

!*         2.     MAGNIFICATION FACTOR AND CORRECTED ZENITH ANGLE
!                 -----------------------------------------------


      DO JL=KIDIA,KFDIA
        ZMM(JL) = 35./SQRT(1224.*PMU0(JL)**2 + 1.)

        IF (PMU0(JL).GE.1.E-10) THEN
          ZI0(JL)=RRAE/(SQRT(PMU0(JL)**2+ZCONS1)-PMU0(JL)) * ZRII0
        ELSE
          ZI0(JL)=0.
        ENDIF
      ENDDO
!     ------------------------------------------------------------------

!*          3.     TRANSMITTANCE FUNCTIONS
!                  -----------------------



!*          3.1    INITIALIZATION AT THE TOP OF THE ATMOSPHERE
!                  -------------------------------------------

      DO JL=KIDIA,KFDIA
        PFRSOD (JL) = 0.
        PFRSOD5(JL) = ZI0 (JL)
        LLFLAG(JL) = .FALSE.
        ZPRWV  (JL) = 0.
        ZPRWV5 (JL) = 0.
      ENDDO

!*          3.2    CLOUD TRANSMITTANCE
!                  -------------------

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA

          IF (PCLC5(JL,JK).GT.ZEPSI) LLFLAG(JL)=.TRUE.
          IF (LLFLAG(JL)) THEN
            ZMMM(JL,JK) = ZDIF
          ELSE
            ZMMM(JL,JK) = ZMM(JL)
          ENDIF

          ZPMBM =(PAPHM1 (JL,JK)+PAPHM1 (JL,JK+1))/200.
          ZPMBM5=(PAPHM15(JL,JK)+PAPHM15(JL,JK+1))/200.

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)     

          IF ((PQLWP5(JL,JK)*1000.).GT.0.0) THEN
            ZLWGKG =PQLWP (JL,JK)*1000.
            ZLWGKG5=PQLWP5(JL,JK)*1000.
          ELSE
            ZLWGKG =0.
            ZLWGKG5=0.
          ENDIF
          IF ((PQIWP5(JL,JK)*1000.).GT.0.0) THEN
            ZIWGKG =PQIWP (JL,JK)*1000.
            ZIWGKG5=PQIWP5(JL,JK)*1000.
          ELSE
            ZIWGKG =0.
            ZIWGKG5=0.
          ENDIF
          IF (PCLC5(JL,JK).GT.(2.*ZEPSI)) THEN
            ZLWGKG =ZLWGKG /PCLC5(JL,JK) - PCLC(JL,JK)*
     &       ZLWGKG5/PCLC5(JL,JK)**2
            ZLWGKG5=ZLWGKG5/PCLC5(JL,JK)
            ZIWGKG =ZIWGKG /PCLC5(JL,JK) - PCLC(JL,JK)*
     &       ZIWGKG5/PCLC5(JL,JK)**2
            ZIWGKG5=ZIWGKG5/PCLC5(JL,JK)
          ELSE
            ZLWGKG =0.0
            ZLWGKG5=0.0
            ZIWGKG =0.0
            ZIWGKG5=0.0
          ENDIF
          ZFLWP (JL)=ZLWGKG *(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))/RG  +
     &     ZLWGKG5*(PAPHM1 (JL,JK+1)-PAPHM1 (JL,JK))/RG
          ZFLWP5(JL)=ZLWGKG5*(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))/RG   
          ZFIWP (JL)=ZIWGKG *(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))/RG  +
     &     ZIWGKG5*(PAPHM1 (JL,JK+1)-PAPHM1 (JL,JK))/RG
          ZFIWP5(JL)=ZIWGKG5*(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))/RG   

! --- EFFECTIVE RADIUS FOR ICE AND WATER PARTICLES

          ZRADLP (JL)=             -ZPMBM  *0.035
          ZRADLP5(JL)=(10. + (1000.-ZPMBM5)*0.035)
          ZRADIP5(JL)=REFFIA 

! --  SINGLE SCATTERING ALBEDO

          ZO1L = RYFWCC(1)
          ZO2L = RYFWCC(2)
          ZOL  = 0.5*(ZO1L + ZO2L)
          ZO1I = REBCUC(1) - REBCUD(1)*ZRADIP5(JL)
          ZO2I = REBCUC(2) - REBCUD(2)*ZRADIP5(JL)
          ZOI  = 0.5*(ZO1I + ZO2I)

! --  ASYMETRY FACTOR

          ZG1L = RYFWCF(1)
          ZG2L = RYFWCF(2)
          ZGL  = 0.5*(ZG1L + ZG2L)
          ZG1I = REBCUE(1) + REBCUF(1)*ZRADIP5(JL)
          ZG2I = REBCUE(2) + REBCUF(2)*ZRADIP5(JL)
          ZGI  = 0.5*(ZG1I + ZG2I)

! --- OPTICAL DEPTH

          ZTOL  = (1.-ZOL*ZGL)*ZFLWP (JL)*
     &     (RYFWCA(1) + RYFWCB(1)/ZRADLP5(JL)) -
     &     (1.-ZOL*ZGL)*ZFLWP5(JL)*RYFWCB(1)*ZRADLP(JL)/
     &     ZRADLP5(JL)**2
          ZTOL5 = (1.-ZOL*ZGL)*ZFLWP5(JL)*
     &     (RYFWCA(1) + RYFWCB(1)/ZRADLP5(JL))
          ZTOI  = (1.-ZOI*ZGI)*ZFIWP (JL)*
     &     (REBCUA(1) + REBCUB(1)/ZRADIP5(JL))
          ZTOI5 = (1.-ZOI*ZGI)*ZFIWP5(JL)*
     &     (REBCUA(1) + REBCUB(1)/ZRADIP5(JL))

! --- MIXING OF WATER AND ICE CLOUDS

          ZTAUMX  =  ZTOL  + ZTOI
          ZTAUMX5 =  ZTOL5 + ZTOI5

          ZTRC0 (JL,JK) = -ZMMM(JL,JK)*ZTAUMX*EXP(-ZMMM(JL,JK)*
     &     ZTAUMX5)     
          ZTRC05(JL,JK) =                     EXP(-ZMMM(JL,JK)*
     &     ZTAUMX5)     

        ENDDO
      ENDDO

!*          3.3    VERTICAL LOOP
!                  -------------   

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA

!*          PRECIPITABLE WATER
!           ------------------

          IF (PQM15(JL,JK).LT.0.) THEN
            ZQM1  (JL,JK) = 0.
            ZQM15 (JL,JK) = 0.
          ELSE
            ZQM1  (JL,JK) = PQM1 (JL,JK)
            ZQM15 (JL,JK) = PQM15(JL,JK)
          ENDIF

          ZPRWV  (JL) =  ZPRWV  (JL) +  ZMMM(JL,JK)*
     &     (ZQM1 (JL,JK)*(PAPM15(JL,JK)/ZP00)*
     &     SQRT(ZT00/PTM15(JL,JK))*(PAPHM15(JL,JK+1)-
     &     PAPHM15(JL,JK))/RG +
     &     ZQM15(JL,JK)*(PAPM1 (JL,JK)/ZP00)*
     &     SQRT(ZT00/PTM15(JL,JK))*(PAPHM15(JL,JK+1)-
     &     PAPHM15(JL,JK))/RG -
     &     PTM1 (JL,JK)/(2.*PTM15(JL,JK))*
     &     ZQM15(JL,JK)*(PAPM15(JL,JK)/ZP00)*
     &     SQRT(ZT00/PTM15(JL,JK))*(PAPHM15(JL,JK+1)-
     &     PAPHM15(JL,JK))/RG +
     &     ZQM15(JL,JK)*(PAPM15(JL,JK)/ZP00)*
     &     SQRT(ZT00/PTM15(JL,JK))*(PAPHM1 (JL,JK+1)-
     &     PAPHM1 (JL,JK))/RG )
          ZPRWV5 (JL) =  ZPRWV5 (JL) + ZMMM(JL,JK)*
     &     ZQM15(JL,JK)*(PAPM15(JL,JK)/ZP00)*
     &     SQRT(ZT00/PTM15(JL,JK))*(PAPHM15(JL,JK+1)-
     &     PAPHM15(JL,JK))/RG

!*          CLOUD TRANSMITTANCE   (MANABE AND STRICKLER 1964)
!           -------------------   ---------------------------

          IF (PCLC5(JL,JK).GT.ZEPSI) THEN
            ZTRCL (JL) =   -PCLC (JL,JK)*
     &       (1.-(1.+PCLC5(JL,JK)*LOG(ZTRC05(JL,JK)))*
     &       ZTRC05(JL,JK)**(PCLC5(JL,JK))) +
     &       PCLC5(JL,JK)**2*ZTRC0(JL,JK)*
     &       ZTRC05(JL,JK)**(PCLC5(JL,JK)-1.)  
            ZTRCL5(JL) = 1.-PCLC5(JL,JK)*(1.-ZTRC05(JL,JK)**(PCLC5(JL,
     &       JK)))      
          ELSE
            ZTRCL (JL) = 0.
            ZTRCL5(JL) = 1.
          ENDIF      

          PFRSOD (JL) = PFRSOD (JL)*ZTRCL5(JL) +
     &     PFRSOD5(JL)*ZTRCL (JL)
          PFRSOD5(JL) = PFRSOD5(JL)*ZTRCL5(JL)

        ENDDO
      ENDDO


!*          3.4 WATER VAPOUR TRANSMITTANCE  
!               --------------------------  

      DO JL=KIDIA,KFDIA
        ZTRWV  (JL) = -2.9*ZPRWV(JL)*
     &   ((1.+141.5*ZPRWV5(JL))**0.635 + 5.925*ZPRWV5(JL) -
     &   ZPRWV5(JL)*(0.635*141.5*(1.+141.5*ZPRWV5(JL))**
     &   (0.635-1.) + 5.925))/
     &   ((1.+141.5*ZPRWV5(JL))**0.635 + 5.925*ZPRWV5(JL))**2
        ZTRWV5 (JL) =  1. - 2.9*ZPRWV5(JL)/
     &   ((1.+141.5*ZPRWV5(JL))**0.635 + 5.925*ZPRWV5(JL))
        PFRSOD (JL) = PFRSOD (JL)*ZTRWV5(JL) +
     &   PFRSOD5(JL)*ZTRWV (JL)
        PFRSOD5(JL) = PFRSOD5(JL)*ZTRWV5(JL)
      ENDDO

!     ------------------------------------------------------------------

!*          4. ATTENUATION BY RAYLEIGH SCATTERING AND PERMANENT GASES
!              ------------------------------------------------------


      DO JL=KIDIA,KFDIA
        ZTRAY (JL) =-0.084*ZMM(JL)*ZCONS2*PAPHM1(JL,KLEV+1)/(2.*
     &   SQRT(ZMM(JL)*(ZCONS2*PAPHM15(JL,KLEV+1)+0.051)))
        ZTRAY5(JL) = 1.021 - 0.084*
     &   SQRT(ZMM(JL)*(ZCONS2*PAPHM15(JL,KLEV+1)+0.051))
        PFRSOD (JL) = PFRSOD (JL)*ZTRAY5(JL) +
     &   PFRSOD5(JL)*ZTRAY (JL)
        PFRSOD5(JL) = PFRSOD5(JL)*ZTRAY5(JL)
      ENDDO

!     ------------------------------------------------------------------

!*          5. ACCOUNTING FOR ATMOSPHERIC REFLECTANCE
!              --------------------------------------


      DO JL=KIDIA,KFDIA
        ZATMR (JL) =           0.4915*PCT (JL)
        ZATMR5(JL) = 0.0685  + 0.4915*PCT5(JL)
        PFRSOD (JL) =  PFRSOD (JL)/(1.- ZATMR5(JL)*PALB(JL)) +
     &   PFRSOD5(JL)*PALB(JL)*ZATMR(JL)/
     &   (1.- ZATMR5(JL)*PALB(JL))**2
        PFRSOD5(JL) =  PFRSOD5(JL)/(1.- ZATMR5(JL)*PALB(JL))    
        PFRSON (JL) = (1.-PALB(JL))*PFRSOD (JL)
        PFRSON5(JL) = (1.-PALB(JL))*PFRSOD5(JL)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SWSURFSTL
