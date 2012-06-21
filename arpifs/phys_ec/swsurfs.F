#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE SWSURFS
     &  (  KIDIA  , KFDIA  , KLON   , KTDIA  , KLEV 
     &  ,  PAPHM1 , PAPM1  , PTM1   , PQM1
     &  ,  PCLC   , PCT    , PQLWP  , PQIWP  
     &  ,  PMU0   , PALB
     &  ,  PFRSON , PFRSOD                            )

!**** *SWSURFS* - SIMPLIFIED SURFACE SOLAR RADIATION 

!     PURPOSE.
!     --------

!     COMPUTATION OF THE SOLAR RADIATION AT THE SURFACE
!     FROM ATWATER AND BALL (1981) FORMULATION (FOR TL/AD PURPOSES)


!**   INTERFACE.
!     ----------

!          *SWSURFS* IS CALLED FROM *CALLPAR*.


!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (REAL):

!    *PAPHM1*       PRESSURE AT HALF LEVELS                         PA
!    *PAPM1*        PRESSURE AT FULL LEVELS                         PA 
!    *PTM1*         TEMPERATURE AT T-1                              K
!    *PQM1*         SPECIFIC HUMIDITY AT T-1                      KG/KG
!    *PCLC*         CLOUD COVER
!    *PCT*          TOTAL CLOUD COVER
!    *PQLWP*        CLOUD LIQUID WATER CONTENT                    KG/KG
!    *PQIWP*        CLOUD ICE WATER CONTENT                       KG/KG
!    *PMU0*         COSINE OF SOLAR ZENITH ANGLE
!    *PALB*         SURFACE ALBEDO

!    OUTPUT PARAMETERS (REAL):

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
!     J.-F. MAHFOUF     E.C.M.W.F.    96/06/19.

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

      REAL PAPHM1(KLON,KLEV+1) ,  PAPM1(KLON,KLEV)
     &  ,  PCLC(KLON,KLEV)    
     &  ,  PQLWP(KLON,KLEV)    ,  PQIWP(KLON,KLEV)
     &  ,  PCT(KLON)           ,  PALB(KLON)
     &  ,  PMU0(KLON)          ,  PFRSON(KLON)
     &  ,  PFRSOD(KLON)
     &  ,  PQM1(KLON,KLEV)     ,  PTM1(KLON,KLEV)   

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      REAL ZMM   (KLON)       , ZMMM  (KLON,KLEV)
     &  ,  ZPRWV (KLON)       , ZTRWV (KLON)
     &  ,  ZTRCL (KLON)       , ZTRAY (KLON) 
     &  ,  ZATMR (KLON)       , ZI0   (KLON)   , ZMU0(KLON)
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
        PFRSOD(JL) = ZI0 (JL)
        LLFLAG(JL) = .FALSE.
        ZPRWV (JL) = 0.
      ENDDO

!*          3.2    CLOUD TRANSMITTANCE
!                  -------------------

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA

          IF (PCLC(JL,JK).GT.ZEPSI) LLFLAG(JL)=.TRUE.
          IF (LLFLAG(JL)) THEN
            ZMMM(JL,JK) = ZDIF
          ELSE
            ZMMM(JL,JK) = ZMM(JL)
          ENDIF
      
          ZPMBM=(PAPHM1(JL,JK)+PAPHM1(JL,JK+1))/200.

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)     

          ZLWGKG=MAX(PQLWP(JL,JK)*1000.,0.0)
          ZIWGKG=MAX(PQIWP(JL,JK)*1000.,0.0)
          IF (PCLC(JL,JK).GT.(2.*ZEPSI)) THEN
            ZLWGKG=ZLWGKG/PCLC(JL,JK)
            ZIWGKG=ZIWGKG/PCLC(JL,JK)
          ELSE
            ZLWGKG=0.0
            ZIWGKG=0.0
          ENDIF
          ZFLWP(JL)=ZLWGKG*(PAPHM1(JL,JK+1)-PAPHM1(JL,JK))/RG   
          ZFIWP(JL)=ZIWGKG*(PAPHM1(JL,JK+1)-PAPHM1(JL,JK))/RG   

! --- EFFECTIVE RADIUS FOR ICE AND WATER PARTICLES

          ZRADLP(JL)=(10. + (1000.-ZPMBM)*0.035)
          ZRADIP(JL)=REFFIA 

! --  SINGLE SCATTERING ALBEDO

          ZO1L = RYFWCC(1)
          ZO2L = RYFWCC(2)
          ZOL  = 0.5*(ZO1L + ZO2L)
          ZO1I = REBCUC(1) - REBCUD(1)*ZRADIP(JL)
          ZO2I = REBCUC(2) - REBCUD(2)*ZRADIP(JL)
          ZOI  = 0.5*(ZO1I + ZO2I)

! --  ASYMETRY FACTOR

          ZG1L = RYFWCF(1)
          ZG2L = RYFWCF(2)
          ZGL  = 0.5*(ZG1L + ZG2L)
          ZG1I = REBCUE(1) + REBCUF(1)*ZRADIP(JL)
          ZG2I = REBCUE(2) + REBCUF(2)*ZRADIP(JL)
          ZGI  = 0.5*(ZG1I + ZG2I)

! --- OPTICAL DEPTH

          ZTOL = (1.-ZOL*ZGL)*ZFLWP(JL)*(RYFWCA(1) + RYFWCB(1)/
     &     ZRADLP(JL))
          ZTOI = (1.-ZOI*ZGI)*ZFIWP(JL)*(REBCUA(1) + REBCUB(1)/
     &     ZRADIP(JL))

! --- MIXING OF WATER AND ICE CLOUDS

          ZTAUMX =  ZTOL + ZTOI

          ZTRC0(JL,JK) = EXP(-ZMMM(JL,JK)*ZTAUMX)     

        ENDDO
      ENDDO


!*          3.3    VERTICAL LOOP
!                  -------------   

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA

!*          PRECIPITABLE WATER
!           ------------------

          IF (PQM1(JL,JK).LT.0.) THEN
            ZQM1 (JL,JK) = 0.
          ELSE
            ZQM1 (JL,JK) = PQM1(JL,JK)
          ENDIF

          ZPRWV (JL) =  ZPRWV(JL) + 
     &     ZMMM(JL,JK)*ZQM1(JL,JK)*(PAPM1(JL,JK)/ZP00)*
     &     SQRT(ZT00/PTM1(JL,JK))*(PAPHM1(JL,JK+1)-
     &     PAPHM1(JL,JK))/RG

!*          CLOUD TRANSMITTANCE   (MANABE AND STRICKLER 1964)
!           -------------------   ---------------------------

          IF (PCLC(JL,JK).GT.ZEPSI) THEN
            ZTRCL(JL) = 1.-PCLC(JL,JK)*(1.-ZTRC0(JL,JK)**(PCLC(JL,
     &       JK)))      
          ELSE
            ZTRCL(JL) = 1.
          ENDIF      

          PFRSOD(JL) = PFRSOD(JL)*ZTRCL(JL)

        ENDDO
      ENDDO


!*          3.4 WATER VAPOUR TRANSMITTANCE  
!               --------------------------  

      DO JL=KIDIA,KFDIA
        ZTRWV (JL) = 1. - 2.9*ZPRWV(JL)/((1.+141.5* ZPRWV (JL))**0.635 +
     &   5.925*ZPRWV(JL))
        PFRSOD(JL) = PFRSOD(JL)*ZTRWV(JL)
      ENDDO

!     ------------------------------------------------------------------

!*          4. ATTENUATION BY RAYLEIGH SCATTERING AND PERMANENT GASES
!              ------------------------------------------------------


      DO JL=KIDIA,KFDIA
        ZTRAY(JL) = 1.021 - 0.084*
     &   SQRT(ZMM(JL)*(ZCONS2*PAPHM1(JL,KLEV+1)+0.051))
        PFRSOD(JL) = PFRSOD(JL)*ZTRAY(JL)
      ENDDO

!     ------------------------------------------------------------------

!*          5. ACCOUNTING FOR ATMOSPHERIC REFLECTANCE
!              --------------------------------------


      DO JL=KIDIA,KFDIA
        ZATMR(JL) = 0.0685  + 0.4915*PCT(JL)
        PFRSOD(JL) =  PFRSOD(JL)/(1.- ZATMR(JL)*PALB(JL))    
        PFRSON(JL) = (1.-PALB(JL))*PFRSOD(JL)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SWSURFS
