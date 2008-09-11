!OPTIONS XOPT(HSFUN)
SUBROUTINE SWSURFSTL &
 & (  KIDIA   , KFDIA   , KLON   , KTDIA  , KLEV,&
 & PAPHM15 , PAPM15  , PTM15  , PQM15,&
 & PCLC5   , PCT5    , PQLWP5 , PQIWP5,&
 & PMU0    , PALB,&
 & PAPHM1  , PAPM1   , PTM1   , PQM1,&
 & PCLC    , PCT     , PQLWP  , PQIWP,&
 & PFRSON5 , PFRSOD5,&
 & PFRSON  , PFRSOD                            )  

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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY3  , ONLY : RII0
USE YOMCST   , ONLY : RG       
USE YOERDI   , ONLY : RRAE
USE YOECLOP  , ONLY : RYFWCA   ,RYFWCB   ,RYFWCC   ,RYFWCF   ,&
 & REBCUA   ,REBCUB   ,REBCUC   ,REBCUD   ,REBCUE   ,&
 & REBCUF   ,REFFIA  

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHM15(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPM15(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM15(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQM15(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLC5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCT5(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQLWP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQIWP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMU0(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALB(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHM1(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCT(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQLWP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQIWP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSON5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSOD5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSON(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSOD(KLON) 
!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

!-----------------------------------------------------------------------

!              ------------

REAL(KIND=JPRB) :: ZMM    (KLON)       , ZMMM   (KLON,KLEV)&
 & ,  ZPRWV5 (KLON)       , ZTRWV5 (KLON)&
 & ,  ZTRCL5 (KLON)       , ZTRAY5 (KLON) &
 & ,  ZATMR5 (KLON)       , ZI0    (KLON)   ,  ZFLWP5 (KLON)       , ZFIWP5 (KLON)&
 & ,  ZRADLP5(KLON)       , ZRADIP5(KLON)&
 & ,  ZTRC05(KLON,KLEV)   , ZQM15  (KLON,KLEV)  

REAL(KIND=JPRB) :: ZPRWV (KLON)       , ZTRWV (KLON)&
 & ,  ZTRCL (KLON)       , ZTRAY (KLON) &
 & ,  ZATMR (KLON)       &
 & ,  ZFLWP (KLON)       , ZFIWP (KLON)&
 & ,  ZRADLP(KLON)       ,  ZTRC0(KLON,KLEV)   , ZQM1  (KLON,KLEV)  

LOGICAL :: LLFLAG (KLON)

INTEGER(KIND=JPIM) :: JK, JL

REAL(KIND=JPRB) :: ZCONS1, ZCONS2, ZDIF, ZEPSI, ZG1I, ZG1L,&
 & ZG2I, ZG2L, ZGI, ZGL, ZIWGKG, ZIWGKG5, ZLWGKG, &
 & ZLWGKG5, ZO1I, ZO1L, ZO2I, ZO2L, ZOI, ZOL, &
 & ZP00, ZPMBM, ZPMBM5, ZRII0, ZT00, ZTAUMX, &
 & ZTAUMX5, ZTOI, ZTOI5, ZTOL, ZTOL5  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

IF (LHOOK) CALL DR_HOOK('SWSURFSTL',0,ZHOOK_HANDLE)
ZCONS1=RRAE*(RRAE+2.0_JPRB)
ZRII0=RII0
ZCONS2=949.E-8_JPRB

! --  REFERENCE TEMPERATURE AND PRESSURE

ZT00 = 273.16_JPRB
ZP00 = 101325._JPRB

! --  DIFFUSIVITY FACTOR

ZDIF = 5._JPRB/3._JPRB

!     ------------------------------------------------------------------

!*         1.     SECURITIES.
!                 -----------

ZEPSI = 1.E-10_JPRB

!     ------------------------------------------------------------------

!*         2.     MAGNIFICATION FACTOR AND CORRECTED ZENITH ANGLE
!                 -----------------------------------------------

DO JL=KIDIA,KFDIA
  ZMM(JL) = 35._JPRB/SQRT(1224._JPRB*PMU0(JL)**2 + 1.0_JPRB)

  IF (PMU0(JL) >= 1.E-10_JPRB) THEN
    ZI0(JL)=RRAE/(SQRT(PMU0(JL)**2+ZCONS1)-PMU0(JL)) * ZRII0
  ELSE
    ZI0(JL)=0.0_JPRB
  ENDIF
ENDDO
!     ------------------------------------------------------------------

!*          3.     TRANSMITTANCE FUNCTIONS
!                  -----------------------

!*          3.1    INITIALIZATION AT THE TOP OF THE ATMOSPHERE
!                  -------------------------------------------

DO JL=KIDIA,KFDIA
  PFRSOD (JL) = 0.0_JPRB
  PFRSOD5(JL) = ZI0 (JL)
  LLFLAG(JL) = .FALSE.
  ZPRWV  (JL) = 0.0_JPRB
  ZPRWV5 (JL) = 0.0_JPRB
ENDDO

!*          3.2    CLOUD TRANSMITTANCE
!                  -------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA

    IF (PCLC5(JL,JK) > ZEPSI) LLFLAG(JL)=.TRUE.
    IF (LLFLAG(JL)) THEN
      ZMMM(JL,JK) = ZDIF
    ELSE
      ZMMM(JL,JK) = ZMM(JL)
    ENDIF

    ZPMBM =(PAPHM1 (JL,JK)+PAPHM1 (JL,JK+1))/200._JPRB
    ZPMBM5=(PAPHM15(JL,JK)+PAPHM15(JL,JK+1))/200._JPRB

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)     

    IF ((PQLWP5(JL,JK)*1000._JPRB) > 0.0_JPRB) THEN
      ZLWGKG =PQLWP (JL,JK)*1000._JPRB
      ZLWGKG5=PQLWP5(JL,JK)*1000._JPRB
    ELSE
      ZLWGKG =0.0_JPRB
      ZLWGKG5=0.0_JPRB
    ENDIF
    IF ((PQIWP5(JL,JK)*1000._JPRB) > 0.0_JPRB) THEN
      ZIWGKG =PQIWP (JL,JK)*1000._JPRB
      ZIWGKG5=PQIWP5(JL,JK)*1000._JPRB
    ELSE
      ZIWGKG =0.0_JPRB
      ZIWGKG5=0.0_JPRB
    ENDIF
    IF (PCLC5(JL,JK) > (2.0_JPRB*ZEPSI)) THEN
      ZLWGKG =ZLWGKG /PCLC5(JL,JK) - PCLC(JL,JK)*ZLWGKG5/PCLC5(JL,JK)**2
      ZLWGKG5=ZLWGKG5/PCLC5(JL,JK)
      ZIWGKG =ZIWGKG /PCLC5(JL,JK) - PCLC(JL,JK)*ZIWGKG5/PCLC5(JL,JK)**2
      ZIWGKG5=ZIWGKG5/PCLC5(JL,JK)
    ELSE
      ZLWGKG =0.0_JPRB
      ZLWGKG5=0.0_JPRB
      ZIWGKG =0.0_JPRB
      ZIWGKG5=0.0_JPRB
    ENDIF
    ZFLWP (JL)=ZLWGKG *(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))/RG  +&
     & ZLWGKG5*(PAPHM1 (JL,JK+1)-PAPHM1 (JL,JK))/RG  
    ZFLWP5(JL)=ZLWGKG5*(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))/RG
    ZFIWP (JL)=ZIWGKG *(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))/RG  +&
     & ZIWGKG5*(PAPHM1 (JL,JK+1)-PAPHM1 (JL,JK))/RG  
    ZFIWP5(JL)=ZIWGKG5*(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))/RG

! --- EFFECTIVE RADIUS FOR ICE AND WATER PARTICLES

    ZRADLP (JL)=             -ZPMBM  *0.035_JPRB
    ZRADLP5(JL)=(10._JPRB + (1000._JPRB-ZPMBM5)*0.035_JPRB)
    ZRADIP5(JL)=REFFIA

! --  SINGLE SCATTERING ALBEDO

    ZO1L = RYFWCC(1)
    ZO2L = RYFWCC(2)
    ZOL  = 0.5_JPRB*(ZO1L + ZO2L)
    ZO1I = REBCUC(1) - REBCUD(1)*ZRADIP5(JL)
    ZO2I = REBCUC(2) - REBCUD(2)*ZRADIP5(JL)
    ZOI  = 0.5_JPRB*(ZO1I + ZO2I)

! --  ASYMETRY FACTOR

    ZG1L = RYFWCF(1)
    ZG2L = RYFWCF(2)
    ZGL  = 0.5_JPRB*(ZG1L + ZG2L)
    ZG1I = REBCUE(1) + REBCUF(1)*ZRADIP5(JL)
    ZG2I = REBCUE(2) + REBCUF(2)*ZRADIP5(JL)
    ZGI  = 0.5_JPRB*(ZG1I + ZG2I)

! --- OPTICAL DEPTH

    ZTOL  = (1.0_JPRB-ZOL*ZGL)*ZFLWP (JL)*&
     & (RYFWCA(1) + RYFWCB(1)/ZRADLP5(JL)) -&
     & (1.0_JPRB-ZOL*ZGL)*ZFLWP5(JL)*RYFWCB(1)*ZRADLP(JL)/&
     & ZRADLP5(JL)**2  
    ZTOL5 = (1.0_JPRB-ZOL*ZGL)*ZFLWP5(JL)*(RYFWCA(1) + RYFWCB(1)/ZRADLP5(JL))
    ZTOI  = (1.0_JPRB-ZOI*ZGI)*ZFIWP (JL)*(REBCUA(1) + REBCUB(1)/ZRADIP5(JL))
    ZTOI5 = (1.0_JPRB-ZOI*ZGI)*ZFIWP5(JL)*(REBCUA(1) + REBCUB(1)/ZRADIP5(JL))

! --- MIXING OF WATER AND ICE CLOUDS

    ZTAUMX  =  ZTOL  + ZTOI
    ZTAUMX5 =  ZTOL5 + ZTOI5

    ZTRC0 (JL,JK) = -ZMMM(JL,JK)*ZTAUMX*EXP(-ZMMM(JL,JK)*ZTAUMX5)
    ZTRC05(JL,JK) =                     EXP(-ZMMM(JL,JK)*ZTAUMX5)

  ENDDO
ENDDO

!*          3.3    VERTICAL LOOP
!                  -------------   

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA

!*          PRECIPITABLE WATER
!           ------------------

    IF (PQM15(JL,JK) < 0.0_JPRB) THEN
      ZQM1  (JL,JK) = 0.0_JPRB
      ZQM15 (JL,JK) = 0.0_JPRB
    ELSE
      ZQM1  (JL,JK) = PQM1 (JL,JK)
      ZQM15 (JL,JK) = PQM15(JL,JK)
    ENDIF

    ZPRWV  (JL) =  ZPRWV  (JL) +  ZMMM(JL,JK)*&
     & (ZQM1 (JL,JK)*(PAPM15(JL,JK)/ZP00)*&
     & SQRT(ZT00/PTM15(JL,JK))*(PAPHM15(JL,JK+1)-&
     & PAPHM15(JL,JK))/RG +&
     & ZQM15(JL,JK)*(PAPM1 (JL,JK)/ZP00)*&
     & SQRT(ZT00/PTM15(JL,JK))*(PAPHM15(JL,JK+1)-&
     & PAPHM15(JL,JK))/RG -&
     & PTM1 (JL,JK)/(2.0_JPRB*PTM15(JL,JK))*&
     & ZQM15(JL,JK)*(PAPM15(JL,JK)/ZP00)*&
     & SQRT(ZT00/PTM15(JL,JK))*(PAPHM15(JL,JK+1)-&
     & PAPHM15(JL,JK))/RG +&
     & ZQM15(JL,JK)*(PAPM15(JL,JK)/ZP00)*&
     & SQRT(ZT00/PTM15(JL,JK))*(PAPHM1 (JL,JK+1)-&
     & PAPHM1 (JL,JK))/RG )  
    ZPRWV5 (JL) =  ZPRWV5 (JL) + ZMMM(JL,JK)*&
     & ZQM15(JL,JK)*(PAPM15(JL,JK)/ZP00)*&
     & SQRT(ZT00/PTM15(JL,JK))*(PAPHM15(JL,JK+1)-&
     & PAPHM15(JL,JK))/RG  

!*          CLOUD TRANSMITTANCE   (MANABE AND STRICKLER 1964)
!           -------------------   ---------------------------

    IF (PCLC5(JL,JK) > ZEPSI) THEN
      ZTRCL (JL) =   -PCLC (JL,JK)*&
       & (1.0_JPRB-(1.0_JPRB+PCLC5(JL,JK)*LOG(ZTRC05(JL,JK)))*&
       & ZTRC05(JL,JK)**(PCLC5(JL,JK))) +&
       & PCLC5(JL,JK)**2*ZTRC0(JL,JK)*&
       & ZTRC05(JL,JK)**(PCLC5(JL,JK)-1.0_JPRB)    
      ZTRCL5(JL) = 1.0_JPRB-PCLC5(JL,JK)*(1.0_JPRB-ZTRC05(JL,JK)**(PCLC5(JL,&
       & JK)))        
    ELSE
      ZTRCL (JL) = 0.0_JPRB
      ZTRCL5(JL) = 1.0_JPRB
    ENDIF

    PFRSOD (JL) = PFRSOD (JL)*ZTRCL5(JL) +PFRSOD5(JL)*ZTRCL (JL)
    PFRSOD5(JL) = PFRSOD5(JL)*ZTRCL5(JL)

  ENDDO
ENDDO

!*          3.4 WATER VAPOUR TRANSMITTANCE  
!               --------------------------  

DO JL=KIDIA,KFDIA
  ZTRWV  (JL) = -2.9_JPRB*ZPRWV(JL)*&
   & ((1.0_JPRB+141.5_JPRB*ZPRWV5(JL))**0.635_JPRB + 5.925_JPRB*ZPRWV5(JL) -&
   & ZPRWV5(JL)*(0.635_JPRB*141.5_JPRB*(1.0_JPRB+141.5_JPRB*ZPRWV5(JL))**&
   & (0.635_JPRB-1.0_JPRB) + 5.925_JPRB))/&
   & ((1.0_JPRB+141.5_JPRB*ZPRWV5(JL))**0.635_JPRB + 5.925_JPRB*ZPRWV5(JL))**2  
  ZTRWV5 (JL) =  1.0_JPRB - 2.9_JPRB*ZPRWV5(JL)/&
   & ((1.0_JPRB+141.5_JPRB*ZPRWV5(JL))**0.635_JPRB + 5.925_JPRB*ZPRWV5(JL))  
  PFRSOD (JL) = PFRSOD (JL)*ZTRWV5(JL) +PFRSOD5(JL)*ZTRWV (JL)
  PFRSOD5(JL) = PFRSOD5(JL)*ZTRWV5(JL)
ENDDO

!     ------------------------------------------------------------------

!*          4. ATTENUATION BY RAYLEIGH SCATTERING AND PERMANENT GASES
!              ------------------------------------------------------

DO JL=KIDIA,KFDIA
  ZTRAY (JL) =-0.084_JPRB*ZMM(JL)*ZCONS2*PAPHM1(JL,KLEV+1)/(2.0_JPRB*&
   & SQRT(ZMM(JL)*(ZCONS2*PAPHM15(JL,KLEV+1)+0.051_JPRB)))  
  ZTRAY5(JL) = 1.021_JPRB - 0.084_JPRB*&
   & SQRT(ZMM(JL)*(ZCONS2*PAPHM15(JL,KLEV+1)+0.051_JPRB))  
  PFRSOD (JL) = PFRSOD (JL)*ZTRAY5(JL) +PFRSOD5(JL)*ZTRAY (JL)
  PFRSOD5(JL) = PFRSOD5(JL)*ZTRAY5(JL)
ENDDO

!     ------------------------------------------------------------------

!*          5. ACCOUNTING FOR ATMOSPHERIC REFLECTANCE
!              --------------------------------------

DO JL=KIDIA,KFDIA
  ZATMR (JL) =           0.4915_JPRB*PCT (JL)
  ZATMR5(JL) = 0.0685_JPRB  + 0.4915_JPRB*PCT5(JL)
  PFRSOD (JL) =  PFRSOD (JL)/(1.0_JPRB- ZATMR5(JL)*PALB(JL)) +&
   & PFRSOD5(JL)*PALB(JL)*ZATMR(JL)/&
   & (1.0_JPRB- ZATMR5(JL)*PALB(JL))**2  
  PFRSOD5(JL) =  PFRSOD5(JL)/(1.0_JPRB- ZATMR5(JL)*PALB(JL))
  PFRSON (JL) = (1.0_JPRB-PALB(JL))*PFRSOD (JL)
  PFRSON5(JL) = (1.0_JPRB-PALB(JL))*PFRSOD5(JL)
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SWSURFSTL',1,ZHOOK_HANDLE)
END SUBROUTINE SWSURFSTL
