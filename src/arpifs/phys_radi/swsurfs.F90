!OPTIONS XOPT(HSFUN)
SUBROUTINE SWSURFS &
 & (  KIDIA  , KFDIA  , KLON   , KTDIA  , KLEV,&
 & PAPHM1 , PAPM1  , PTM1   , PQM1,&
 & PCLC   , PCT    , PQLWP  , PQIWP,&
 & PMU0   , PALB,&
 & PFRSON , PFRSOD                            )  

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHM1(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCT(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQLWP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQIWP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMU0(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALB(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSON(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSOD(KLON) 
!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

!-----------------------------------------------------------------------

!              ------------

REAL(KIND=JPRB) :: ZMM   (KLON)       , ZMMM  (KLON,KLEV)&
 & ,  ZPRWV (KLON)       , ZTRWV (KLON)&
 & ,  ZTRCL (KLON)       , ZTRAY (KLON) &
 & ,  ZATMR (KLON)       , ZI0   (KLON)   ,  ZFLWP (KLON)       , ZFIWP (KLON)&
 & ,  ZRADLP(KLON)       , ZRADIP(KLON)&
 & ,  ZTRC0(KLON,KLEV)   , ZQM1  (KLON,KLEV)  

LOGICAL :: LLFLAG (KLON)

INTEGER(KIND=JPIM) :: JK, JL

REAL(KIND=JPRB) :: ZCONS1, ZCONS2, ZDIF, ZEPSI, ZG1I, ZG1L,&
 & ZG2I, ZG2L, ZGI, ZGL, ZIWGKG, ZLWGKG, ZO1I, &
 & ZO1L, ZO2I, ZO2L, ZOI, ZOL, ZP00, ZPMBM, &
 & ZRII0, ZT00, ZTAUMX, ZTOI, ZTOL  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

IF (LHOOK) CALL DR_HOOK('SWSURFS',0,ZHOOK_HANDLE)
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
  PFRSOD(JL) = ZI0 (JL)
  LLFLAG(JL) = .FALSE.
  ZPRWV (JL) = 0.0_JPRB
ENDDO

!*          3.2    CLOUD TRANSMITTANCE
!                  -------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA

    IF (PCLC(JL,JK) > ZEPSI) LLFLAG(JL)=.TRUE.
    IF (LLFLAG(JL)) THEN
      ZMMM(JL,JK) = ZDIF
    ELSE
      ZMMM(JL,JK) = ZMM(JL)
    ENDIF

    ZPMBM=(PAPHM1(JL,JK)+PAPHM1(JL,JK+1))/200._JPRB

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)     

    ZLWGKG=MAX(PQLWP(JL,JK)*1000._JPRB,0.0_JPRB)
    ZIWGKG=MAX(PQIWP(JL,JK)*1000._JPRB,0.0_JPRB)
    IF (PCLC(JL,JK) > (2.0_JPRB*ZEPSI)) THEN
      ZLWGKG=ZLWGKG/PCLC(JL,JK)
      ZIWGKG=ZIWGKG/PCLC(JL,JK)
    ELSE
      ZLWGKG=0.0_JPRB
      ZIWGKG=0.0_JPRB
    ENDIF
    ZFLWP(JL)=ZLWGKG*(PAPHM1(JL,JK+1)-PAPHM1(JL,JK))/RG
    ZFIWP(JL)=ZIWGKG*(PAPHM1(JL,JK+1)-PAPHM1(JL,JK))/RG

! --- EFFECTIVE RADIUS FOR ICE AND WATER PARTICLES

    ZRADLP(JL)=(10._JPRB + (1000._JPRB-ZPMBM)*0.035_JPRB)
    ZRADIP(JL)=REFFIA

! --  SINGLE SCATTERING ALBEDO

    ZO1L = RYFWCC(1)
    ZO2L = RYFWCC(2)
    ZOL  = 0.5_JPRB*(ZO1L + ZO2L)
    ZO1I = REBCUC(1) - REBCUD(1)*ZRADIP(JL)
    ZO2I = REBCUC(2) - REBCUD(2)*ZRADIP(JL)
    ZOI  = 0.5_JPRB*(ZO1I + ZO2I)

! --  ASYMETRY FACTOR

    ZG1L = RYFWCF(1)
    ZG2L = RYFWCF(2)
    ZGL  = 0.5_JPRB*(ZG1L + ZG2L)
    ZG1I = REBCUE(1) + REBCUF(1)*ZRADIP(JL)
    ZG2I = REBCUE(2) + REBCUF(2)*ZRADIP(JL)
    ZGI  = 0.5_JPRB*(ZG1I + ZG2I)

! --- OPTICAL DEPTH

    ZTOL = (1.0_JPRB-ZOL*ZGL)*ZFLWP(JL)*(RYFWCA(1) + RYFWCB(1)/ZRADLP(JL))
    ZTOI = (1.0_JPRB-ZOI*ZGI)*ZFIWP(JL)*(REBCUA(1) + REBCUB(1)/ZRADIP(JL))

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

    IF (PQM1(JL,JK) < 0.0_JPRB) THEN
      ZQM1 (JL,JK) = 0.0_JPRB
    ELSE
      ZQM1 (JL,JK) = PQM1(JL,JK)
    ENDIF

    ZPRWV (JL) =  ZPRWV(JL) +&
     & ZMMM(JL,JK)*ZQM1(JL,JK)*(PAPM1(JL,JK)/ZP00)*&
     & SQRT(ZT00/PTM1(JL,JK))*(PAPHM1(JL,JK+1)-&
     & PAPHM1(JL,JK))/RG  

!*          CLOUD TRANSMITTANCE   (MANABE AND STRICKLER 1964)
!           -------------------   ---------------------------

    IF (PCLC(JL,JK) > ZEPSI) THEN
      ZTRCL(JL) = 1.0_JPRB-PCLC(JL,JK)*(1.0_JPRB-ZTRC0(JL,JK)**(PCLC(JL,JK)))
    ELSE
      ZTRCL(JL) = 1.0_JPRB
    ENDIF

    PFRSOD(JL) = PFRSOD(JL)*ZTRCL(JL)

  ENDDO
ENDDO

!*          3.4 WATER VAPOUR TRANSMITTANCE  
!               --------------------------  

DO JL=KIDIA,KFDIA
  ZTRWV (JL) = 1.0_JPRB - 2.9_JPRB*ZPRWV(JL)/((1.0_JPRB+141.5_JPRB* ZPRWV (JL))** &
   & 0.635_JPRB +&
   & 5.925_JPRB*ZPRWV(JL))  
  PFRSOD(JL) = PFRSOD(JL)*ZTRWV(JL)
ENDDO

!     ------------------------------------------------------------------

!*          4. ATTENUATION BY RAYLEIGH SCATTERING AND PERMANENT GASES
!              ------------------------------------------------------

DO JL=KIDIA,KFDIA
  ZTRAY(JL) = 1.021_JPRB - 0.084_JPRB*&
   & SQRT(ZMM(JL)*(ZCONS2*PAPHM1(JL,KLEV+1)+0.051_JPRB))  
  PFRSOD(JL) = PFRSOD(JL)*ZTRAY(JL)
ENDDO

!     ------------------------------------------------------------------

!*          5. ACCOUNTING FOR ATMOSPHERIC REFLECTANCE
!              --------------------------------------

DO JL=KIDIA,KFDIA
  ZATMR(JL) = 0.0685_JPRB  + 0.4915_JPRB*PCT(JL)
  PFRSOD(JL) =  PFRSOD(JL)/(1.0_JPRB- ZATMR(JL)*PALB(JL))
  PFRSON(JL) = (1.0_JPRB-PALB(JL))*PFRSOD(JL)
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SWSURFS',1,ZHOOK_HANDLE)
END SUBROUTINE SWSURFS
