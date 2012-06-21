!OPTIONS XOPT(HSFUN)
SUBROUTINE CUASCNAD &
   &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
   &, PTSPHY &
   &, PTENH5,   PQENH5,   PUEN5,    PVEN5 &
   &, PTEN5,    PQEN5,    PQSEN5,   PLITOT5 &
   &, PGEO5,    PGEOH5,   PAP5,     PAPH5 &
   &, PTENQ5,   PVERVEL5, pwubase5, KLWMIN &
   &, LDLAND,   LDCUM,    KTYPE,    KLAB &
   &, PTU5,     PQU5,     PLU5,     PUU5,     PVU5 &
   &, PMFU5,    PMFUB5,   PENTR5,   PLGLAC5 &
   &, PMFUS5,   PMFUQ5,   PMFUL5,   PLUDE5,   PDMFUP5 &
   &, KCBOT,    KCTOP,    KCTOP0,   KDPL &
   &, PTENH,    PQENH,    PUEN,     PVEN &
   &, PTEN,     PQEN,     PQSEN &
   &, PGEO,     PGEOH,    PAP,      PAPH &
   &, PTENQ,    PVERVEL,  pwubase &
   &, PTU,      PQU,      PLU,      PUU,      PVU &
   &, PMFU,     PMFUB,    PENTR,    PLGLAC &
   &, PMFUS,    PMFUQ,    PMFUL,    PLUDE,    PDMFUP )

!          THIS ROUTINE DOES THE CALCULATIONS FOR CLOUD ASCENTS
!          FOR CUMULUS PARAMETERIZATION
!          (Adjoint)

!          J.F. MAHFOUF      E.C.M.W.F.     16/01/97

!          Adapted from

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!          PURPOSE.
!          --------
!          TO PRODUCE CLOUD ASCENTS FOR CU-PARAMETRIZATION
!          (VERTICAL PROFILES OF T,Q,L,U AND V AND CORRESPONDING
!           FLUXES AS WELL AS PRECIPITATION RATES)

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUMASTRNAD*.

!          METHOD.
!          --------
!          LIFT SURFACE AIR DRY-ADIABATICALLY TO CLOUD BASE
!          AND THEN CALCULATE MOIST ASCENT FOR
!          ENTRAINING/DETRAINING PLUME.
!          ENTRAINMENT AND DETRAINMENT RATES DIFFER FOR
!          SHALLOW AND DEEP CUMULUS CONVECTION.
!          IN CASE THERE IS NO PENETRATIVE OR SHALLOW CONVECTION
!          CHECK FOR POSSIBILITY OF MID LEVEL CONVECTION
!          (CLOUD BASE VALUES CALCULATED IN *CUBASMC*)

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KLWMIN*       LEVEL OF MAXIMUM VERTICAL VELOCITY
!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL

!    INPUT PARAMETERS (REAL):

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                      S
!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS       (Trajectory)
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS    (Trajectory)
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)    (Trajectory)
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)    (Trajectory)
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)   (Trajectory)
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)(Trajectory)
!    *PQSEN5*       ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1) (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                (Trajectory)
!    *PLITOT5*      GRID MEAN LIQUID WATER+ICE CONTENT          (Trajectory)
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                 (Trajectory)
!    *PAP5*         PROVISIONAL PRESSURE ON FULL LEVELS         (Trajectory)
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS         (Trajectory)
!    *PTENQ5*       MOISTURE TENDENCY                           (Trajectory)
!    *PVERVEL5*     VERTICAL VELOCITY                           (Trajectory)

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS          K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS     KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)      M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)      M/S
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)      K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1) KG/KG
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)  KG/KG
!    *PGEO*         GEOPOTENTIAL                                 M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS           PA
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA
!    *PTENQ*        MOISTURE TENDENCY                            KG/(KG S)
!    *PVERVEL*      VERTICAL VELOCITY                            PA/S

!    INPUT PARAMETERS (LOGICAL):

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    UPDATED PARAMETERS (INTEGER):

!    *KLAB*         FLAG KLAB=1 FOR SUBCLOUD LEVELS
!                        KLAB=2 FOR CLOUD LEVELS

!    UPDATED PARAMETERS (REAL):

!    *PTU5*         TEMPERATURE IN UPDRAFTS                    (Trajectory) 
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS                 (Trajectory) 
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS           (Trajectory) 
!    *PUU5*         U-VELOCITY IN UPDRAFTS                     (Trajectory) 
!    *PVU5*         V-VELOCITY IN UPDRAFTS                     (Trajectory) 

!    *PTU*          TEMPERATURE IN UPDRAFTS                        K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                   KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS             KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                        M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                        M/S

!    OUTPUT PARAMETERS (INTEGER):

!    *KCTOP*        CLOUD TOP LEVEL
!    *KCTOP0*       FIRST GUESS OF CLOUD TOP LEVEL 
!    *KDPL*         DEPARTURE LEVEL

!    OUTPUT PARAMETERS (REAL):

!    *PMFU5*        MASSFLUX IN UPDRAFTS                       (Trajectory)
!    *PMFUB5*       MASSFLUX IN UPDRAFTS AT CLOUD BASE         (Trajectory)
!    *PENTR5*       FRACTIONAL MASS ENTRAINMENT RATE           (Trajectory)
!    *PMFUS5*       FLUX OF DRY STATIC ENERGY IN UPDRAFTS      (Trajectory)
!    *PMFUQ5*       FLUX OF SPEC. HUMIDITY IN UPDRAFTS         (Trajectory)
!    *PMFUL5*       FLUX OF LIQUID WATER IN UPDRAFTS           (Trajectory)
!    *PLUDE5*       DETRAINED LIQUID WATER                     (Trajectory)
!    *PLGLAC5*      FROZEN CLOUD WATER CONTENT                 (Trajectory)
!    *PDMFUP5*      FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS     (Trajectory)

!    *PMFU*         MASSFLUX IN UPDRAFTS                         KG/(M2*S)
!    *PMFUB*        MASSFLUX IN UPDRAFTS AT CLOUD BASE           KG/(M2*S)
!    *PENTR*        FRACTIONAL MASS ENTRAINMENT RATE              1/M
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS         J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS           KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS             KG/(M2*S)
!    *PLUDE*        DETRAINED LIQUID WATER                       KG/(M3*S)
!    *PLGLAC*       FROZEN CLOUD WATER CONTENT                   KG/KG
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS       KG/(M2*S)


!          EXTERNALS
!          ---------
!          *CUADJTQ*   ADJUST T AND Q DUE TO CONDENSATION IN ASCENT
!          *CUENTR*    CALCULATE ENTRAINMENT/DETRAINMENT RATES
!          *CUBASMC*   CALCULATE CLOUD BASE VALUES FOR MIDLEVEL CONVECTION
!          *CUADJTQAD* ADJUST T AND Q DUE TO CONDENSATION IN ASCENT
!          *CUENTRAD*  CALCULATE ENTRAINMENT/DETRAINMENT RATES
!          *CUBASMCAD* CALCULATE CLOUD BASE VALUES FOR MIDLEVEL CONVECTION

!          REFERENCE
!          ---------
!          (TIEDTKE,1989)

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
!             99-06-04 : Optimisation        D.SALMOND
!           2000-04-11 : modified flux limiter 
!                        as in nonlinear routine  - M. Janiskova

!----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RCPD     ,RETV     ,RLVTT    ,RLSTT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RALFDCP  ,RTWAT    ,RTBER    ,&
            &RTICE    ,RTICECU  ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R
USE YOECUMF  , ONLY : RMFCMIN  ,RPRCON   ,LMFDUDV
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1
USE YOECLDP  , ONLY : RLMIN


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA

!     DUMMY REAL SCALARS
REAL_B :: PTSPHY




REAL_B ::     PTENH5(KLON,KLEV),      PQENH5(KLON,KLEV),&
         &PUEN5(KLON,KLEV),       PVEN5(KLON,KLEV),&
         &PTEN5(KLON,KLEV),       PQEN5(KLON,KLEV),&
         &PGEO5(KLON,KLEV),       PGEOH5(KLON,KLEV+1),&
         &PAP5(KLON,KLEV),        PAPH5(KLON,KLEV+1),&
         &PQSEN5(KLON,KLEV),      PTENQ5(KLON,KLEV),&
         &PLITOT5(KLON,KLEV),&
         &PVERVEL5(KLON,KLEV)

REAL_B ::     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),&
         &PUEN(KLON,KLEV),        PVEN(KLON,KLEV),&
         &PTEN(KLON,KLEV),        PQEN(KLON,KLEV),&
         &PGEO(KLON,KLEV),        PGEOH(KLON,KLEV+1),&
         &PAP(KLON,KLEV),         PAPH(KLON,KLEV+1),&
         &PQSEN(KLON,KLEV),       PTENQ(KLON,KLEV),&
         &PVERVEL(KLON,KLEV)

REAL_B ::     PTU5(KLON,KLEV),        PQU5(KLON,KLEV),&
         &PUU5(KLON,KLEV),        PVU5(KLON,KLEV),&
         &PMFU5(KLON,KLEV),       PLGLAC5(KLON,KLEV),&
         &PMFUB5(KLON),           PENTR5(KLON),&
         &PMFUS5(KLON,KLEV),      PMFUQ5(KLON,KLEV),&
         &PLU5(KLON,KLEV),        PLUDE5(KLON,KLEV),&
         &PMFUL5(KLON,KLEV),      PDMFUP5(KLON,KLEV),&
         &pwubase5(klon)

REAL_B ::     PTU(KLON,KLEV),         PQU(KLON,KLEV),&
         &PUU(KLON,KLEV),         PVU(KLON,KLEV),&
         &PMFU(KLON,KLEV),        PLGLAC(KLON,KLEV),&
         &PMFUB(KLON),            PENTR(KLON),&
         &PMFUS(KLON,KLEV),       PMFUQ(KLON,KLEV),&
         &PLU(KLON,KLEV),         PLUDE(KLON,KLEV),&
         &PMFUL(KLON,KLEV),       PDMFUP(KLON,KLEV),&
         &pwubase(klon)

INTEGER_M ::  KLWMIN(KLON),           KTYPE(KLON),&
         &KLAB(KLON,KLEV),        KCBOT(KLON),&
         &KCTOP(KLON),            KCTOP0(KLON),&
         &KDPL(KLON)
LOGICAL  LDLAND(KLON),           LDCUM(KLON)

REAL_B ::     ZDMFEN5(KLON),          ZDMFDE5(KLON),&
         &ZMFUU5(KLON),           ZMFUV5(KLON),&
         &ZPBASE5(KLON),          ZQOLD5(KLON),&
         &ZLRAIN5(KLON,KLEV),     ZKINE5(KLON,KLEV),&
         &ZBUO5(KLON,KLEV),       ZLUOLD5(KLON),&
         &ZPRECIP5(KLON)
REAL_B ::     ZDLAND5(KLON)
REAL_B ::     ZPH5(KLON)

REAL_B ::     ZDMFEN(KLON),           ZDMFDE(KLON),&
         &ZMFUU(KLON),            ZMFUV(KLON),&
         &ZPBASE(KLON),           ZQOLD(KLON),&
         &ZLRAIN(KLON,KLEV),      ZKINE(KLON,KLEV),&
         &ZBUO(KLON,KLEV),        ZLUOLD(KLON),&
         &ZPRECIP(KLON)
REAL_B ::     ZDLAND(KLON)
REAL_B ::     ZPH(KLON)
LOGICAL  LLFLAG(KLON), LLFLAGUV(KLON), LLO1(KLON),LLO2, LLO3

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICALL, IK, IS, JK, JL, IKB

!     LOCAL REAL SCALARS
REAL_B :: CLCRIT, CLDMAX, CPRC2, CWDRAG, CWIFRAC, &
          &Z10S5, Z1S5, Z2S5, Z3S5, Z4S5, Z6S5, Z7S5, &
          &Z8S5, Z9S5, ZALFAW5, ZBC5, ZBE5, ZBUOC5, &
          &ZC5, ZCBF5, ZCONS2, ZD5, ZDFI5, ZDKBUO5, &
          &ZDKEN5, ZDMFDU5, ZDMFEU5, ZDNOPRC5, ZDPHI5, &
          &ZDT5, ZFAC5, ZFACBUO, ZINT5, ZKEDKE5, ZLCRIT5, &
          &ZLEEN5, ZLNEW5, ZMFMAX5, ZMFTEST5, ZMFULK5, &
          &ZMFUN5, ZMFUQK5, ZMFUSK5, ZOEALFA5, ZOEALFAP5, &
          &ZPRCDGW, ZPRCON5, ZQEEN5, ZQUDE5, ZRNEW5, &
          &ZROLD5, ZSCDE5, ZSEEN5, ZTGLACE, ZVI5, ZVV5, &
          &ZVW5, ZWU5, ZZ5, ZZCO5
REAL_B ::  ZCHANGE5,ZXS5,ZXE5


!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
!----------------------------------------------------------------------

!*    1.           SPECIFY PARAMETERS
!                  ------------------

ZCONS2=_ONE_/(RG*PTSPHY)
ZTGLACE=RTT  -13._JPRB
ZFACBUO=_HALF_/(_ONE_+_HALF_)
ZPRCDGW=RPRCON/RG
CLCRIT=0.5E-3_JPRB
CLDMAX=5.E-3_JPRB
CWIFRAC=_HALF_
CPRC2=_HALF_
CWDRAG=(3._JPRB/8._JPRB)*0.506_JPRB/0.2_JPRB/RG


!----------------------------------------------------------------------

!     2.           SET DEFAULT VALUES
!                  ------------------

LLO3=.FALSE.
DO JL=KIDIA,KFDIA
  ZMFUU5(JL)=_ZERO_
  ZMFUV5(JL)=_ZERO_
  ZLUOLD5(JL)=_ZERO_
  IF(.NOT.LDCUM(JL)) THEN
    KCBOT(JL)=-1
    PMFUB5(JL)=_ZERO_
    PQU5(JL,KLEV)=_ZERO_
    KTYPE(JL)=0
  ENDIF
ENDDO

! initalize various quantities
! note that liquid water and kinetic energy at cloud base is 
! preserved from cubase

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    if (jk /= kcbot(jl)) then 
      PLU5(JL,JK)=_ZERO_
      ZKINE5(JL,JK)=_ZERO_
    endif
    PMFU5(JL,JK)=_ZERO_
    PMFUS5(JL,JK)=_ZERO_
    PMFUQ5(JL,JK)=_ZERO_
    PMFUL5(JL,JK)=_ZERO_
    PLUDE5(JL,JK)=_ZERO_
    PLGLAC5(JL,JK)=_ZERO_
    PDMFUP5(JL,JK)=_ZERO_
    ZLRAIN5(JL,JK)=_ZERO_
    ZBUO5(JL,JK)=_ZERO_
    IF(.NOT.LDCUM(JL).OR.KTYPE(JL) == 3) KLAB(JL,JK)=0
    IF(.NOT.LDCUM(JL).AND.PAPH5(JL,JK) < 4.E4_JPRB) KCTOP0(JL)=JK
  ENDDO
ENDDO
!DIR$ IVDEP
!OCL NOVREC
DO JL=KIDIA,KFDIA
  IF(LDLAND(JL)) THEN
    ZDLAND5(JL)=3.0E4_JPRB
    if(ldcum(jl)) then
      ZDPHI5=PGEOH5(JL,KCTOP0(JL))-PGEOH5(JL,KCBOT(JL))
      IF(PTU5(JL,KCTOP0(JL)) >= ZTGLACE) THEN
        ZDLAND5(JL)=ZDPHI5
      ENDIF
!jfm         ZDLAND5(JL)=MAX(3.0E4,ZDLAND5(JL))
!jfm         ZDLAND5(JL)=MIN(5.0E4,ZDLAND5(JL))
      IF (ZDLAND5(JL) < 3.0E4_JPRB) THEN
        ZDLAND5(JL) = 3.0E4_JPRB
      ELSEIF (ZDLAND5(JL) > 5.0E4_JPRB) THEN
        ZDLAND5(JL) = 5.0E4_JPRB
      ENDIF
    endif
  ENDIF
  if(ktype(jl) == 3) then
    LDCUM(JL)=.FALSE.
  endif
ENDDO


!----------------------------------------------------------------------

!     3.0          INITIALIZE VALUES AT LI LEVEL
!                  ----------------------------------

DO JL=KIDIA,KFDIA
  KCTOP(JL)=kcbot(jl)
  if(ldcum(jl)) then
    ikb=kcbot(jl)
    ZKINE5(JL,ikb)=0.5*pwubase5(jl)**2
    PMFU5(JL,IKB)=PMFUB5(JL)
    PMFUS5(JL,IKB)=PMFUB5(JL)*(RCPD*PTU5(JL,IKB)+PGEOH5(JL,IKB))
    PMFUQ5(JL,IKB)=PMFUB5(JL)*PQU5(JL,IKB)
    PMFUL5(JL,IKB)=PMFUB5(JL)*PLU5(JL,IKB)
  IF(LMFDUDV) THEN
  ! IKB=KLEV
  ! ikb=kcbot(jl)
    ikb=kdpl(jl)
    ZMFUU5(JL)=PMFUB5(JL)*PUU5(JL,ikb)
    ZMFUV5(JL)=PMFUB5(JL)*PVU5(JL,ikb)
  ENDIF
  endif
ENDDO


!----------------------------------------------------------------------

!     4.           DO ASCENT: SUBCLOUD LAYER (KLAB=1) ,CLOUDS (KLAB=2)
!                  BY DOING FIRST DRY-ADIABATIC ASCENT AND THEN
!                  BY ADJUSTING T,Q AND L ACCORDINGLY IN *CUADJTQ*,
!                  THEN CHECK FOR BUOYANCY AND SET FLAGS ACCORDINGLY
!                  -------------------------------------------------

DO JK=KLEV-1,3,-1

!                  SPECIFY CLOUD BASE VALUES FOR MIDLEVEL CONVECTION
!                  IN *CUBASMCN* IN CASE THERE IS NOT ALREADY CONVECTION
!                  ----------------------------------------------------

  IK=JK
  CALL CUBASMCN &
   &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
   &, IK &
   &, PTEN5,    PQEN5,    PQSEN5,   PUEN5,    PVEN5 &
   &, PVERVEL5, PGEO5,    PGEOH5,   LDCUM,    KTYPE,    KLAB &
   &, KCBOT,    PMFU5,    PMFUB5,   PENTR5,   ZLRAIN5 &
   &, PTU5,     PQU5,     PLU5,     PUU5,     PVU5 &
   &, PMFUS5,   PMFUQ5,   PMFUL5,   PDMFUP5,  ZMFUU5,   ZMFUV5)

  IS=0
  DO JL=KIDIA,KFDIA
    ZPRECIP5(JL)=_ZERO_
    LLO1(JL)=.FALSE.
    IS=IS+KLAB(JL,JK+1)
    IF(KLAB(JL,JK+1) == 0) KLAB(JL,JK)=0
    IF((ldcum(jl).and.KLAB(JL,JK+1) == 2).or.&
     &(ktype(jl) == 3 .and. KLAB(JL,JK+1) == 1)) THEN
      LLFLAG(JL)=.TRUE.
    ELSE
      LLFLAG(JL)=.FALSE.
    ENDIF
    IF(KLAB(JL,JK+1) > 0) THEN
      LLFLAGUV(JL)=.TRUE.
    ELSE
      LLFLAGUV(JL)=.FALSE.
    ENDIF
    ZPH5(JL)=PAPH5(JL,JK)
    IF(KTYPE(JL) == 3.AND.JK == KCBOT(JL)) THEN
      ZMFMAX5=(PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2
      IF(PMFUB5(JL) > ZMFMAX5) THEN
        ZFAC5=ZMFMAX5/PMFUB5(JL)
        PMFU5(JL,JK+1)=PMFU5(JL,JK+1)*ZFAC5
        PMFUS5(JL,JK+1)=PMFUS5(JL,JK+1)*ZFAC5
        PMFUQ5(JL,JK+1)=PMFUQ5(JL,JK+1)*ZFAC5
        ZMFUU5(JL)=ZMFUU5(JL)*ZFAC5
        ZMFUV5(JL)=ZMFUV5(JL)*ZFAC5
        PMFUB5(JL)=ZMFMAX5
      ENDIF
    ENDIF
  ENDDO

  IF(IS > 0) LLO3=.TRUE.


!*                  SPECIFY ENTRAINMENT RATES IN *CUENTR*
!                   -------------------------------------

  IK=JK
  CALL CUENTR &
   &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
   &, IK,       KLWMIN,   KTYPE,    KCBOT,    KCTOP0 &
   &, LDCUM,    LLO3 &
   &, PTENH5,   PQENH5,   PTENQ5,   PAPH5,    PAP5 &
   &, PMFU5,    PENTR5 &
   &, ZPBASE5,  ZDMFEN5,  ZDMFDE5 )



!                  DO ADIABATIC ASCENT FOR ENTRAINING/DETRAINING PLUME
!                  ---------------------------------------------------

  IF(LLO3) THEN

    DO JL=KIDIA,KFDIA
      IF(LLFLAG(JL)) THEN
!jfm        ZDMFDE5(JL)=MIN(ZDMFDE5(JL),0.75*PMFU5(JL,JK+1))
        IF (ZDMFDE5(JL) > 0.75_JPRB*PMFU5(JL,JK+1)) THEN
          ZDMFDE5(JL) = 0.75_JPRB*PMFU5(JL,JK+1)
        ENDIF
        IF(JK < KCBOT(JL)) THEN
          ZMFMAX5=(PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2
          if(ktype(jl)==2.and.ptsphy>1800._JPRB) ZMFMAX5=ZMFMAX5*3._JPRB
          ZXS5=MAX(PMFU5(JL,JK+1)-ZMFMAX5,_ZERO_)
          ZMFTEST5=PMFU5(JL,JK+1)+ZDMFEN5(JL)-ZDMFDE5(JL)
          ZCHANGE5=MAX(ZMFTEST5-ZMFMAX5,_ZERO_)
          ZXE5=MAX(ZCHANGE5-ZXS5,_ZERO_)
          ZDMFEN5(JL)=ZDMFEN5(JL)-ZXE5
          ZCHANGE5=ZCHANGE5-ZXE5
          ZDMFDE5(JL)=ZDMFDE5(JL)+ZCHANGE5
        ENDIF
        
        PMFU5(JL,JK)=PMFU5(JL,JK+1)+ZDMFEN5(JL)-ZDMFDE5(JL)
        ZQEEN5=PQENH5(JL,JK+1)*ZDMFEN5(JL)
        ZSEEN5=(RCPD*PTENH5(JL,JK+1)+PGEOH5(JL,JK+1))*ZDMFEN5(JL)
        IF (PLITOT5(JL,JK) > RLMIN) THEN
          ZLEEN5=PLITOT5(JL,JK)*ZDMFEN5(JL)
        ELSE
          ZLEEN5=_ZERO_
        ENDIF
        ZSCDE5=(RCPD*PTU5(JL,JK+1)+PGEOH5(JL,JK+1))*ZDMFDE5(JL)
        ZQUDE5=PQU5(JL,JK+1)*ZDMFDE5(JL)
        PLUDE5(JL,JK)=PLU5(JL,JK+1)*ZDMFDE5(JL)
        ZMFUSK5=PMFUS5(JL,JK+1)+ZSEEN5-ZSCDE5
        ZMFUQK5=PMFUQ5(JL,JK+1)+ZQEEN5-ZQUDE5
        ZMFULK5=PMFUL5(JL,JK+1)+ZLEEN5-PLUDE5(JL,JK)
!jfm            PLU5(JL,JK)=ZMFULK5*(1./MAX(RMFCMIN,PMFU5(JL,JK)))
!jfm            PQU5(JL,JK)=ZMFUQK5*(1./MAX(RMFCMIN,PMFU5(JL,JK)))
!jfm            PTU5(JL,JK)=(ZMFUSK5*(1./MAX(RMFCMIN,PMFU5(JL,JK)))-
!jfm     1               PGEOH5(JL,JK))/RCPD
!jfm            PTU5(JL,JK)=MAX(100.,PTU5(JL,JK))
!jfm            PTU5(JL,JK)=MIN(400.,PTU5(JL,JK))
        IF (PMFU5(JL,JK) < RMFCMIN) THEN
          Z2S5 = _ONE_/RMFCMIN
        ELSE
          Z2S5 = _ONE_/PMFU5(JL,JK)
        ENDIF
        PLU5(JL,JK)=ZMFULK5*Z2S5
        PQU5(JL,JK)=ZMFUQK5*Z2S5
        PTU5(JL,JK)=(ZMFUSK5*Z2S5-PGEOH5(JL,JK))/RCPD
        IF (PTU5(JL,JK) > 400._JPRB) THEN
          PTU5(JL,JK) = 400._JPRB
        ELSEIF (PTU5(JL,JK) < 100._JPRB) THEN
          PTU5(JL,JK) = 100._JPRB
        ENDIF

        ZQOLD5(JL)=PQU5(JL,JK)
        ZLRAIN5(JL,JK)=ZLRAIN5(JL,JK+1)*(PMFU5(JL,JK+1)-ZDMFDE5(JL))*Z2S5
        ZLUOLD5(JL)=PLU5(JL,JK)
      ELSE
        ZQOLD5(JL)=_ZERO_
      ENDIF
!*UPG PB
        ! reset to environmental values if below departure level
      IF ( JK > KDPL(JL) ) THEN
         PTU5(JL,JK)=PTEN5(JL,JK)
         PQU5(JL,JK)=PQEN5(JL,JK)
         PLU5(JL,JK)=_ZERO_
         ZLUOLD5(JL)=PLU5(JL,JK)
      ENDIF
!*UPG PB
    ENDDO


!                  DO CORRECTIONS FOR MOIST ASCENT
!                  BY ADJUSTING T,Q AND L IN *CUADJTQTL*
!                  -------------------------------------

    IK=JK
    ICALL=1

    CALL CUADJTQ &
     &( KIDIA,    KFDIA,   KLON,     KTDIA,    KLEV &
     &, IK &
     &, ZPH5,     PTU5,    PQU5,     LLFLAG,  ICALL )

!DIR$ IVDEP
!OCL NOVREC
  IF (LPHYLIN) THEN
    DO JL=KIDIA,KFDIA
      IF(LLFLAG(JL).AND.PQU5(JL,JK) /= ZQOLD5(JL)) THEN
        ZOEALFA5  = _HALF_*(TANH(RLPAL1*(PTU5(JL,JK  )-RLPTRC))+_ONE_)
        ZOEALFAP5 = _HALF_*(TANH(RLPAL1*(PTU5(JL,JK+1)-RLPTRC))+_ONE_)
        PLGLAC5(JL,JK)=PLU5(JL,JK)*((_ONE_-ZOEALFA5)-(_ONE_-ZOEALFAP5))
        PTU5(JL,JK)=PTU5(JL,JK)+RALFDCP*PLGLAC5(JL,JK)
      ENDIF
    ENDDO

  ELSE

    DO JL=KIDIA,KFDIA
      IF(LLFLAG(JL).AND.PQU5(JL,JK) /= ZQOLD5(JL)) THEN
        PLGLAC5(JL,JK)=PLU5(JL,JK)*((_ONE_-FOEALFA(PTU5(JL,JK)))-&
         &(_ONE_-FOEALFA(PTU5(JL,JK+1))))
        PTU5(JL,JK)=PTU5(JL,JK)+RALFDCP*PLGLAC5(JL,JK)
      ENDIF
    ENDDO

  ENDIF

    DO JL=KIDIA,KFDIA
      IF(LLFLAG(JL).AND.PQU5(JL,JK) /= ZQOLD5(JL)) THEN
        KLAB(JL,JK)=2
        PLU5(JL,JK)=PLU5(JL,JK)+ZQOLD5(JL)-PQU5(JL,JK)
        ZBC5=PTU5(JL,JK)*(_ONE_+RETV*PQU5(JL,JK)-PLU5(JL,JK+1)-&
         &ZLRAIN5(JL,JK+1))
        ZBE5=PTENH5(JL,JK)*(_ONE_+RETV*PQENH5(JL,JK))
        ZBUO5(JL,JK)=ZBC5-ZBE5

! set flags in case of midlevel convection

        if(ktype(jl) == 3 .and. klab(jl,jk+1)== 1) then
          if(zbuo5(JL,JK) > -_HALF_) then
            ldcum(jl)=.true.
            kctop(jl)=jk
            zkine5(jl,jk)=_HALF_
          ELSE
            KLAB(JL,JK)=0
            PMFU5(JL,JK)=_ZERO_
            PLUDE5(JL,JK)=_ZERO_
            PLU5(JL,JK)=_ZERO_
          ENDIF
        endif

        if(klab(jl,jk+1) == 2) then

          IF(ZBUO5(JL,JK) < _ZERO_.AND.KLAB(JL,JK+1) == 2) THEN
            PTENH5(JL,JK)=_HALF_*(PTEN5(JL,JK)+PTEN5(JL,JK-1))
            PQENH5(JL,JK)=_HALF_*(PQEN5(JL,JK)+PQEN5(JL,JK-1))
            ZBUO5(JL,JK)=ZBC5-PTENH5(JL,JK)*(_ONE_+RETV*PQENH5(JL,JK))
          ENDIF
          ZBUOC5=(ZBUO5(JL,JK)/(PTENH5(JL,JK)*(_ONE_+RETV*PQENH5(JL,&
           &JK)))&
           &+ZBUO5(JL,JK+1)/(PTENH5(JL,JK+1)*(_ONE_+RETV*&
           &PQENH5(JL,JK+1))))*_HALF_
          ZDKBUO5=(PGEOH5(JL,JK)-PGEOH5(JL,JK+1))*ZFACBUO*ZBUOC5
!jfm            ZDKEN5=MIN(1.,(1 + RG*CWDRAG)* 
!jfm     1            ZDMFEN5(JL)/MAX(RMFCMIN,PMFU5(JL,JK+1)))
          IF (PMFU5(JL,JK+1) < RMFCMIN) THEN
            Z3S5 = _ONE_/RMFCMIN
          ELSE
            Z3S5 = _ONE_/PMFU5(JL,JK+1)
          ENDIF
!
! either use entrainment rate or if zero
! use detrainmnet rate as a subsitute for 
! mixing and "pressure" gradient term in upper
! troposphere
!          
          if(zdmfen5(jl) > _ZERO_)then
           IF (((_ONE_ + RG*CWDRAG)* ZDMFEN5(JL)*Z3S5) < _ONE_) THEN
             ZDKEN5 = (_ONE_ + RG*CWDRAG)* ZDMFEN5(JL)*Z3S5
           ELSE
             ZDKEN5 = _ONE_
           ENDIF
          else
           IF (((_ONE_ + RG*CWDRAG)* ZDMFDE5(JL)*Z3S5) < _ONE_) THEN
             ZDKEN5 = (_ONE_ + RG*CWDRAG)* ZDMFDE5(JL)*Z3S5
           ELSE
             ZDKEN5 = _ONE_
           ENDIF
          end if           
          ZKINE5(JL,JK)=(ZKINE5(JL,JK+1)*(1-ZDKEN5)+ZDKBUO5)/(1+ZDKEN5)
          IF(ZBUO5(JL,JK) < _ZERO_.AND.KLAB(JL,JK+1) == 2) THEN
!jfm               ZKEDKE5=ZKINE5(JL,JK)/MAX(1.E-10,ZKINE5(JL,JK+1))
!jfm               ZKEDKE5=MAX(0.,MIN(1.,ZKEDKE5))
            IF (ZKINE5(JL,JK+1) < 1.E-10_JPRB) THEN
              Z4S5 = 1.E-10_JPRB
            ELSE
              Z4S5 = ZKINE5(JL,JK+1)
            ENDIF
            ZKEDKE5= ZKINE5(JL,JK)/Z4S5
            IF (ZKEDKE5 > _ONE_) THEN
              ZKEDKE5 = _ONE_
            ELSEIF (ZKEDKE5 < _ZERO_) THEN
              ZKEDKE5 = _ZERO_
            ENDIF
            ZMFUN5=SQRT(ZKEDKE5)*PMFU5(JL,JK+1)
!jfm               ZDMFDE5(JL)=MAX(ZDMFDE5(JL),PMFU5(JL,JK+1)-ZMFUN5)
            IF ((PMFU5(JL,JK+1)-ZMFUN5) > ZDMFDE5(JL)) THEN
              ZDMFDE5(JL) = PMFU5(JL,JK+1)-ZMFUN5
            ENDIF
            PLUDE5(JL,JK)=PLU5(JL,JK+1)*ZDMFDE5(JL)
            PMFU5(JL,JK)=PMFU5(JL,JK+1)+ZDMFEN5(JL)-ZDMFDE5(JL)
          ENDIF
!*UPG PB
           ! Erase values if below departure level
          IF ( JK > KDPL(JL) ) THEN
             PMFU5(JL,JK)=PMFU5(JL,JK+1)
             ZKINE5(JL,JK)=_HALF_
          ENDIF
!*UPG PB
          IF(ZKINE5(JL,JK) > _ZERO_.AND.PMFU5(JL,JK) > _ZERO_) THEN
            KCTOP(JL)=JK
            LLO1(JL)=.TRUE.
          ELSE
            KLAB(JL,JK)=0
            PMFU5(JL,JK)=_ZERO_
            ZKINE5(JL,JK)=_ZERO_
            ZDMFDE5(JL)=PMFU5(JL,JK+1)
            PLUDE5(JL,JK)=PLU5(JL,JK+1)*ZDMFDE5(JL)
          ENDIF
        ENDIF
      ENDIF
    ENDDO

!              CALCULATE PRECIPITATION RATE BY
!              ANALYTIC INTEGRATION OF EQUATION FOR L


    DO JL=KIDIA,KFDIA
      IF(LLO1(JL)) THEN
        IF(LDLAND(JL)) THEN
          ZDNOPRC5=ZDLAND5(JL)
        ELSE
          ZDNOPRC5=1.5E4_JPRB
        ENDIF
        zdnoprc5=_ZERO_
        IF(ZPBASE5(JL)-PAPH5(JL,JK) > ZDNOPRC5 .AND. PLU5(JL,JK) > 1.E-10_JPRB) THEN
!jfm            ZWU5=MIN(10.,SQRT(2.*MAX(0.1,ZKINE5(JL,JK+1))))
          IF (ZKINE5(JL,JK+1) < 0.1_JPRB) THEN
            Z6S5 = SQRT(_TWO_*0.1_JPRB)
          ELSE
            Z6S5 = SQRT(_TWO_*ZKINE5(JL,JK+1))
          ENDIF
          IF (Z6S5 < 10._JPRB) THEN
            ZWU5 = Z6S5
          ELSE
            ZWU5 = 10._JPRB
          ENDIF
          ZPRCON5=ZPRCDGW/(0.75_JPRB*ZWU5)

!           PARAMETERS FOR BERGERON-FINDEISEN PROCESS (T < -5C)

!jfm            ZDT5=MIN(RTBER-RTICE,MAX(RTBER-PTU5(JL,JK),0.))
          IF ((RTBER-PTU5(JL,JK)) > _ZERO_) THEN
            Z7S5 = RTBER-PTU5(JL,JK)
          ELSE
            Z7S5 = _ZERO_
          ENDIF
          IF ((RTBER-RTICE) < Z7S5) THEN
            ZDT5 = RTBER-RTICE
          ELSE
            ZDT5 = Z7S5
          ENDIF
          ZCBF5=1+CPRC2*SQRT(ZDT5)
          ZZCO5=ZPRCON5*ZCBF5
          ZLCRIT5=CLCRIT/ZCBF5

          ZDFI5=PGEOH5(JL,JK)-PGEOH5(JL,JK+1)
          ZC5=(PLU5(JL,JK)-ZLUOLD5(JL))
          ZD5=ZZCO5*(_ONE_-EXP(-(PLU5(JL,JK)/ZLCRIT5)**2))*ZDFI5
          ZINT5=EXP(-ZD5)
          ZLNEW5=ZLUOLD5(JL)*ZINT5+ZC5/ZD5*(_ONE_-ZINT5)
!jfm            ZLNEW5=MAX(0.,MIN(PLU5(JL,JK),ZLNEW5))
!jfm            ZLNEW5=MIN(CLDMAX,ZLNEW5)
!jfm            ZPRECIP5(JL)=MAX(0.,ZLUOLD5(JL)+ZC5-ZLNEW5)
          IF (PLU5(JL,JK) < ZLNEW5) THEN
            Z8S5 = PLU5(JL,JK)
          ELSE
            Z8S5 =  ZLNEW5
          ENDIF
          IF (Z8S5 < _ZERO_) THEN
            ZLNEW5 = _ZERO_
          ELSE
            ZLNEW5 = Z8S5
          ENDIF
          IF (ZLNEW5 > CLDMAX) THEN
            ZLNEW5 = CLDMAX
          ENDIF
          IF ((ZLUOLD5(JL)+ZC5-ZLNEW5) > _ZERO_) THEN
            ZPRECIP5(JL) = ZLUOLD5(JL)+ZC5-ZLNEW5
          ELSE
            ZPRECIP5(JL) = _ZERO_
          ENDIF
          PDMFUP5(JL,JK)=ZPRECIP5(JL)*PMFU5(JL,JK)
          ZLRAIN5(JL,JK)=ZLRAIN5(JL,JK)+ZPRECIP5(JL)
          PLU5(JL,JK)=ZLNEW5
        ENDIF
      ENDIF
    ENDDO

IF (LPHYLIN) THEN

    DO JL=KIDIA,KFDIA
      IF(LLO1(JL)) THEN
        IF(ZLRAIN5(JL,JK) > _ZERO_) THEN
          ZVW5=21.18_JPRB*ZLRAIN5(JL,JK)**0.2_JPRB
          ZVI5=CWIFRAC*ZVW5
          ZALFAW5=_HALF_*(TANH(RLPAL1*(PTU5(JL,JK)-RLPTRC))+_ONE_)
          ZVV5=ZALFAW5*ZVW5+(_ONE_-ZALFAW5)*ZVI5
          ZROLD5=ZLRAIN5(JL,JK)-ZPRECIP5(JL)
          ZC5=ZPRECIP5(JL)
!jfm            ZWU5=MIN(10.,SQRT(2.*MAX(0.1,ZKINE5(JL,JK))))
          IF (ZKINE5(JL,JK) < 0.1_JPRB) THEN
            Z9S5 = SQRT(_TWO_*0.1_JPRB)
          ELSE
            Z9S5 = SQRT(_TWO_*ZKINE5(JL,JK))
          ENDIF
          IF (Z9S5 > 10._JPRB) THEN
            ZWU5 = 10._JPRB
          ELSE
            ZWU5 = Z9S5
          ENDIF
          ZD5=ZVV5/ZWU5
          ZINT5=EXP(-ZD5)
          ZRNEW5=ZROLD5*ZINT5+ZC5/ZD5*(_ONE_-ZINT5)
!jfm            ZRNEW5=MAX(0.,MIN(ZLRAIN5(JL,JK),ZRNEW5))
          IF (ZLRAIN5(JL,JK) < ZRNEW5) THEN
            Z10S5 = ZLRAIN5(JL,JK)
          ELSE
            Z10S5 = ZRNEW5
          ENDIF
          IF (Z10S5 > _ZERO_) THEN
            ZRNEW5 = Z10S5
          ELSE
            ZRNEW5 = _ZERO_
          ENDIF
          ZLRAIN5(JL,JK)=ZRNEW5
        ENDIF
      ENDIF
    ENDDO

ELSE

    DO JL=KIDIA,KFDIA
      IF(LLO1(JL)) THEN
        IF(ZLRAIN5(JL,JK) > _ZERO_) THEN
          ZVW5=21.18_JPRB*ZLRAIN5(JL,JK)**0.2_JPRB
          ZVI5=CWIFRAC*ZVW5
          ZALFAW5=FOEALFA(PTU5(JL,JK))
          ZVV5=ZALFAW5*ZVW5+(_ONE_-ZALFAW5)*ZVI5
          ZROLD5=ZLRAIN5(JL,JK)-ZPRECIP5(JL)
          ZC5=ZPRECIP5(JL)
!jfm            ZWU5=MIN(10.,SQRT(2.*MAX(0.1,ZKINE5(JL,JK))))
          IF (ZKINE5(JL,JK) < 0.1_JPRB) THEN
            Z9S5 = SQRT(_TWO_*0.1_JPRB)
          ELSE
            Z9S5 = SQRT(_TWO_*ZKINE5(JL,JK))
          ENDIF
          IF (Z9S5 > 10._JPRB) THEN
            ZWU5 = 10._JPRB
          ELSE
            ZWU5 = Z9S5
          ENDIF
          ZD5=ZVV5/ZWU5
          ZINT5=EXP(-ZD5)
          ZRNEW5=ZROLD5*ZINT5+ZC5/ZD5*(_ONE_-ZINT5)
!jfm            ZRNEW5=MAX(0.,MIN(ZLRAIN5(JL,JK),ZRNEW5))
          IF (ZLRAIN5(JL,JK) < ZRNEW5) THEN
            Z10S5 = ZLRAIN5(JL,JK)
          ELSE
            Z10S5 = ZRNEW5
          ENDIF
          IF (Z10S5 > _ZERO_) THEN
            ZRNEW5 = Z10S5
          ELSE
            ZRNEW5 = _ZERO_
          ENDIF
          ZLRAIN5(JL,JK)=ZRNEW5
        ENDIF
      ENDIF
    ENDDO

ENDIF

    DO JL=KIDIA,KFDIA
      IF(LLFLAG(JL)) THEN
        PMFUL5(JL,JK)=PLU5(JL,JK)*PMFU5(JL,JK)
        PMFUS5(JL,JK)=(RCPD*PTU5(JL,JK)+PGEOH5(JL,JK))*PMFU5(JL,JK)
        PMFUQ5(JL,JK)=PQU5(JL,JK)*PMFU5(JL,JK)
      ENDIF
    ENDDO
    IF(LMFDUDV) THEN
      DO JL=KIDIA,KFDIA
        IF(LLFLAGUV(JL)) THEN
          IF(KTYPE(JL) == 1.OR.KTYPE(JL) == 3) THEN
            IF(ZDMFEN5(JL) == _ZERO_) THEN
              ZZ5=3._JPRB
            ELSE
              ZZ5=_TWO_
            ENDIF
          ELSE
            IF(ZDMFEN5(JL) == _ZERO_) THEN
              ZZ5=_ONE_
            ELSE
              ZZ5=_ZERO_
            ENDIF
          ENDIF
          ZDMFEU5=ZDMFEN5(JL)+ZZ5*ZDMFDE5(JL)
          ZDMFDU5=ZDMFDE5(JL)+ZZ5*ZDMFDE5(JL)
          ZMFUU5(JL)=ZMFUU5(JL)+ZDMFEU5*PUEN5(JL,JK)-ZDMFDU5*PUU5(JL,JK+1)
          ZMFUV5(JL)=ZMFUV5(JL)+ZDMFEU5*PVEN5(JL,JK)-ZDMFDU5*PVU5(JL,JK+1)
          IF(PMFU5(JL,JK) > 0.001_JPRB) THEN
            PUU5(JL,JK)=ZMFUU5(JL)*(_ONE_/PMFU5(JL,JK))
            PVU5(JL,JK)=ZMFUV5(JL)*(_ONE_/PMFU5(JL,JK))
          ENDIF
        ENDIF
!*UPG PB
           ! Erase values if below departure level
          IF ( JK > KDPL(JL) ) THEN
             PUU5(JL,JK)=PUEN5(JL,JK)
             PVU5(JL,JK)=PVEN5(JL,JK)
          ENDIF
!*UPG PB
      ENDDO
    ENDIF

  ENDIF
ENDDO


!----------------------------------------------------------------------

!     5.           FINAL CALCULATIONS 
!                  ------------------


DO JL=KIDIA,KFDIA
  IF(KCTOP(JL) == -1) LDCUM(JL)=.FALSE.
  KCBOT(JL)=MAX(KCBOT(JL),KCTOP(JL))
ENDDO


RETURN
END SUBROUTINE CUASCNAD
