SUBROUTINE CUMASTRN2TL &
 & (  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KSTEP,    KSTART,   LDLAND,   LDRAIN, PTSPHY,&
 & PTEN5,    PQEN5,    PUEN5,    PVEN5,&
 & PVERVEL5, PQSEN5,   PQHFL5,   PAHFS5,&
 & psstru5,  psstrv5,&
 & PAP5,     PAPH5,    PGEO5,    PGEOH5,&
 & PTENT5,   PTENQ5,   PTENU5,   PTENV5,&
 & LDCUM,    KTYPE,    KCBOT,    KCTOP,&
 & KBOTSC,   LDSC,&
 & PTU5,     PQU5,     PLU5,     PLUDE5,&
 & PENTH5,   PMFLXR5,  PMFLXS5,  PRAIN5,&
 & PMFU5,    PMFD5,&
 & PTEN,     PQEN,     PUEN,     PVEN,&
 & PVERVEL,  PQSEN,    PQHFL,    PAHFS,&
 & psstru,   psstrv,&
 & PAP,      PAPH,     PGEO,     PGEOH,&
 & PTENT,    PTENQ,    PTENU,    PTENV,&
 & PTU,      PQU,      PLU,      PLUDE,&
 & PENTH,    PMFLXR,   PMFLXS,   PRAIN,&
 & PMFU,     PMFD )       

!**** *CUMASTRN2TL*  MASTER ROUTINE FOR SIMPLIFIED CUMULUS MASSFLUX-SCHEME
!                   (Tangent linear)

!     P. LOPEZ   E.C.M.W.F      15/12/2003

!     Adapted from

!     M.TIEDTKE      E.C.M.W.F.     1986/1987/1989

!     PURPOSE
!     -------

!          THIS ROUTINE COMPUTES THE PHYSICAL TENDENCIES OF THE
!     PROGNOSTIC VARIABLES T,Q,U AND V DUE TO CONVECTIVE PROCESSES.
!     PROCESSES CONSIDERED ARE: CONVECTIVE FLUXES, FORMATION OF
!     PRECIPITATION, EVAPORATION OF FALLING RAIN BELOW CLOUD BASE,
!     SATURATED CUMULUS DOWNDRAFTS.

!**   INTERFACE.
!     ----------

!          *CUMASTRN2TL* IS CALLED FROM *CUCALLN2TL*
!     THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE
!     T,Q,U,V,PHI AND P AND MOISTURE TENDENCIES.
!     IT RETURNS ITS OUTPUT TO THE SAME SPACE
!      1.MODIFIED TENDENCIES OF MODEL VARIABLES
!      2.RATES OF CONVECTIVE PRECIPITATION
!        (USED IN SUBROUTINE SURF)
!      3.CLOUD BASE, CLOUD TOP AND PRECIP FOR RADIATION
!        (USED IN SUBROUTINE CLOUD)

!     METHOD
!     -------

!     PARAMETERIZATION IS DONE USING A MASSFLUX-SCHEME.
!        (1) DEFINE CONSTANTS AND PARAMETERS
!        (2) SPECIFY VALUES (T,Q,QS...) AT HALF LEVELS AND
!            INITIALIZE UPDRAFT- AND DOWNDRAFT-VALUES IN 'CUININ2TL'
!        (3) CALCULATE CLOUD BASE IN 'CUBASEN2TL'
!            AND SPECIFY CLOUD BASE MASSFLUX FROM PBL MOISTURE BUDGET
!        (4) DO CLOUD ASCENT IN 'CUASCN2TL' IN ABSENCE OF DOWNDRAFTS
!        (5) DO DOWNDRAFT CALCULATIONS IN CUDDRAFN2TL
!        (6) SCALING OF MASSFLUX CONSIDERING THE CAPE CLOSURE
!        (7) DO FINAL ADJUSMENTS TO CONVECTIVE FLUXES IN 'CUFLXN2TL',
!            DO EVAPORATION IN SUBCLOUD LAYER
!        (8) CALCULATE INCREMENTS OF T AND Q IN 'CUDTDQN2TL'
!        (9) CALCULATE INCREMENTS OF U AND V IN 'CUDUDV2TL'

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KSTEP*        CURRENT TIME STEP INDEX
!    *KSTART*       FIRST STEP OF MODEL

!     INPUT PARAMETERS (LOGICAL)

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)

!     INPUT PARAMETERS (REAL)

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                       S
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)    (Trajectory)
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1) (Trajectory)
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)     (Trajectory)
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)     (Trajectory)
!    *PVERVEL5*     VERTICAL VELOCITY                            (Trajectory)
!    *PQSEN5*       ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)  (Trajectory)
!    *PQHFL5*       MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)       (Trajectory) 
!    *PAHFS5*       SENSIBLE HEAT FLUX                           (Trajectory)
!    *PAP5*         PROVISIONAL PRESSURE ON FULL LEVELS          (Trajectory)
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS          (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                 (Trajectory) 
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                  (Trajectory) 
!    *PSSTRU5*      surface momentum flux u                      (Trajectory)
!    *psstrv5*      surface momentum flux v                      (Trajectory)

!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PVERVEL*      VERTICAL VELOCITY                             PA/S
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)   KG/KG
!    *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                            W/M2
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS             PA
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS             PA
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PSSTRU*       surface momentum flux u
!    *psstrv*       surface momentum flux v

!    UPDATED PARAMETERS (REAL):

!    *PTENT5*       TEMPERATURE TENDENCY                         (Trajectory)     
!    *PTENQ5*       MOISTURE TENDENCY                            (Trajectory)  
!    *PTENU5*       TENDENCY OF U-COMP. OF WIND                  (Trajectory)  
!    *PTENV5*       TENDENCY OF V-COMP. OF WIND                  (Trajectory)  

!    *PTENT*        TEMPERATURE TENDENCY                           K/S
!    *PTENQ*        MOISTURE TENDENCY                             KG/(KG S)
!    *PTENU*        TENDENCY OF U-COMP. OF WIND                    M/S2
!    *PTENV*        TENDENCY OF V-COMP. OF WIND                    M/S2

!    OUTPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDSC*         FLAG: .TRUE. FOR SC-POINTS

!    OUTPUT PARAMETERS (INTEGER):

!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL
!    *KCTOP*        CLOUD TOP LEVEL
!    *KBOTSC*       CLOUD BASE LEVEL FOR SC-CLOUDS

!    OUTPUT PARAMETERS (REAL):

!    *PTU5*         TEMPERATURE IN UPDRAFTS                      (Trajectory)    
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS                   (Trajectory)   
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS             (Trajectory)   
!    *PLUDE5*       DETRAINED LIQUID WATER                       (Trajectory)    
!    *PENTH5*       INCREMENT OF DRY STATIC ENERGY               (Trajectory)    
!    *PMFLXR5*      CONVECTIVE RAIN FLUX                         (Trajectory)    
!    *PMFLXS5*      CONVECTIVE SNOW FLUX                         (Trajectory)    
!    *PRAIN5*       TOTAL PRECIP. PRODUCED IN CONV. UPDRAFTS     (Trajectory)    
!                   (NO EVAPORATION IN DOWNDRAFTS)
!    *PMFU*         MASSFLUX UPDRAFTS                            (Trajectory)
!    *PMFD*         MASSFLUX DOWNDRAFTS                          (Trajectory)

!    *PTU*          TEMPERATURE IN UPDRAFTS                         K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                    KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS              KG/KG
!    *PLUDE*        DETRAINED LIQUID WATER                        KG/(M3*S)
!    *PENTH*        INCREMENT OF DRY STATIC ENERGY                 J/(KG*S)
!    *PMFLXR*       CONVECTIVE RAIN FLUX                          KG/(M2*S)
!    *PMFLXS*       CONVECTIVE SNOW FLUX                          KG/(M2*S)
!    *PRAIN*        TOTAL PRECIP. PRODUCED IN CONV. UPDRAFTS      KG/(M2*S)
!                   (NO EVAPORATION IN DOWNDRAFTS)
!    *PMFU*         MASSFLUX UPDRAFTS                             KG/(M2*S)
!    *PMFD*         MASSFLUX DOWNDRAFTS                           KG/(M2*S)

!     EXTERNALS.
!     ----------

!       CUININTL:  INITIALIZES VALUES AT VERTICAL GRID USED IN CU-PARAMETR.
!       CUBASENTL: CLOUD BASE CALCULATION FOR PENETR.AND SHALLOW CONVECTION
!       CUASCNTL:  CLOUD ASCENT FOR ENTRAINING PLUME
!       CUDLFSNTL: DETERMINES VALUES AT LFS FOR DOWNDRAFTS
!       CUDDRAFNTL:DOES MOIST DESCENT FOR CUMULUS DOWNDRAFTS
!       CUFLXNTL:  FINAL ADJUSTMENTS TO CONVECTIVE FLUXES (ALSO IN PBL)
!       CUDQDTNTL: UPDATES TENDENCIES FOR T AND Q
!       CUDUDVTL: UPDATES TENDENCIES FOR U AND V

!     SWITCHES.
!     --------

!     LMFDD=.TRUE.    CUMULUS DOWNDRAFTS SWITCHED ON
!     LMFDUDV=.TRUE.  CUMULUS FRICTION SWITCHED ON

!     MODEL PARAMETERS (DEFINED IN SUBROUTINE SUCUMF)
!     ------------------------------------------------
!     RMFDEPS    FRACTIONAL MASSFLUX FOR DOWNDRAFTS AT LFS

!     REFERENCE.
!     ----------

!          PAPER ON MASSFLUX SCHEME (TIEDTKE,1989)

!          MODIFICATIONS
!          -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,&
 & RLVTT    ,RLSTT    ,RTT       
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOECUMF  , ONLY : LMFDD    ,LMFDUDV  ,RTAU 
USE YOMCUMFS , ONLY : LREGCV
IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KLON! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KLEV! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KIDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KFDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KTDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KSTEP ! Argument NOT used
INTEGER(KIND=JPIM)               :: KSTART ! Argument NOT used
LOGICAL                          :: LDLAND(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTSPHY ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTEN5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQEN5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PUEN5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PVEN5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PVERVEL5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQSEN5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQHFL5(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAHFS5(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSSTRU5(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSSTRV5(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAP5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAPH5(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGEO5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGEOH5(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTENT5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTENQ5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTENU5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTENV5(KLON,KLEV) ! UNDETERMINED INTENT
LOGICAL           , INTENT (IN)  :: LDRAIN
LOGICAL                          :: LDCUM(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KTYPE(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KCBOT(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KCTOP(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KBOTSC(KLON) ! UNDETERMINED INTENT
LOGICAL                          :: LDSC(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTU5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQU5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PLU5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PLUDE5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PENTH5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PMFLXR5(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PMFLXS5(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PRAIN5(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PMFU5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PMFD5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PUEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PVEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PVERVEL(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQSEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQHFL(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAHFS(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSSTRU(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSSTRV(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAP(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAPH(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGEO(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGEOH(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTENT(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTENQ(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTENU(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTENV(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTU(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQU(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PLU(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PLUDE(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PENTH(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PMFLXR(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PMFLXS(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PRAIN(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PMFU(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PMFD(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB) ::     ZTENH5(KLON,KLEV),      ZQENH5(KLON,KLEV),&
 & ZQSENH5(KLON,KLEV),&
 & ZTD5(KLON,KLEV),        ZQD5(KLON,KLEV),&
 & ZMFUS5(KLON,KLEV),      ZMFDS5(KLON,KLEV),&
 & ZMFUQ5(KLON,KLEV),      ZMFDQ5(KLON,KLEV),&
 & ZDMFUP5(KLON,KLEV),     ZDMFDP5(KLON,KLEV),&
 & ZMFUL5(KLON,KLEV),      ZRFL5(KLON),&
 & ZUU5(KLON,KLEV),        ZVU5(KLON,KLEV),&
 & ZUD5(KLON,KLEV),        ZVD5(KLON,KLEV)  
REAL(KIND=JPRB) ::     ZMFUB5(KLON),       ZDPMEL5(KLON,KLEV),&
 & ZLGLAC5(KLON,KLEV),     ZQPRCV5(KLON,KLEV)  
REAL(KIND=JPRB) ::     ZWUBASE5(KLON),     ZBUOH5(KLON,KLEV)

REAL(KIND=JPRB) ::     ZTENH(KLON,KLEV),       ZQENH(KLON,KLEV),&
 & ZQSENH(KLON,KLEV),&
 & ZTD(KLON,KLEV),         ZQD(KLON,KLEV),&
 & ZMFUS(KLON,KLEV),       ZMFDS(KLON,KLEV),&
 & ZMFUQ(KLON,KLEV),       ZMFDQ(KLON,KLEV),&
 & ZDMFUP(KLON,KLEV),      ZDMFDP(KLON,KLEV),&
 & ZMFUL(KLON,KLEV),       ZRFL(KLON),&
 & ZUU(KLON,KLEV),         ZVU(KLON,KLEV),&
 & ZUD(KLON,KLEV),         ZVD(KLON,KLEV)  
REAL(KIND=JPRB) ::     ZMFUB(KLON),        ZDPMEL(KLON,KLEV),&
 & ZLGLAC(KLON,KLEV),      ZQPRCV(KLON,KLEV)  
REAL(KIND=JPRB) ::     ZWUBASE(KLON),      ZBUOH(KLON,KLEV)
REAL(KIND=JPRB) ::     ZRESCAL(KLON)

INTEGER(KIND=JPIM) ::  ILAB(KLON,KLEV),  IDTOP(KLON), ICTOP0(KLON), ILWMIN(KLON)
INTEGER(KIND=JPIM) ::  ISTUP(KLON)
REAL(KIND=JPRB) ::     ZCAPE5(KLON),       ZHEAT5(KLON)
REAL(KIND=JPRB) ::     ZCAPE(KLON),        ZHEAT(KLON)

LOGICAL ::  LLDDRAF(KLON)

INTEGER(KIND=JPIM) :: IKB, ITOPM2, JK, JL

REAL(KIND=JPRB) ::  &
 & ZCONS2, ZDZ5, ZMFMAX5, ZPBMPT5, ZRO5, ZZBUO5, ZDS5  

REAL(KIND=JPRB) :: ZRO, ZDZ, ZZBUO, ZDS, ZMFMAX
REAL(KIND=JPRB) :: ZFACT1, ZFACT3, ZFACT4, ZFACT5, ZFACT6

! scaling factor and momentum massflux
REAL(KIND=JPRB) :: ZMFS5(KLON), ZMFUUS5(KLON,KLEV), ZMFDUS5(KLON,KLEV) 
REAL(KIND=JPRB) :: ZMFS (KLON), ZMFUUS (KLON,KLEV), ZMFDUS (KLON,KLEV) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cuascn2tl.intfb.h"
#include "cubasen2tl.intfb.h"
#include "cuddrafn2tl.intfb.h"
#include "cudtdqn2tl.intfb.h"
#include "cududv2tl.intfb.h"
#include "cuflx2tl.intfb.h"
#include "cuinin2tl.intfb.h"

#include "fcttre.h"

!---------------------------------------------------------------------

!     1.           SPECIFY CONSTANTS AND PARAMETERS
!                  --------------------------------

IF (LHOOK) CALL DR_HOOK('CUMASTRN2TL',0,ZHOOK_HANDLE)
ZCONS2=1.0_JPRB/(RG*PTSPHY)
!----------------------------------------------------------------------

!*    2.           INITIALIZE VALUES AT VERTICAL GRID POINTS IN 'CUINITL'
!                  -----------------------------------------------------

CALL CUININ2TL &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTEN5,    PQEN5,    PQSEN5,   PUEN5,    PVEN5,&
 & PVERVEL5, PGEO5,    PAPH5,    PAP5,&
 & ILWMIN,   ILAB,&
 & ZTENH5,   ZQENH5,   ZQSENH5,  PGEOH5,&
 & PTU5,     PQU5,     ZTD5,     ZQD5,&
 & ZUU5,     ZVU5,     ZUD5,     ZVD5,&
 & PLU5,&
 & PTEN,     PQEN,     PQSEN,    PUEN,     PVEN,&
 & PVERVEL,  PGEO,     PAPH,     PAP,&
 & ZTENH,    ZQENH,    ZQSENH,   PGEOH,&
 & PTU,      PQU,      ZTD,      ZQD,&
 & ZUU,      ZVU,      ZUD,      ZVD,&
 & PLU     )  

!---------------------------------------------------------------------

!*    3.           CLOUD BASE CALCULATIONS
!                  -----------------------

!*                 DETERMINE CLOUD BASE VALUES IN 'CUBASEN2TL'
!                  -------------------------------------------

CALL CUBASEN2TL &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & ZTENH5,   ZQENH5,   PGEOH5,   PAPH5,&
 & pqhfl5,   pahfs5,   psstru5,  psstrv5,&
 & PTEN5,    PQEN5,    PQSEN5,   PGEO5,&
 & PUEN5,    PVEN5,&
 & PTU5,     PQU5,     PLU5,     ZUU5,     ZVU5,&
 & zbuoh5,   zwubase5, ZLGLAC5,  ZQPRCV5,&
 & KTYPE,    ILAB,     LDCUM,    LDSC,&
 & KCBOT,    KBOTSC,   ictop0,   ISTUP,&
 & ZTENH,    ZQENH,    PGEOH,    PAPH,&
 & pqhfl,    pahfs,    psstru,   psstrv,&
 & PTEN,     PQEN,     PQSEN,    PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      ZUU,      ZVU,&
 & zbuoh,    zwubase,  ZLGLAC,   ZQPRCV )  

!*                 SPECIFY INITIAL CLOUD TYPE
!*

DO JL=KIDIA,KFDIA
  if (ldcum(jl)) then
    if (ktype(jl) /= 3) then
      ZPBMPT5=PAPH5(JL,KCBOT(JL))-PAPH5(JL,ICTOP0(JL))
      IF (ZPBMPT5 >= 2.E4_JPRB) THEN
        KTYPE(JL)=1
      ELSE
        KTYPE(JL)=2
      ENDIF
    endif
  else
    ktype(jl)=0
  endif
ENDDO

!*    4.        SIMPLIFIED CONVECTION SCHEME
!*              COMPUTE VERTICAL PROFILE OF RATIO M(z)/Mbase
!               --------------------------------------------

!DIR$ IVDEP
!OCL NOVREC
DO JL=KIDIA,KFDIA
  IF (LDCUM(JL)) THEN
    ZMFUB5(JL)=1.0_JPRB
  ELSE
    ZMFUB5(JL)=0.0_JPRB
  ENDIF
  ZMFUB(JL)=0.0_JPRB
ENDDO

CALL CUASCN2TL &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PGEO5,    PGEOH5,   ZQPRCV5,&
 & zbuoh5,   zwubase5, LDCUM,    KTYPE,&
 & PTU5,     PQU5,     PLU5,&
 & PMFU5,    ZMFUB5,&
 & ZMFUS5,   ZMFUQ5,   ZMFUL5,   PLUDE5,   ZDMFUP5,&
 & KCBOT,    KCTOP,    ISTUP,&
 & PGEO,     PGEOH,    ZQPRCV,&
 & zbuoh,    zwubase,&
 & PTU,      PQU,      PLU,&
 & PMFU,     ZMFUB,&
 & ZMFUS,    ZMFUQ,    ZMFUL,    PLUDE,    ZDMFUP )  

DO JL=KIDIA,KFDIA
  ZRFL5(JL)=ZDMFUP5(JL,1)
  ZRFL (JL)=ZDMFUP (JL,1)
ENDDO
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    ZRFL5(JL)=ZRFL5(JL)+ZDMFUP5(JL,JK)
    ZRFL (JL)=ZRFL (JL)+ZDMFUP (JL,JK)
  ENDDO
ENDDO

! Initializations 

ITOPM2=0
LLDDRAF(:)=.FALSE.
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PMFD5(JL,JK)=0.0_JPRB
    PMFD (JL,JK)=0.0_JPRB
    ZMFDS5(JL,JK)=0.0_JPRB
    ZMFDS (JL,JK)=0.0_JPRB
    ZMFDQ5(JL,JK)=0.0_JPRB
    ZMFDQ (JL,JK)=0.0_JPRB
    ZDMFDP5(JL,JK)=0.0_JPRB
    ZDMFDP (JL,JK)=0.0_JPRB
    ZDPMEL5(JL,JK)=0.0_JPRB
    ZDPMEL (JL,JK)=0.0_JPRB
  ENDDO
ENDDO

!-----------------------------------------------------------------------

!*    5.           CUMULUS DOWNDRAFT CALCULATIONS
!                  ------------------------------

IF(LMFDD) THEN

!*            DETERMINE LFS AND DOWNDRAFTS IN 'CUDDRAFN2TL'
!             SIMPLIFIED SCHEME
!             ---------------------------------------------

  CALL CUDDRAFN2TL &
   & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
   & KCBOT,    KCTOP,    LDLAND,   LDCUM,&
   & ZTENH5,   ZQENH5,   PUEN5,    PVEN5,&
   & PTEN5,    PQSEN5,   PGEO5,&
   & PGEOH5,   PAPH5,    PTU5,     PQU5,     PLU5,&
   & ZUU5,     ZVU5,     ZRFL5,&
   & ZTD5,     ZQD5,     ZUD5,     ZVD5,     PMFU5,&
   & PMFD5,    ZMFDS5,   ZMFDQ5,   ZDMFDP5,&
   & IDTOP,    LLDDRAF,&
   & ZTENH,    ZQENH,    PUEN,     PVEN,&
   & PTEN,     PQSEN,    PGEO,&
   & PGEOH,    PAPH,     PTU,      PQU,      PLU,&
   & ZUU,      ZVU,      ZRFL,&
   & ZTD,      ZQD,      ZUD,      ZVD,      PMFU,&
   & PMFD,     ZMFDS,    ZMFDQ,    ZDMFDP )  

ENDIF

!*     6.       SIMPLIFIED CONVECTION SCHEME:
!*              CALCULATE CLOUD BASE MASSFLUX FROM A
!*              CAPE CLOSURE FOR ALL TYPES OF CONVECTION,
!*              AND FROM THE PROFILE OF RATIO M(z)/Mbase
!*              WHICH WAS CALCULATED IN CUASCN2.
!*              RESCALE ALL MASS-FLUXES ACCORDINGLY.
!           ---------------------------------------------

DO JL=KIDIA,KFDIA
  ZHEAT5(JL)=0.0_JPRB
  ZHEAT (JL)=0.0_JPRB
  ZCAPE5(JL)=0.0_JPRB
  ZCAPE (JL)=0.0_JPRB
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL).AND.JK <= KCBOT(JL).AND.JK > KCTOP(JL)) THEN
      ZRO5=PAPH5(JL,JK)/(RD*ZTENH5(JL,JK))
      ZRO =ZRO5*(PAPH(JL,JK)/PAPH5(JL,JK) &
       & -ZTENH(JL,JK)/ZTENH5(JL,JK))  

      ZDZ5=(PAPH5(JL,JK)-PAPH5(JL,JK-1))/(RG*ZRO5)
      ZFACT6=1.0_JPRB/(RG*ZRO5)
      ZDZ =ZFACT6*( (PAPH(JL,JK)-PAPH(JL,JK-1)) &
       & -(PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZRO/ZRO5)  

      ZDS5=(PTEN5(JL,JK-1)-PTEN5(JL,JK)+RG*ZDZ5/RCPD) &
       & /ZTENH5(JL,JK)  
      ZFACT5=1.0_JPRB/ZTENH5(JL,JK)
      ZDS =( (PTEN(JL,JK-1)-PTEN(JL,JK)+RG*ZDZ/RCPD) &
       & -ZDS5*ZTENH(JL,JK) )*ZFACT5  

      ZHEAT5(JL)=ZHEAT5(JL) &
       & +(ZDS5 + 0.608_JPRB*(PQEN5(JL,JK-1)-PQEN5(JL,JK))) &
       & *(RG*(PMFU5(JL,JK)+PMFD5(JL,JK)))/ZRO5  

      ZFACT1=RG/ZRO5
      ZFACT3=ZFACT1*(PMFU5(JL,JK)+PMFD5(JL,JK))
      ZFACT4=ZFACT1*(ZDS5+0.608_JPRB*(PQEN5(JL,JK-1)-PQEN5(JL,JK)))
      ZHEAT (JL)=ZHEAT (JL)+ &
       & (ZDS + 0.608_JPRB*(PQEN(JL,JK-1)-PQEN(JL,JK)))*ZFACT3 &
       & + ZFACT4 * ( PMFU(JL,JK)+PMFD(JL,JK) &
       & - (PMFU5(JL,JK)+PMFD5(JL,JK))*ZRO/ZRO5 )  

      ZZBUO5=PTU5(JL,JK)/ZTENH5(JL,JK)-1.0_JPRB
      ZZBUO=(PTU(JL,JK)-PTU5(JL,JK)*ZTENH(JL,JK)/ZTENH5(JL,JK)) &
       & / ZTENH5(JL,JK)  

      ZCAPE5(JL)=ZCAPE5(JL) + RG &
       & *( ZZBUO5 + 0.608_JPRB*(PQU5(JL,JK)-ZQENH5(JL,JK))&
       & -  PLU5(JL,JK) ) * ZDZ5  
      ZCAPE(JL)=ZCAPE(JL) + RG &
       & *( (ZZBUO  + 0.608_JPRB*(PQU (JL,JK)-ZQENH (JL,JK))&
       & -  PLU (JL,JK)) * ZDZ5 &
       & + (ZZBUO5 + 0.608_JPRB*(PQU5(JL,JK)-ZQENH5(JL,JK))&
       & -  PLU5(JL,JK)) * ZDZ )  
    ENDIF
  ENDDO
ENDDO

! CFL rescaling for cloud base mass flux
ZRESCAL(:)=0._JPRB
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    IF (LDCUM(JL) .AND. (JK >= KCTOP(JL) .AND. JK <= KCBOT(JL))) THEN
      ZMFMAX5=(PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2
      ZRESCAL(JL)=MAX(ZRESCAL(JL),PMFU5(JL,JK)/ZMFMAX5)
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  IF(LDCUM(JL)) THEN
    IKB=KCBOT(JL)
    ZMFMAX5=1.0_JPRB/ZRESCAL(JL)
!    ZMFMAX5=(PAPH5(JL,IKB)-PAPH5(JL,IKB-1))*ZCONS2
!LOP No perturbation of mass-flux limiter
!    ZMFMAX =(PAPH (JL,IKB)-PAPH (JL,IKB-1))*ZCONS2
    ZMFUB5(JL)=ZCAPE5(JL)/(ZHEAT5(JL)*RTAU)
    ZMFUB (JL)=(ZCAPE(JL)-ZCAPE5(JL)*ZHEAT(JL)/ZHEAT5(JL)) &
     & /(RTAU*ZHEAT5(JL))  
! Rescale cloud base mass flux for shallow convection
    IF (KTYPE(JL) == 2) THEN
      ZMFUB5(JL)=ZMFUB5(JL)*3._JPRB
      ZMFUB (JL)=ZMFUB (JL)*3._JPRB
    ENDIF
    IF (ZMFUB5(JL) <= 0.001_JPRB) ZMFUB(JL)=0.0_JPRB
    ZMFUB5(JL)=MAX(ZMFUB5(JL),0.001_JPRB)
!    IF (ZMFUB5(JL) >= ZMFMAX5) ZMFUB(JL)=ZMFMAX
    IF (ZMFUB5(JL) >= ZMFMAX5) ZMFUB(JL)=0.0_JPRB
    ZMFUB5(JL)=MIN(ZMFUB5(JL),ZMFMAX5)
! Reduce cloud base mass flux perturbation if required
    IF (LREGCV) THEN
      ZMFUB(JL)=ZMFUB(JL)*0.25_JPRB
    ENDIF
  ENDIF
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PMFU (JL,JK)  = ZMFUB5(JL)*PMFU (JL,JK)+ZMFUB(JL)*PMFU5(JL,JK)
    PMFU5(JL,JK)  = ZMFUB5(JL)*PMFU5(JL,JK)
    ZMFUQ (JL,JK) = ZMFUB5(JL)*ZMFUQ (JL,JK)+ZMFUB(JL)*ZMFUQ5(JL,JK)
    ZMFUQ5(JL,JK) = ZMFUB5(JL)*ZMFUQ5(JL,JK)
    ZMFUS (JL,JK) = ZMFUB5(JL)*ZMFUS (JL,JK)+ZMFUB(JL)*ZMFUS5(JL,JK)
    ZMFUS5(JL,JK) = ZMFUB5(JL)*ZMFUS5(JL,JK)
    ZMFUL (JL,JK) = ZMFUB5(JL)*ZMFUL (JL,JK)+ZMFUB(JL)*ZMFUL5(JL,JK)
    ZMFUL5(JL,JK) = ZMFUB5(JL)*ZMFUL5(JL,JK)
    PLUDE (JL,JK) = ZMFUB5(JL)*PLUDE (JL,JK)+ZMFUB(JL)*PLUDE5(JL,JK)
    PLUDE5(JL,JK) = ZMFUB5(JL)*PLUDE5(JL,JK)
    ZDMFUP (JL,JK)= ZMFUB5(JL)*ZDMFUP (JL,JK)+ZMFUB(JL)*ZDMFUP5(JL,JK)
    ZDMFUP5(JL,JK)= ZMFUB5(JL)*ZDMFUP5(JL,JK)
    PMFD (JL,JK)  = ZMFUB5(JL)*PMFD (JL,JK)+ZMFUB(JL)*PMFD5(JL,JK)
    PMFD5(JL,JK)  = ZMFUB5(JL)*PMFD5(JL,JK)
    ZMFDQ (JL,JK) = ZMFUB5(JL)*ZMFDQ (JL,JK)+ZMFUB(JL)*ZMFDQ5(JL,JK)
    ZMFDQ5(JL,JK) = ZMFUB5(JL)*ZMFDQ5(JL,JK)
    ZMFDS (JL,JK) = ZMFUB5(JL)*ZMFDS (JL,JK)+ZMFUB(JL)*ZMFDS5(JL,JK)
    ZMFDS5(JL,JK) = ZMFUB5(JL)*ZMFDS5(JL,JK)
    ZDMFDP (JL,JK)= ZMFUB5(JL)*ZDMFDP (JL,JK)+ZMFUB(JL)*ZDMFDP5(JL,JK)
    ZDMFDP5(JL,JK)= ZMFUB5(JL)*ZDMFDP5(JL,JK)
  ENDDO
ENDDO

!-----------------------------------------------------------------------

!*    7.     DETERMINE FINAL CONVECTIVE FLUXES IN 'CUFLX2TL'
!            -----------------------------------------------

CALL CUFLX2TL &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTSPHY,&
 & PTEN5,    PQEN5,    PQSEN5,   ZTENH5,   ZQENH5,&
 & PAPH5,    PAP5,     PGEOH5,   LDLAND,   LDCUM,&
 & KCBOT,    KCTOP,    IDTOP,    ITOPM2,&
 & KTYPE,    LLDDRAF,&
 & PMFU5,    PMFD5,    ZMFUS5,   ZMFDS5,&
 & ZMFUQ5,   ZMFDQ5,   ZMFUL5,   PLUDE5,&
 & ZDMFUP5,  ZDMFDP5,  ZDPMEL5,  ZLGLAC5,&
 & PMFLXR5,  PMFLXS5,  PRAIN5,&
 & PTEN,     PQEN,     PQSEN,    ZTENH,    ZQENH,&
 & PAPH,     PAP,      PGEOH,&
 & PMFU,     PMFD,     ZMFUS,    ZMFDS,&
 & ZMFUQ,    ZMFDQ,    ZMFUL,    PLUDE,&
 & ZDMFUP,   ZDMFDP,   ZDPMEL,   ZLGLAC,&
 & PMFLXR,   PMFLXS,   PRAIN )  

!----------------------------------------------------------------------

!*    8.       UPDATE TENDENCIES FOR T AND Q IN SUBROUTINE CUDTDQN2TL
!              ------------------------------------------------------

CALL CUDTDQN2TL &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & ITOPM2,   KTYPE,    KCBOT,&
 & LDLAND,   LDRAIN,   LDCUM,    PTSPHY,&
 & PAPH5,    PTEN5,    ZLGLAC5,  PLUDE5,&
 & ZMFUS5,   ZMFDS5,   ZMFUQ5,   ZMFDQ5,&
 & ZMFUL5,   ZDMFUP5,  ZDMFDP5,  ZDPMEL5,&
 & PTENT5,   PTENQ5,   PENTH5,&
 & PAPH,     PTEN,     ZLGLAC,   PLUDE,&
 & ZMFUS,    ZMFDS,    ZMFUQ,    ZMFDQ,&
 & ZMFUL,    ZDMFUP,   ZDMFDP,   ZDPMEL,&
 & PTENT,    PTENQ,    PENTH  )  

!----------------------------------------------------------------------

!*    9.         UPDATE TENDENCIES FOR U AND V IN SUBROUTINE CUDUDV2TL
!                -----------------------------------------------------

IF(LMFDUDV) THEN

! EPS: Begin
! rescale massfluxes of  shallow convection for stability in Momentum
!-------------------------------------------------------------------

  DO JL=KIDIA,KFDIA
    ZMFS5(JL)=1.0_JPRB
    ZMFS (JL)=0.0_JPRB
    LLDDRAF(JL)=LDCUM(JL).AND.KTYPE(JL) == 2 .AND. PTSPHY>1800._JPRB
  ENDDO
  DO JK=2,KLEV
    DO JL=KIDIA,KFDIA
      IF(LLDDRAF(JL)) THEN
        ZMFMAX5=(PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2
!LOP No perturbation of mass-flux limiter
!        ZMFMAX =(PAPH (JL,JK)-PAPH (JL,JK-1))*ZCONS2
        IF(PMFU5(JL,JK)>ZMFMAX5.AND.JK>=KCTOP(JL)) THEN 
          IF (ZMFMAX5/PMFU5(JL,JK) < ZMFS5(JL)) THEN
!            ZMFS(JL)=(ZMFMAX -ZMFMAX5*PMFU (JL,JK)/PMFU5(JL,JK))/PMFU5(JL,JK)
            ZMFS(JL)=-ZMFMAX5*PMFU (JL,JK)/PMFU5(JL,JK)/PMFU5(JL,JK)
          ENDIF
          ZMFS5(JL)=MIN(ZMFS5(JL),ZMFMAX5/PMFU5(JL,JK))
        ENDIF
      ENDIF
    ENDDO
  ENDDO
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZMFUUS5(JL,JK)=PMFU5(JL,JK)
      ZMFUUS (JL,JK)=PMFU (JL,JK)
      ZMFDUS5(JL,JK)=PMFD5(JL,JK)
      ZMFDUS (JL,JK)=PMFD (JL,JK)
      IF(LLDDRAF(JL).AND.JK>=KCTOP(JL)) THEN
        ZMFUUS5(JL,JK)=PMFU5(JL,JK)*ZMFS5(JL)
        ZMFUUS (JL,JK)=PMFU (JL,JK)*ZMFS5(JL)+PMFU5(JL,JK)*ZMFS (JL)
        ZMFDUS5(JL,JK)=PMFD5(JL,JK)*ZMFS5(JL)
        ZMFDUS (JL,JK)=PMFD (JL,JK)*ZMFS5(JL)+PMFD5(JL,JK)*ZMFS (JL)
      ENDIF
    ENDDO
  ENDDO

!-------------------------------------------------------------------
! End
! Intermediate Solution for stability in EPS:
! For original code replace lines
!  &, PUEN5,    PVEN5,    ZMFUUS5,  ZMFDUS5 &
!  &, PUEN,     PVEN,     ZMFUUS,   ZMFDUS &
!by
!  &, PUEN5,    PVEN5,    PMFU5,    PMFD5
!  &, PUEN,     PVEN,     PMFU,     PMFD

  CALL CUDUDV2TL &
   & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
   & ITOPM2,   KTYPE,    KCBOT,    LDCUM,    PAPH5,&
   & PUEN5,    PVEN5,    ZMFUUS5,  ZMFDUS5,&
   & ZUU5,     ZUD5,     ZVU5,     ZVD5,&
   & PTENU5,   PTENV5,&
   & PAPH,&
   & PUEN,     PVEN,     ZMFUUS,   ZMFDUS,&
   & ZUU,      ZUD,      ZVU,      ZVD,&
   & PTENU,    PTENV     )  

ENDIF

IF (LHOOK) CALL DR_HOOK('CUMASTRN2TL',1,ZHOOK_HANDLE)
END SUBROUTINE CUMASTRN2TL
