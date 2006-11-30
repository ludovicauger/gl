SUBROUTINE CUMASTRN2AD &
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

!**** *CUMASTRN2AD*  MASTER ROUTINE FOR SIMPLIFIED CUMULUS MASSFLUX-SCHEME
!                   (Adjoint)

!     P. LOPEZ   E.C.M.W.F      15/12/2003

!     Adapted from

!     M.TIEDTKE      E.C.M.W.F.     1986/1987/1989
!     D.GREGORY      E.C.M.W.F.     1996

!     PURPOSE
!     -------

!          THIS ROUTINE COMPUTES THE PHYSICAL TENDENCIES OF THE
!     PROGNOSTIC VARIABLES T,Q,U AND V DUE TO CONVECTIVE PROCESSES.
!     PROCESSES CONSIDERED ARE: CONVECTIVE FLUXES, FORMATION OF
!     PRECIPITATION, EVAPORATION OF FALLING RAIN BELOW CLOUD BASE,
!     SATURATED CUMULUS DOWNDRAFTS.

!**   INTERFACE.
!     ----------

!          *CUMASTRN2AD* IS CALLED FROM *CUCALLNAD*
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
!            INITIALIZE UPDRAFT- AND DOWNDRAFT-VALUES IN 'CUININ2'
!        (3) CALCULATE CLOUD BASE IN 'CUBASEN2'
!            AND SPECIFY CLOUD BASE MASSFLUX FROM PBL MOISTURE BUDGET
!        (4) DO CLOUD ASCENT IN 'CUASCN2' IN ABSENCE OF DOWNDRAFTS
!        (5) DO DOWNDRAFT CALCULATIONS IN CUDDRAFN2
!        (6) SCALING OF MASSFLUX CONSIDERING THE CAPE CLOSURE
!        (7) DO FINAL ADJUSMENTS TO CONVECTIVE FLUXES IN 'CUFLXN2',
!            DO EVAPORATION IN SUBCLOUD LAYER
!        (8) CALCULATE INCREMENTS OF T AND Q IN 'CUDTDQN2'
!        (9) CALCULATE INCREMENTS OF U AND V IN 'CUDUDV2'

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

!     CUININ2AD:   INITIALIZES VALUES AT VERTICAL GRID USED IN CU-PARAMETR.
!     CUBASEN2AD:  CLOUD BASE CALCULATION FOR PENETR.AND SHALLOW CONVECTION
!     CUASCN2AD:   CLOUD ASCENT FOR ENTRAINING PLUME
!     CUDDRAFN2AD: DOES MOIST DESCENT FOR CUMULUS DOWNDRAFTS
!     CUFLX2AD:    FINAL ADJUSTMENTS TO CONVECTIVE FLUXES (ALSO IN PBL)
!     CUDQDTN2AD:  UPDATES TENDENCIES FOR T AND Q
!     CUDUDV2AD:   UPDATES TENDENCIES FOR U AND V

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

!     MODIFICATIONS
!     -------------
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
LOGICAL           , INTENT (IN)  :: LDRAIN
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
! Input/output trajectory arrays

INTEGER(KIND=JPIM) ::  ILAB(KLON,KLEV),    IDTOP(KLON),&
 & ICTOP0(KLON),       ILWMIN(KLON),&
 & ISTUP(KLON)  

LOGICAL ::  LLDDRAF(KLON), LLDDRAF2(KLON)
! Local trajectory arrays

REAL(KIND=JPRB) ::   ZTENH5(KLON,KLEV),      ZQENH5(KLON,KLEV),&
 & ZQSENH5(KLON,KLEV),     ZLGLAC5(KLON,KLEV),&
 & ZTD5(KLON,KLEV),        ZQD5(KLON,KLEV),&
 & ZMFUS5(KLON,KLEV),      ZMFDS5(KLON,KLEV),&
 & ZMFUQ5(KLON,KLEV),      ZMFDQ5(KLON,KLEV),&
 & ZDMFUP5(KLON,KLEV),     ZDMFDP5(KLON,KLEV),&
 & ZMFUL5(KLON,KLEV),      ZRFL5(KLON),&
 & ZUU5(KLON,KLEV),        ZVU5(KLON,KLEV),&
 & ZUD5(KLON,KLEV),        ZVD5(KLON,KLEV)  
REAL(KIND=JPRB) ::   ZMFUB5(KLON),&
 & ZMFUB25(KLON),          ZMFUB35(KLON),&
 & ZMFUB45(KLON),          ZMFMAX5(KLON)  
REAL(KIND=JPRB) ::   ZDPMEL5(KLON,KLEV),     ZWUBASE5(KLON)
REAL(KIND=JPRB) ::   ZCAPE5(KLON),           ZHEAT5(KLON)

! Arrays for intermediate storage of trajectory

LOGICAL ::     LL_LDCUM1(KLON)
INTEGER(KIND=JPIM) :: I_KCBOT1(KLON)

REAL(KIND=JPRB) ::   ZMFU15(KLON,KLEV),      ZMFD15(KLON,KLEV),&
 & ZMFUS15(KLON,KLEV),     ZMFDS15(KLON,KLEV),&
 & ZMFUQ15(KLON,KLEV),     ZMFDQ15(KLON,KLEV),&
 & ZDMFUP15(KLON,KLEV),    ZDMFDP15(KLON,KLEV),&
 & ZMFUL15(KLON,KLEV),     ZLUDE15(KLON,KLEV),&
 & ZRFL15(KLON),           ZQSEN15(KLON,KLEV),&
 & ZQSEN25(KLON,KLEV),     ZTENT15(KLON,KLEV),&
 & ZTENQ15(KLON,KLEV),     ZTENU15(KLON,KLEV),&
 & ZTENV15(KLON,KLEV),     ZLGLAC15(KLON,KLEV)  

REAL(KIND=JPRB) ::   ZMFU25(KLON,KLEV),      ZMFD25(KLON,KLEV),&
 & ZMFUS25(KLON,KLEV),     ZMFDS25(KLON,KLEV),&
 & ZMFUQ25(KLON,KLEV),     ZMFDQ25(KLON,KLEV),&
 & ZDMFUP25(KLON,KLEV),    ZDMFDP25(KLON,KLEV),&
 & ZMFUL25(KLON,KLEV),     ZLUDE25(KLON,KLEV),&
 & ZRO5(KLON,KLEV),        ZBUOH5(KLON,KLEV),&
 & ZDS5(KLON,KLEV),        ZQPRCV5(KLON,KLEV),&
 & ZDZ5(KLON,KLEV),        ZZBUO5(KLON,KLEV)  

REAL(KIND=JPRB) ::   ZRESCAL(KLON)

! Arrays for adjoint variables

! Input
REAL(KIND=JPRB) ::   ZTENH(KLON,KLEV),       ZQENH(KLON,KLEV),&
 & ZQSENH(KLON,KLEV),      ZLGLAC(KLON,KLEV),&
 & ZTD(KLON,KLEV),         ZQD(KLON,KLEV),&
 & ZMFUS(KLON,KLEV),       ZMFDS(KLON,KLEV),&
 & ZMFUQ(KLON,KLEV),       ZMFDQ(KLON,KLEV),&
 & ZDMFUP(KLON,KLEV),      ZDMFDP(KLON,KLEV),&
 & ZMFUL(KLON,KLEV),       ZDPMEL(KLON,KLEV),&
 & ZUU(KLON,KLEV),         ZVU(KLON,KLEV),&
 & ZUD(KLON,KLEV),         ZVD(KLON,KLEV),&
 & ZBUOH(KLON,KLEV),       ZQPRCV(KLON,KLEV)  

REAL(KIND=JPRB) ::   ZMFUB(KLON),            ZRFL(KLON)
REAL(KIND=JPRB) ::   ZWUBASE(KLON)
REAL(KIND=JPRB) ::   ZCAPE(KLON),            ZHEAT(KLON)

INTEGER(KIND=JPIM) :: IKB, ITOPM2, JK, JL

REAL(KIND=JPRB) :: ZCONS2, ZPBMPT5, ZMFMAX25

REAL(KIND=JPRB) :: ZRO, ZDS, ZDZ, ZZBUO, ZMFMAX, &
 & ZFACT1, ZFACT2, ZFACT3, ZFACT4, ZFACT5, ZFACT6  

!     LOCAL 3D dummy arrays for convection
! scaling factor and momentum massflux
REAL(KIND=JPRB) :: ZMFS5(KLON,KLEV), ZMFUUS5(KLON,KLEV), ZMFDUS5(KLON,KLEV), ZMFS25(KLON)
REAL(KIND=JPRB) :: ZMFS (KLON), ZMFUUS (KLON,KLEV), ZMFDUS (KLON,KLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cuascn2.intfb.h"
#include "cuascn2ad.intfb.h"
#include "cubasen2.intfb.h"
#include "cubasen2ad.intfb.h"
#include "cuddrafn2.intfb.h"
#include "cuddrafn2ad.intfb.h"
#include "cudtdqn2.intfb.h"
#include "cudtdqn2ad.intfb.h"
#include "cududv2.intfb.h"
#include "cududv2ad.intfb.h"
#include "cuflx2.intfb.h"
#include "cuflx2ad.intfb.h"
#include "cuinin2.intfb.h"
#include "cuinin2ad.intfb.h"

#include "fcttre.h"

!-----------------------------------------------------------------------

!              --------  TRAJECTORY COMPUTATIONS  --------

!-----------------------------------------------------------------------

!     1.           SPECIFY CONSTANTS AND PARAMETERS
!                  --------------------------------

IF (LHOOK) CALL DR_HOOK('CUMASTRN2AD',0,ZHOOK_HANDLE)
ZCONS2=1.0_JPRB/(RG*PTSPHY)

!----------------------------------------------------------------------

!*    2.       INITIALIZE VALUES AT VERTICAL GRID POINTS IN 'CUININ2'
!              -----------------------------------------------------

ZQSEN15(:,:)=PQSEN5(:,:)
ZQSEN25(:,:)=PQSEN5(:,:)

CALL CUININ2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTEN5,    PQEN5,    PQSEN5,   PUEN5,    PVEN5,&
 & PVERVEL5, PGEO5,    PAPH5,    PAP5,&
 & ILWMIN,   ILAB,&
 & ZTENH5,   ZQENH5,   ZQSENH5,  PGEOH5,&
 & PTU5,     PQU5,     ZTD5,     ZQD5,&
 & ZUU5,     ZVU5,     ZUD5,     ZVD5,&
 & PLU5    )  

!---------------------------------------------------------------------

!*    3.           CLOUD BASE CALCULATIONS
!                  -----------------------

CALL CUBASEN2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & ZTENH5,   ZQENH5,   PGEOH5,   PAPH5,&
 & PQHFL5,   PAHFS5,   PSSTRU5,  PSSTRV5,&
 & PTEN5,    PQEN5,    PQSEN5,   PGEO5,&
 & PUEN5,    PVEN5,&
 & PTU5,     PQU5,     PLU5,     ZUU5,     ZVU5,&
 & ZBUOH5,   ZWUBASE5, ZLGLAC5,  ZQPRCV5,&
 & KTYPE,    ILAB,     LDCUM,    LDSC,&
 & KCBOT,    KBOTSC,   ICTOP0,   ISTUP )  

!*                 SPECIFY INITIAL CLOUD TYPE
!*

DO JL=KIDIA,KFDIA
  IF (LDCUM(JL)) THEN
    IF (KTYPE(JL) /= 3) THEN
      ZPBMPT5=PAPH5(JL,KCBOT(JL))-PAPH5(JL,ICTOP0(JL))
      IF (ZPBMPT5 >= 2.E4_JPRB) THEN
        KTYPE(JL)=1
      ELSE
        KTYPE(JL)=2
      ENDIF
    ENDIF
  ELSE
    KTYPE(JL)=0
  ENDIF
ENDDO

I_KCBOT1(:)=KCBOT(:)
LL_LDCUM1(:)=LDCUM(:)

!---------------------------------------------------------------------

!*       4.     SIMPLIFIED CONVECTION SCHEME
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
ENDDO

ZMFUB45(:)=ZMFUB5(:)

CALL CUASCN2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV,&
 & PGEO5,    PGEOH5,   ZQPRCV5,&
 & ZBUOH5,   ZWUBASE5, LDCUM,    KTYPE,&
 & PTU5,     PQU5,     PLU5,&
 & PMFU5 ,   ZMFUB5,&
 & ZMFUS5,   ZMFUQ5,   ZMFUL5,   PLUDE5,  ZDMFUP5,&
 & KCBOT,    KCTOP,    ISTUP )  

DO JL=KIDIA,KFDIA
  ZRFL5(JL)=ZDMFUP5(JL,1)
ENDDO
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    ZRFL5(JL)=ZRFL5(JL)+ZDMFUP5(JL,JK)
  ENDDO
ENDDO

! Initializations 

LLDDRAF(:)=.FALSE.
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PMFD5(JL,JK)=0.0_JPRB
    ZMFDS5(JL,JK)=0.0_JPRB
    ZMFDQ5(JL,JK)=0.0_JPRB
    ZDMFDP5(JL,JK)=0.0_JPRB
    ZDPMEL5(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

!-----------------------------------------------------------------------

!*    5.           CUMULUS DOWNDRAFT CALCULATIONS
!                  ------------------------------

IF(LMFDD) THEN

!*                 DETERMINE LFS AND DOWNDRAFTS IN 'CUDDRAFN2'
!                  SIMPLIFIED SCHEME
!                  -------------------------------------------

  ZRFL15(:)=ZRFL5(:)

  CALL CUDDRAFN2 &
   & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
   & KCBOT,    KCTOP,    LDLAND,   LDCUM,&
   & ZTENH5,   ZQENH5,   PUEN5,    PVEN5,&
   & PTEN5,    PQSEN5,   PGEO5,&
   & PGEOH5,   PAPH5,    PTU5,     PQU5,     PLU5,&
   & ZUU5,     ZVU5,     ZRFL5,&
   & ZTD5,     ZQD5,     ZUD5,     ZVD5,     PMFU5,&
   & PMFD5,    ZMFDS5,   ZMFDQ5,   ZDMFDP5,&
   & IDTOP,    LLDDRAF )  

ENDIF

!*    6.        SIMPLIFIED CONVECTION SCHEME:
!*              CALCULATE CLOUD BASE MASSFLUX FROM A
!*              CAPE CLOSURE FOR ALL TYPES OF CONVECTION,
!*              AND FROM THE PROFILE OF RATIO M(z)/Mbase
!*              WHICH WAS CALCULATED IN CUASCN2.
!*              RESCALE ALL MASS-FLUXES ACCORDINGLY.
!           ---------------------------------------------

! Store trajectory for adjoint
ZMFU15(:,:)=PMFU5(:,:)
ZMFUS15(:,:)=ZMFUS5(:,:)
ZMFUQ15(:,:)=ZMFUQ5(:,:)
ZMFUL15(:,:)=ZMFUL5(:,:)
ZDMFUP15(:,:)=ZDMFUP5(:,:)
ZLUDE15(:,:)=PLUDE5(:,:)
ZMFD15(:,:)=PMFD5(:,:)
ZMFDS15(:,:)=ZMFDS5(:,:)
ZMFDQ15(:,:)=ZMFDQ5(:,:)
ZDMFDP15(:,:)=ZDMFDP5(:,:)

DO JL=KIDIA,KFDIA
  ZHEAT5(JL)=0.0_JPRB
  ZCAPE5(JL)=0.0_JPRB
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL).AND.JK <= KCBOT(JL).AND.JK > KCTOP(JL)) THEN
      ZRO5(JL,JK)=PAPH5(JL,JK)/(RD*ZTENH5(JL,JK))
      ZDZ5(JL,JK)=(PAPH5(JL,JK)-PAPH5(JL,JK-1))/(RG*ZRO5(JL,JK))
      ZDS5(JL,JK)=(PTEN5(JL,JK-1)-PTEN5(JL,JK) &
       & +RG*ZDZ5(JL,JK)/RCPD)/ZTENH5(JL,JK)  
      ZHEAT5(JL)=ZHEAT5(JL) +&
       & (ZDS5(JL,JK)+0.608_JPRB*(PQEN5(JL,JK-1)-PQEN5(JL,JK)))&
       & *(RG*(PMFU5(JL,JK)+PMFD5(JL,JK)))/ZRO5(JL,JK)  
      ZZBUO5(JL,JK)=PTU5(JL,JK)/ZTENH5(JL,JK)-1.0_JPRB
      ZCAPE5(JL)=ZCAPE5(JL) + RG &
       & *( ZZBUO5(JL,JK)+0.608_JPRB*(PQU5(JL,JK)-ZQENH5(JL,JK))&
       & -PLU5(JL,JK) ) * ZDZ5(JL,JK)  
    ENDIF
  ENDDO
ENDDO

! CFL rescaling for cloud base mass flux
ZRESCAL(:)=0._JPRB
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    IF (LDCUM(JL) .AND. (JK >= KCTOP(JL) .AND. JK <= KCBOT(JL))) THEN
      ZMFMAX5(JL)=(PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2
      ZRESCAL(JL)=MAX(ZRESCAL(JL),PMFU5(JL,JK)/ZMFMAX5(JL))
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  IF(LDCUM(JL)) THEN
    IKB=KCBOT(JL)
    ZMFMAX5(JL)=1.0_JPRB/ZRESCAL(JL)
!    ZMFMAX5(JL)=(PAPH5(JL,IKB)-PAPH5(JL,IKB-1))*ZCONS2
    ZMFUB25(JL)=ZCAPE5(JL)/(ZHEAT5(JL)*RTAU)
! Rescale cloud base mass flux for shallow convection
    IF (KTYPE(JL) == 2) THEN
      ZMFUB25(JL)=ZMFUB25(JL)*3._JPRB
    ENDIF
    ZMFUB35(JL)=MAX(ZMFUB25(JL),0.001_JPRB)
    ZMFUB5(JL)=MIN(ZMFUB35(JL),ZMFMAX5(JL))
  ENDIF
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PMFU5(JL,JK)  = ZMFUB5(JL) * PMFU5(JL,JK)
    ZMFUQ5(JL,JK) = ZMFUB5(JL) * ZMFUQ5(JL,JK)
    ZMFUS5(JL,JK) = ZMFUB5(JL) * ZMFUS5(JL,JK)
    ZMFUL5(JL,JK) = ZMFUB5(JL) * ZMFUL5(JL,JK)
    PLUDE5(JL,JK) = ZMFUB5(JL) * PLUDE5(JL,JK)
    ZDMFUP5(JL,JK)= ZMFUB5(JL) * ZDMFUP5(JL,JK)
    PMFD5(JL,JK)  = ZMFUB5(JL) * PMFD5(JL,JK)
    ZMFDQ5(JL,JK) = ZMFUB5(JL) * ZMFDQ5(JL,JK)
    ZMFDS5(JL,JK) = ZMFUB5(JL) * ZMFDS5(JL,JK)
    ZDMFDP5(JL,JK)= ZMFUB5(JL) * ZDMFDP5(JL,JK)
  ENDDO
ENDDO

! Store trajectory for adjoint
ZMFU25(:,:)=PMFU5(:,:)
ZMFUS25(:,:)=ZMFUS5(:,:)
ZMFUQ25(:,:)=ZMFUQ5(:,:)
ZMFUL25(:,:)=ZMFUL5(:,:)
ZDMFUP25(:,:)=ZDMFUP5(:,:)
ZLUDE25(:,:)=PLUDE5(:,:)
ZMFD25(:,:)=PMFD5(:,:)
ZMFDS25(:,:)=ZMFDS5(:,:)
ZMFDQ25(:,:)=ZMFDQ5(:,:)
ZDMFDP25(:,:)=ZDMFDP5(:,:)
ZLGLAC15(:,:)=ZLGLAC5(:,:)

!-----------------------------------------------------------------------

!*   7.         DETERMINE FINAL CONVECTIVE FLUXES IN 'CUFLX2'
!               ---------------------------------------------

CALL CUFLX2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTSPHY,&
 & PTEN5,    PQEN5,    PQSEN5,   ZTENH5,   ZQENH5,&
 & PAPH5,    PAP5,     PGEOH5,   LDCUM,&
 & KCBOT,    KCTOP,    IDTOP,    ITOPM2,&
 & KTYPE,    LLDDRAF,&
 & PMFU5,    PMFD5,    ZMFUS5,   ZMFDS5,&
 & ZMFUQ5,   ZMFDQ5,   ZMFUL5,   PLUDE5,&
 & ZDMFUP5,  ZDMFDP5,  ZDPMEL5,  ZLGLAC5,&
 & PMFLXR5,  PMFLXS5,  PRAIN5 )  

!----------------------------------------------------------------------

!*    8.        UPDATE TENDENCIES FOR T AND Q IN SUBROUTINE CUDTDQN2
!               ----------------------------------------------------

ZTENT15(:,:)=PTENT5(:,:)
ZTENQ15(:,:)=PTENQ5(:,:)

CALL CUDTDQN2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & ITOPM2,   KTYPE,    LDLAND,   LDRAIN, LDCUM,    PTSPHY,&
 & PAPH5,    PTEN5,    ZLGLAC5,  PLUDE5,&
 & ZMFUS5,   ZMFDS5,   ZMFUQ5,   ZMFDQ5,&
 & ZMFUL5,   ZDMFUP5,  ZDMFDP5,  ZDPMEL5,&
 & PTENT5,   PTENQ5,   PENTH5  )  

!----------------------------------------------------------------------

!*    9.           UPDATE TENDENCIES FOR U AND V IN SUBROUTINE CUDUDV2
!                  ---------------------------------------------------

IF(LMFDUDV) THEN

  ZTENU15(:,:)=PTENU5(:,:)
  ZTENV15(:,:)=PTENV5(:,:)

! EPS: Begin
! Intermediate Solution for stability in EPS:
! rescale massfluxes of  shallow convection for stability in Momentum
!-------------------------------------------------------------------

  DO JL=KIDIA,KFDIA
    ZMFS5(JL,:)=1.0_JPRB
    ZMFS25(JL)=1.0_JPRB
    LLDDRAF2(JL)=LDCUM(JL).AND.KTYPE(JL) == 2 .AND. PTSPHY>1800._JPRB
  ENDDO

  DO JK=2,KLEV
    DO JL=KIDIA,KFDIA
      IF(LLDDRAF2(JL)) THEN
        ZMFMAX25=(PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2
        IF(PMFU5(JL,JK)>ZMFMAX25.AND.JK>=KCTOP(JL))  &
         & ZMFS5(JL,JK)=MIN(ZMFS5(JL,JK-1),ZMFMAX25/PMFU5(JL,JK))  
        ZMFS25(JL)=ZMFS5(JL,JK)
      ENDIF
    ENDDO
  ENDDO

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZMFUUS5(JL,JK)=PMFU5(JL,JK)
      ZMFDUS5(JL,JK)=PMFD5(JL,JK)
      IF(LLDDRAF2(JL).AND.JK>=KCTOP(JL)) THEN
        ZMFUUS5(JL,JK)=PMFU5(JL,JK)*ZMFS25(JL)
        ZMFDUS5(JL,JK)=PMFD5(JL,JK)*ZMFS25(JL)
      ENDIF
    ENDDO
  ENDDO

!-------------------------------------------------------------------
! End
! Intermediate Solution for stability in EPS:
! For original code replace line
!  &, PUEN,     PVEN,     ZMFUUS,   ZMFDUS &
!by
!  &, PUEN,     PVEN,     PMFU,     PMFD

  CALL CUDUDV2 &
   & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
   & ITOPM2,   KTYPE,    KCBOT,    LDCUM,    PAPH5,&
   & PUEN5,    PVEN5,    ZMFUUS5,  ZMFDUS5,&
   & ZUU5,     ZUD5,     ZVU5,     ZVD5,&
   & PTENU5,   PTENV5    )  

ENDIF

!----------------------------------------------------------------------

!                --------  ADJOINT COMPUTATIONS  --------

!----------------------------------------------------------------------

!*                           INITIALISATIONS
!                            ---------------

PMFLXR5(:,:)=0.0_JPRB
PMFLXS5(:,:)=0.0_JPRB

ZTENH(:,:) = 0.0_JPRB
ZQENH(:,:) = 0.0_JPRB
ZQSENH(:,:) = 0.0_JPRB
ZTD(:,:) = 0.0_JPRB
ZQD(:,:) = 0.0_JPRB
ZMFUS(:,:) = 0.0_JPRB
ZMFDS(:,:) = 0.0_JPRB
ZMFUQ(:,:) = 0.0_JPRB
ZMFDQ(:,:) = 0.0_JPRB
ZDMFUP(:,:) = 0.0_JPRB
ZDMFDP(:,:) = 0.0_JPRB
ZMFUL(:,:) = 0.0_JPRB
ZRFL(:) = 0.0_JPRB
ZUU(:,:) = 0.0_JPRB
ZVU(:,:) = 0.0_JPRB
ZUD(:,:) = 0.0_JPRB
ZVD(:,:) = 0.0_JPRB
ZMFUB(:) = 0.0_JPRB
ZDPMEL(:,:) = 0.0_JPRB
ZLGLAC(:,:) = 0.0_JPRB
ZQPRCV(:,:) = 0.0_JPRB
ZBUOH(:,:) = 0.0_JPRB
ZWUBASE(:) = 0.0_JPRB

!*    9.           UPDATE TENDENCIES FOR U AND V IN SUBROUTINE CUDUDV2AD
!                  -----------------------------------------------------

IF(LMFDUDV) THEN

  ZMFUUS(:,:)=0.0_JPRB
  ZMFDUS(:,:)=0.0_JPRB
  ZMFS(:)=0.0_JPRB

!-------------------------------------------------------------------
! Intermediate Solution for stability in EPS:
! For original code replace lines
!  &, PUEN5,    PVEN5,    ZMFUUS5,  ZMFDUS5 &
!  &, PUEN,     PVEN,     ZMFUUS,   ZMFDUS &
!by
!  &, PUEN5,    PVEN5,    PMFU5,    PMFD5
!  &, PUEN,     PVEN,     PMFU,     PMFD

  CALL CUDUDV2AD &
   & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
   & ITOPM2,   KTYPE,    KCBOT,    LDCUM,    PAPH5,&
   & PUEN5,    PVEN5,    ZMFUUS5,  ZMFDUS5,&
   & ZUU5,     ZUD5,     ZVU5,     ZVD5,&
   & ZTENU15,  ZTENV15,&
   & PAPH,&
   & PUEN,     PVEN,     ZMFUUS,   ZMFDUS,&
   & ZUU,      ZUD,      ZVU,      ZVD,&
   & PTENU,    PTENV     )  

! EPS: Begin
! rescale massfluxes of  shallow convection for stability in Momentum
!-------------------------------------------------------------------

  DO JK=KLEV,1,-1
    DO JL=KIDIA,KFDIA
      IF(LLDDRAF2(JL).AND.JK>=KCTOP(JL)) THEN
        PMFD (JL,JK)=PMFD (JL,JK)+ZMFS25(JL)  *ZMFDUS (JL,JK)
        ZMFS (JL)   =ZMFS (JL)   +PMFD5(JL,JK)*ZMFDUS (JL,JK)
        ZMFDUS(JL,JK)=0.0_JPRB

        PMFU (JL,JK)=PMFU (JL,JK)+ZMFS25(JL)  *ZMFUUS (JL,JK)
        ZMFS (JL)   =ZMFS (JL)   +PMFU5(JL,JK)*ZMFUUS (JL,JK)
        ZMFUUS(JL,JK)=0.0_JPRB
      ENDIF

      PMFD (JL,JK)=PMFD (JL,JK) + ZMFDUS (JL,JK)
      ZMFDUS(JL,JK)=0.0_JPRB

      PMFU (JL,JK)=PMFU (JL,JK) + ZMFUUS (JL,JK)
      ZMFUUS(JL,JK)=0.0_JPRB
    ENDDO
  ENDDO

  DO JK=KLEV,2,-1
    DO JL=KIDIA,KFDIA
      IF(LLDDRAF2(JL)) THEN
        ZMFMAX25=(PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2
!LOP No perturbation of mass-flux limiter
!        ZMFMAX=0.0_JPRB

        IF(PMFU5(JL,JK)>ZMFMAX25.AND.JK>=KCTOP(JL)) THEN
          IF (ZMFMAX25/PMFU5(JL,JK) < ZMFS5(JL,JK-1)) THEN
!            ZMFMAX=ZMFMAX+ZMFS(JL)/PMFU5(JL,JK)
            PMFU(JL,JK)=PMFU(JL,JK)-ZMFS(JL)*ZMFMAX25/(PMFU5(JL,JK)*PMFU5(JL,JK))
            ZMFS(JL)=0.0_JPRB
          ENDIF
        ENDIF
 
!        PAPH(JL,JK  )=PAPH(JL,JK  )+ZMFMAX
!        PAPH(JL,JK-1)=PAPH(JL,JK-1)-ZMFMAX
!        ZMFMAX=0.0_JPRB
      ENDIF
    ENDDO
  ENDDO

  DO JL=KIDIA,KFDIA
    ZMFS(JL)=0.0_JPRB
  ENDDO

ENDIF

!----------------------------------------------------------------------

!*    8.           UPDATE TENDENCIES FOR T AND Q IN SUBROUTINE CUDTDQNAD
!                  -----------------------------------------------------

CALL CUDTDQN2AD &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & ITOPM2,   KTYPE,    KCBOT,&
 & LDLAND,   LDRAIN,   LDCUM,    PTSPHY,&
 & PAPH5,    PTEN5,    ZLGLAC5,  ZLUDE25,&
 & ZMFUS5,   ZMFDS5,   ZMFUQ5,   ZMFDQ5,&
 & ZMFUL5,   ZDMFUP5,  ZDMFDP5,  ZDPMEL5,&
 & ZTENT15,  ZTENQ15,  PENTH5,&
 & PAPH,     PTEN,     ZLGLAC,   PLUDE,&
 & ZMFUS,    ZMFDS,    ZMFUQ,    ZMFDQ,&
 & ZMFUL,    ZDMFUP,   ZDMFDP,   ZDPMEL,&
 & PTENT,    PTENQ,    PENTH  )  

!----------------------------------------------------------------------

!*   7.      DETERMINE FINAL CONVECTIVE FLUXES IN 'CUFLX2AD'
!            -----------------------------------------------

CALL CUFLX2AD &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTSPHY,&
 & PTEN5,    PQEN5,    ZQSEN15,  ZTENH5,   ZQENH5,&
 & PAPH5,    PAP5,     PGEOH5,   LDLAND,   LDCUM, &
 & KCBOT,    KCTOP,    IDTOP,    ITOPM2,&
 & KTYPE,    LLDDRAF,&
 & ZMFU25,   ZMFD25,   ZMFUS25,  ZMFDS25,&
 & ZMFUQ25,  ZMFDQ25,  ZMFUL25,  ZLUDE25,&
 & ZDMFUP25, ZDMFDP25, ZDPMEL5,  ZLGLAC15,&
 & PMFLXR5,  PMFLXS5,  PRAIN5,&
 & PTEN,     PQEN,     PQSEN,    ZTENH,    ZQENH,&
 & PAPH,     PAP,      PGEOH,&
 & PMFU,     PMFD,     ZMFUS,    ZMFDS,&
 & ZMFUQ,    ZMFDQ,    ZMFUL,    PLUDE,&
 & ZDMFUP,   ZDMFDP,   ZDPMEL,   ZLGLAC,&
 & PMFLXR,   PMFLXS,   PRAIN )  

!*    6.        SIMPLIFIED CONVECTION SCHEME:
!*              CALCULATE CLOUD BASE MASSFLUX FROM A
!*              CAPE CLOSURE FOR ALL TYPES OF CONVECTION,
!*              AND FROM THE PROFILE OF RATIO M(z)/Mbase
!*              WHICH WAS CALCULATED IN CUASCN2.
!*              RESCALE ALL MASS-FLUXES ACCORDINGLY.
!           ---------------------------------------------

DO JK=KLEV,1,-1
  DO JL=KIDIA,KFDIA
    ZMFUB(JL)=ZMFUB(JL)+ZDMFDP(JL,JK)*ZDMFDP15(JL,JK)
    ZDMFDP(JL,JK)=ZDMFDP(JL,JK)*ZMFUB5(JL)

    ZMFUB(JL)=ZMFUB(JL)+ZMFDS(JL,JK)*ZMFDS15(JL,JK)
    ZMFDS(JL,JK)=ZMFDS(JL,JK)*ZMFUB5(JL)

    ZMFUB(JL)=ZMFUB(JL)+ZMFDQ(JL,JK)*ZMFDQ15(JL,JK)
    ZMFDQ(JL,JK)=ZMFDQ(JL,JK)*ZMFUB5(JL)

    ZMFUB(JL)=ZMFUB(JL)+PMFD(JL,JK)*ZMFD15(JL,JK)
    PMFD(JL,JK)=PMFD(JL,JK)*ZMFUB5(JL)

    ZMFUB(JL)=ZMFUB(JL)+ZDMFUP(JL,JK)*ZDMFUP15(JL,JK)
    ZDMFUP(JL,JK)=ZDMFUP(JL,JK)*ZMFUB5(JL)

    ZMFUB(JL)=ZMFUB(JL)+PLUDE(JL,JK)*ZLUDE15(JL,JK)
    PLUDE(JL,JK)=PLUDE(JL,JK)*ZMFUB5(JL)

    ZMFUB(JL)=ZMFUB(JL)+ZMFUL(JL,JK)*ZMFUL15(JL,JK)
    ZMFUL(JL,JK)=ZMFUL(JL,JK)*ZMFUB5(JL)

    ZMFUB(JL)=ZMFUB(JL)+ZMFUS(JL,JK)*ZMFUS15(JL,JK)
    ZMFUS(JL,JK)=ZMFUS(JL,JK)*ZMFUB5(JL)

    ZMFUB(JL)=ZMFUB(JL)+ZMFUQ(JL,JK)*ZMFUQ15(JL,JK)
    ZMFUQ(JL,JK)=ZMFUQ(JL,JK)*ZMFUB5(JL)

    ZMFUB(JL)=ZMFUB(JL)+PMFU(JL,JK)*ZMFU15(JL,JK)
    PMFU(JL,JK)=PMFU(JL,JK)*ZMFUB5(JL)
  ENDDO
ENDDO

ZCAPE(:)=0.0_JPRB
ZHEAT(:)=0.0_JPRB

DO JL=KIDIA,KFDIA
  IF(LDCUM(JL)) THEN
    IKB=KCBOT(JL)
!LOP No perturbation of mass-flux limiter
!    ZMFMAX=0.0_JPRB

! Reduce cloud base mass flux perturbation if required
    IF (LREGCV) THEN
      ZMFUB(JL)=ZMFUB(JL)*0.25_JPRB
    ENDIF

!    IF (ZMFUB35(JL) >= ZMFMAX5(JL)) THEN
!      ZMFMAX=ZMFMAX+ZMFUB(JL)
!      ZMFUB(JL)=0.0_JPRB
!    ENDIF
    IF (ZMFUB35(JL) >= ZMFMAX5(JL)) ZMFUB(JL)=0.0_JPRB
    IF (ZMFUB25(JL) <= 0.001_JPRB) ZMFUB(JL)=0.0_JPRB

! Rescale cloud base mass flux for shallow convection
    IF (KTYPE(JL) == 2) THEN
      ZMFUB(JL)=ZMFUB(JL)*3._JPRB
    ENDIF

    ZCAPE(JL)=ZCAPE(JL)+ZMFUB(JL)/(RTAU*ZHEAT5(JL))
    ZHEAT(JL)=ZHEAT(JL)-ZMFUB(JL)*ZCAPE5(JL)/(RTAU*ZHEAT5(JL)**2)
    ZMFUB(JL)=0.0_JPRB

!    PAPH(JL,IKB  )=PAPH(JL,IKB  )+ZMFMAX*ZCONS2
!    PAPH(JL,IKB-1)=PAPH(JL,IKB-1)-ZMFMAX*ZCONS2
!    ZMFMAX=0.0_JPRB
  ENDIF
ENDDO

DO JK=KLEV,1,-1
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL).AND.JK <= KCBOT(JL).AND.JK > KCTOP(JL)) THEN
      ZZBUO=0.0_JPRB
      ZDS=0.0_JPRB
      ZRO=0.0_JPRB
      ZDZ=0.0_JPRB

      ZFACT2=ZCAPE(JL)*RG*ZDZ5(JL,JK)
      ZZBUO       =ZZBUO       +ZFACT2
      PQU(JL,JK)  =PQU(JL,JK)  +0.608_JPRB*ZFACT2
      ZQENH(JL,JK)=ZQENH(JL,JK)-0.608_JPRB*ZFACT2
      PLU(JL,JK)  =PLU(JL,JK)  -ZFACT2
      ZDZ         =ZDZ         +ZCAPE(JL)*RG*(ZZBUO5(JL,JK) &
       & +0.608_JPRB*(PQU5(JL,JK)-ZQENH5(JL,JK))-PLU5(JL,JK))  

      PTU(JL,JK)=PTU(JL,JK)+ZZBUO/ZTENH5(JL,JK)
      ZTENH(JL,JK)=ZTENH(JL,JK)-ZZBUO*PTU5(JL,JK) &
       & /ZTENH5(JL,JK)**2  
      ZZBUO=0.0_JPRB

      ZFACT1=RG/ZRO5(JL,JK)
      ZFACT3=ZFACT1*(ZMFU15(JL,JK)+ZMFD15(JL,JK))
      ZFACT4=ZFACT1*(ZDS5(JL,JK) &
       & +0.608_JPRB*(PQEN5(JL,JK-1)-PQEN5(JL,JK)))  
      ZDS          =ZDS          +ZFACT3*ZHEAT(JL)
      PQEN(JL,JK-1)=PQEN(JL,JK-1)+0.608_JPRB*ZFACT3*ZHEAT(JL)
      PQEN(JL,JK  )=PQEN(JL,JK  )-0.608_JPRB*ZFACT3*ZHEAT(JL)
      PMFU(JL,JK)  =PMFU(JL,JK)  +ZFACT4*ZHEAT(JL)
      PMFD(JL,JK)  =PMFD(JL,JK)  +ZFACT4*ZHEAT(JL)
      ZRO          =ZRO          -ZFACT4*ZHEAT(JL) &
       & *(ZMFU15(JL,JK)+ZMFD15(JL,JK))/ZRO5(JL,JK)  

      ZFACT5=1.0_JPRB/ZTENH5(JL,JK)
      PTEN(JL,JK-1)=PTEN(JL,JK-1)+ZFACT5*ZDS
      PTEN(JL,JK  )=PTEN(JL,JK  )-ZFACT5*ZDS
      ZDZ          =ZDZ          +ZFACT5*ZDS*RG/RCPD
      ZTENH(JL,JK) =ZTENH(JL,JK) -ZFACT5*ZDS*ZDS5(JL,JK)
      ZDS=0.0_JPRB

      ZFACT6=1.0_JPRB/(RG*ZRO5(JL,JK))
      PAPH(JL,JK  )=PAPH(JL,JK  )+ZFACT6*ZDZ
      PAPH(JL,JK-1)=PAPH(JL,JK-1)-ZFACT6*ZDZ
      ZRO=ZRO-ZFACT6*ZDZ*(PAPH5(JL,JK)-PAPH5(JL,JK-1))/ZRO5(JL,JK)
      ZDZ=0.0_JPRB

      PAPH(JL,JK)=PAPH(JL,JK)+ZRO*ZRO5(JL,JK)/PAPH5(JL,JK)
      ZTENH(JL,JK)=ZTENH(JL,JK)-ZRO*ZRO5(JL,JK)/ZTENH5(JL,JK)
      ZRO=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  ZCAPE(JL)=0.0_JPRB
  ZHEAT(JL)=0.0_JPRB
ENDDO

!*    5.           CUMULUS DOWNDRAFT CALCULATIONS
!                  ------------------------------

IF(LMFDD) THEN

!*            DETERMINE LFS AND DOWNDRAFTS IN 'CUDDRAFN2TL'
!             SIMPLIFIED SCHEME
!             ---------------------------------------------

  PMFD5(:,:)=0.0_JPRB

  CALL CUDDRAFN2AD &
   & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
   & KCBOT,    KCTOP,    LDLAND,   LDCUM,&
   & ZTENH5,   ZQENH5,   PUEN5,    PVEN5,&
   & PTEN5,    ZQSEN25,  PGEO5,&
   & PGEOH5,   PAPH5,    PTU5,     PQU5,     PLU5,&
   & ZUU5,     ZVU5,     ZRFL15,&
   & ZTD5,     ZQD5,     ZUD5,     ZVD5,     ZMFU15,&
   & PMFD5,    ZMFDS5,   ZMFDQ5,   ZDMFDP5,&
   & IDTOP,    LLDDRAF,&
   & ZTENH,    ZQENH,    PUEN,     PVEN,&
   & PTEN,     PQSEN,    PGEO,&
   & PGEOH,    PAPH,     PTU,      PQU,      PLU,&
   & ZUU,      ZVU,      ZRFL,&
   & ZTD,      ZQD,      ZUD,      ZVD,      PMFU,&
   & PMFD,     ZMFDS,    ZMFDQ,    ZDMFDP )  

ENDIF

! Initializations

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PMFD (JL,JK)=0.0_JPRB
    ZMFDS (JL,JK)=0.0_JPRB
    ZMFDQ (JL,JK)=0.0_JPRB
    ZDMFDP (JL,JK)=0.0_JPRB
    ZDPMEL (JL,JK)=0.0_JPRB
  ENDDO
ENDDO

!*   4.         SIMPLIFIED CONVECTION SCHEME
!*              COMPUTE VERTICAL PROFILE OF RATIO M(z)/Mbase
!               --------------------------------------------

DO JK=KLEV,2,-1
  DO JL=KIDIA,KFDIA
    ZDMFUP(JL,JK)=ZDMFUP(JL,JK)+ZRFL(JL)
  ENDDO
ENDDO
DO JL=KIDIA,KFDIA
  ZDMFUP(JL,1)=ZDMFUP(JL,1)+ZRFL(JL)
  ZRFL(JL)=0.0_JPRB
ENDDO

CALL CUASCN2AD &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PGEO5,    PGEOH5,   ZQPRCV5,&
 & ZBUOH5,   ZWUBASE5, LL_LDCUM1,   KTYPE,&
 & PTU5,     PQU5,     PLU5,&
 & PMFU5,    ZMFUB45,&
 & ZMFUS5,   ZMFUQ5,   ZMFUL5,   PLUDE5,   ZDMFUP5,&
 & I_KCBOT1,   KCTOP,    ISTUP,&
 & PGEO,     PGEOH,    ZQPRCV,&
 & ZBUOH,    ZWUBASE,&
 & PTU,      PQU,      PLU,&
 & PMFU,     ZMFUB,&
 & ZMFUS,    ZMFUQ,    ZMFUL,    PLUDE,    ZDMFUP )  

ZMFUB(:)=0.0_JPRB

!*    3.           CLOUD BASE CALCULATIONS
!                  -----------------------

CALL CUBASEN2AD &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & ZTENH5,   ZQENH5,   PGEOH5,   PAPH5,&
 & PQHFL5,   PAHFS5,   PSSTRU5,  PSSTRV5,&
 & PTEN5,    PQEN5,    ZQSEN25,  PGEO5,&
 & PUEN5,    PVEN5,&
 & PTU5,     PQU5,     PLU5,     ZUU5,     ZVU5,&
 & ZBUOH5,   ZWUBASE5, ZLGLAC5,  ZQPRCV5,&
 & KTYPE,    ILAB,     LDCUM,    LDSC,&
 & KCBOT,    KBOTSC,   ICTOP0,   ISTUP,&
 & ZTENH,    ZQENH,    PGEOH,    PAPH,&
 & PQHFL,    PAHFS,    PSSTRU,   PSSTRV,&
 & PTEN,     PQEN,     PQSEN,    PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      ZUU,      ZVU,&
 & ZBUOH,    ZWUBASE,  ZLGLAC,   ZQPRCV )  

!*    2.       INITIALIZE VALUES AT VERTICAL GRID POINTS IN 'CUININ2AD'
!              --------------------------------------------------------

CALL CUININ2AD &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTEN5,    PQEN5,    ZQSEN25,  PUEN5,    PVEN5,&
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

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUMASTRN2AD',1,ZHOOK_HANDLE)
END SUBROUTINE CUMASTRN2AD
