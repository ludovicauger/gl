SUBROUTINE CUMASTRN2 &
 & (  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KSTEP,    KSTART,   LDLAND,   LDRAIN, PTSPHY,&
 & PTEN,     PQEN,     PUEN,     PVEN,&
 & PVERVEL,  PQSEN,    PQHFL,    PAHFS,&
 & psstru,   psstrv,&
 & PAP,      PAPH,     PGEO,     PGEOH,&
 & PTENT,    PTENQ,    PTENU,    PTENV,&
 & LDCUM,    KTYPE,    KCBOT,    KCTOP,&
 & KBOTSC,   LDSC,&
 & PTU,      PQU,      PLU,      PLUDE,&
 & PENTH,    PMFLXR,   PMFLXS,   PRAIN,&
 & PMFU,     PMFD,&
 & PMFUDE_RATE,        PMFDDE_RATE,    PCAPE,&
 & KTRAC,    PCEN,     PTENC )       

!**** *CUMASTRN2*  MASTER ROUTINE FOR SIMPLIFIED CUMULUS MASSFLUX-SCHEME

!     P. LOPEZ       E.C.M.W.F.     12/2003
!     Inspired from M.TIEDTKE (1989) and D.GREGORY (1996), E.C.M.W.F.

!     PURPOSE
!     -------

!          THIS ROUTINE COMPUTES THE PHYSICAL TENDENCIES OF THE
!     PROGNOSTIC VARIABLES T,Q,U AND V DUE TO CONVECTIVE PROCESSES.
!     PROCESSES CONSIDERED ARE: CONVECTIVE FLUXES, FORMATION OF
!     PRECIPITATION, EVAPORATION OF FALLING RAIN BELOW CLOUD BASE,
!     SATURATED CUMULUS DOWNDRAFTS.

!**   INTERFACE.
!     ----------

!          *CUMASTRN2* IS CALLED FROM *CUCALLN2*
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
!    *KTRAC*        NUMBER OF CHEMICAL TRACERS
!    *KSTEP*        CURRENT TIME STEP INDEX
!    *KSTART*       FIRST STEP OF MODEL

!     INPUT PARAMETERS (LOGICAL)

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)

!     INPUT PARAMETERS (REAL)

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                       S
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PCEN*         PROVISIONAL ENVIRONMENT TRACER CONCENTRATIONS KG/KG 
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

!    *PTENT*        TEMPERATURE TENDENCY                           K/S
!    *PTENQ*        MOISTURE TENDENCY                             KG/(KG S)
!    *PTENU*        TENDENCY OF U-COMP. OF WIND                    M/S2
!    *PTENV*        TENDENCY OF V-COMP. OF WIND                    M/S2
!    *PTENC*        TENDENCY OF CHEMICAL TRACERS                   1/S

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
!    *PMFUDE_RATE*  UPDRAFT DETRAINMENT RATE                      KG/(M3*S)
!    *PMFDDE_RATE*  DOWNDRAFT DETRAINMENT RATE                    KG/(M3*S)
!    *CAPE*         CONVECTVE AVAILABLE POTENTIAL ENERGY           J/KG

!     EXTERNALS.
!     ----------

!     CUININ2:   INITIALIZES VALUES AT VERTICAL GRID USED IN CU-PARAMETR.
!     CUBASEN2:  CLOUD BASE CALCULATION FOR PENETR.AND SHALLOW CONVECTION
!     CUASCN2:   CLOUD ASCENT FOR ENTRAINING PLUME
!     CUDDRAFN2: DOES MOIST DESCENT FOR CUMULUS DOWNDRAFTS
!     CUFLX2:    FINAL ADJUSTMENTS TO CONVECTIVE FLUXES (ALSO IN PBL)
!     CUDQDTN2:  UPDATES TENDENCIES FOR T AND Q
!     CUDUDV2:   UPDATES TENDENCIES FOR U AND V

!     SWITCHES.
!     --------

!     LMFDD2=.TRUE.    CUMULUS DOWNDRAFTS SWITCHED ON
!     LMFDUDV2=.TRUE.  CUMULUS FRICTION SWITCHED ON
!     LMFTRAC=.TRUE.  TRACER TRANSPORT ON

!     MODEL PARAMETERS (DEFINED IN SUBROUTINE SUCUMF)
!     ------------------------------------------------
!     RMFDEPS    FRACTIONAL MASSFLUX FOR DOWNDRAFTS AT LFS

!     REFERENCE.
!     ----------

!          PAPER ON MASSFLUX SCHEME (TIEDTKE, 1989)
!          DRAFT PAPER ON MASSFLUX SCHEME (NORDENG, 1995)
!          PAPER ON LINEARIZED CONVECTION SCHEME (LOPEZ and MOREAU, 2005)

!          MODIFICATIONS
!          -------------
!          M.Hamrud     01-Oct-2003 CY28 Cleaning
!          P.Lopez      01-Oct-2005 New version of linearized convection
!          P. Lopez     14-02-2006  Added transport of tracers 
!          P.Lopez      11-Jan-2007 Changed use of LDRAIN
!          P.Lopez      11-Apr-2007 Optimization (LCVOPT)

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,&
 & RLVTT    ,RLSTT   ,RTT        
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICECU_R    ,RTWAT_RTICE_R  
USE YOECUMF  , ONLY : RMFSOLCT 
USE YOECUMF2 , ONLY : LMFDD2    ,LMFDUDV2  ,RTAU2  ,RDEPTHS2
USE YOEPHY   , ONLY : LMFTRAC

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KLON! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KLEV! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KIDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KFDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(IN)    :: KTRAC
INTEGER(KIND=JPIM)               :: KTDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KSTEP ! Argument NOT used
INTEGER(KIND=JPIM)               :: KSTART ! Argument NOT used
LOGICAL                          :: LDLAND(KLON) ! UNDETERMINED INTENT
LOGICAL           ,INTENT(IN)    :: LDRAIN 
REAL(KIND=JPRB)                  :: PTSPHY ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PUEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PVEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCEN(KLON,KLEV,KTRAC) 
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENC(KLON,KLEV,KTRAC) 
LOGICAL                          :: LDCUM(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KTYPE(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KCBOT(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KCTOP(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KBOTSC(KLON) ! UNDETERMINED INTENT
LOGICAL                          :: LDSC(KLON) ! UNDETERMINED INTENT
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUDE_RATE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFDDE_RATE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCAPE(KLON) 
!     3D DIAGNOSTICS FOR ERA40
!     OTHER CONVECTION DIAGNOSTICS
REAL(KIND=JPRB) ::     ZTENH(KLON,KLEV),       ZQENH(KLON,KLEV),&
 & ZQSENH(KLON,KLEV),&
 & ZTD(KLON,KLEV),         ZQD(KLON,KLEV),&
 & ZMFUS(KLON,KLEV),       ZMFDS(KLON,KLEV),&
 & ZMFUQ(KLON,KLEV),       ZMFDQ(KLON,KLEV),&
 & ZDMFUP(KLON,KLEV),      ZDMFDP(KLON,KLEV),&
 & ZMFUL(KLON,KLEV),       ZRFL(KLON),&
 & ZUU(KLON,KLEV),         ZVU(KLON,KLEV),&
 & ZUD(KLON,KLEV),         ZVD(KLON,KLEV)  
REAL(KIND=JPRB) ::     ZMFUB(KLON)
REAL(KIND=JPRB) ::     ZDPMEL(KLON,KLEV)
REAL(KIND=JPRB) ::     ZLGLAC(KLON,KLEV),      ZQPRCV(KLON,KLEV)
REAL(KIND=JPRB) ::     ZWUBASE(KLON),          ZBUOH(KLON,KLEV)
REAL(KIND=JPRB) ::     ZRESCAL(KLON)
REAL(KIND=JPRB) ::     ZDHPBL(KLON)

INTEGER(KIND=JPIM) ::  ILAB(KLON,KLEV),  IDTOP(KLON),ICTOP0(KLON),ILWMIN(KLON)
INTEGER(KIND=JPIM) ::  ISTUP(KLON)
REAL(KIND=JPRB) ::     ZHEAT(KLON)
LOGICAL ::  LLDDRAF(KLON), LLDDRAF2(KLON), LLDDRAF3(KLON), LLDCUM(KLON)

INTEGER(KIND=JPIM) :: IKB, ITOPM2, JK, JL
  
REAL(KIND=JPRB) :: ZCONS2, ZDZ, ZMFMAX, ZPBMPT, ZRO, ZDS
REAL(KIND=JPRB) :: ZCONS1, ZCONS3, ZCONS4, ZEPS
REAL(KIND=JPRB) :: ZQUMQE, ZDQMIN, ZDH, ZTENDH
          
REAL(KIND=JPRB) :: ZRHO            ! air density

! scaling factor for momentum and tracer mass flux
REAL(KIND=JPRB) :: ZMFS(KLON), ZMFUUS(KLON,KLEV), ZMFDUS(KLON,KLEV),& 
           &       ZMFUDR(KLON,KLEV), ZMFDDR(KLON,KLEV)
REAL(KIND=JPRB) :: ZMFUUB(KLON)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

LOGICAL            :: LLCVOPT
LOGICAL            :: LLDUM1(KLON), LLDUM(KLON,KLEV)
REAL(KIND=JPRB)    :: ZDUM1(KLON), ZDUM(KLON,KLEV), ZDUM3(KLON,3,KLEV)
INTEGER(KIND=JPIM) :: IDUM1(KLON), IDUM(KLON,KLEV)

#include "cuascn2.intfb.h"
#include "cubasen2.intfb.h"
#include "cuddrafn2.intfb.h"
#include "cudtdqn2.intfb.h"
#include "cududv2.intfb.h"
#include "cuflx2.intfb.h"
#include "cuinin2.intfb.h"
#include "cuctracer.intfb.h"

#include "fcttre.h"

!---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUMASTRN2',0,ZHOOK_HANDLE)

LLCVOPT=.FALSE.

!     1.           SPECIFY CONSTANTS AND PARAMETERS
!                  --------------------------------

ZEPS=1.0E-10_JPRB
ZCONS1=1.0E-06_JPRB
ZCONS2=1.0_JPRB/(RG*PTSPHY)
ZCONS3=RCPD*ZCONS1
ZCONS4=RLVTT*ZCONS1

!----------------------------------------------------------------------

!*    2.           INITIALIZE VALUES AT VERTICAL GRID POINTS IN 'CUINI'
!                  ---------------------------------------------------

CALL CUININ2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & LDRAIN,&
 & PTEN,     PQEN,     PQSEN,    PUEN,     PVEN,&
 & PVERVEL,  PGEO,     PAPH,     PAP,&
 & ILWMIN,   ILAB,&
 & ZTENH,    ZQENH,    ZQSENH,   PGEOH,&
 & PTU,      PQU,      ZTD,      ZQD,&
 & ZUU,      ZVU,      ZUD,      ZVD,&
 & PLU     )  

!---------------------------------------------------------------------

!*    3.           CLOUD BASE CALCULATIONS
!                  -----------------------

!*                 DETERMINE CLOUD BASE VALUES IN 'CUBASEN2'
!                  -----------------------------------------

CALL CUBASEN2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & LDRAIN,   LLCVOPT,&
 & ZTENH,    ZQENH,    PGEOH,    PAPH,&
 & PQHFL,    PAHFS,    PSSTRU,   PSSTRV,&
 & PTEN,     PQEN,     PQSEN,    PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      ZUU,      ZVU,&
 & ZBUOH,    ZWUBASE,  ZLGLAC,   ZQPRCV,&
 & KTYPE,    ILAB,     LDCUM,    LDSC,&
 & KCBOT,    KBOTSC,   ICTOP0,   ISTUP,&
 & ZDUM,     ZDUM,     ZDUM,     ZDUM,&
 & ZDUM,     ZDUM,     ZDUM,     ZDUM1,&
 & ZDUM,     ZDUM,     ZDUM,     ZDUM,&
 & ZDUM1,    ZDUM1,    ZDUM1,    ZDUM1,&
 & ZDUM1,    ZDUM1,    ZDUM1,    ZDUM,     ZDUM3,&
 & IDUM1,    IDUM,     LLDUM1,   LLDUM,&
 & LLDUM,    LLDUM )
  

! CALCULATE COLUMN AND SUB CLOUD LAYER MOISTURE CONVERGENCE
! AND SUB CLOUD LAYER MOIST STATIC ENERGY CONVERGENCE
ZDHPBL(:)=0.0_JPRB
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL) .AND. JK >= KCBOT(JL)) THEN
      ZTENDH=RLVTT*PTENQ(JL,JK)+RCPD*PTENT(JL,JK)
      ZDHPBL(JL)=ZDHPBL(JL)+ZTENDH*(PAPH(JL,JK+1)-PAPH(JL,JK))*ZCONS1
    ENDIF
  ENDDO
ENDDO

!*                 SPECIFY CLOUD TYPE
!*

DO JL=KIDIA,KFDIA
  IF (LDCUM(JL)) THEN
    IF (KTYPE(JL) /= 3) THEN
      ZPBMPT=PAPH(JL,KCBOT(JL))-PAPH(JL,ICTOP0(JL))
      IF (ZPBMPT >= RDEPTHS2) THEN
        KTYPE(JL)=1
      ELSE
        KTYPE(JL)=2
      ENDIF
    ENDIF
  ENDIF
ENDDO

!*    4.        SIMPLIFIED CONVECTION SCHEME
!*              COMPUTE VERTICAL PROFILE OF RATIO M(z)/Mbase
!               --------------------------------------------

!DIR$ IVDEP
!OCL NOVREC
DO JL=KIDIA,KFDIA
  IF (LDCUM(JL)) THEN
    ZMFUB(JL)=1.0_JPRB
    KCTOP(JL)=ICTOP0(JL)
  ELSE
    ZMFUB(JL)=0.0_JPRB
  ENDIF
ENDDO

CALL CUASCN2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTSPHY,   ZQENH,    PTENQ,&
 & PGEO,     PGEOH,    PAP,      PAPH,     ZQPRCV,&
 & ZBUOH,    ZWUBASE,  LDCUM,    KTYPE,&
 & PTU,      PQU,      PLU,&
 & PMFU ,    ZMFUB,&
 & ZMFUS,    ZMFUQ,    ZMFUL,    PLUDE,    ZDMFUP,&
 & KCBOT,    KCTOP,    ISTUP,    PMFUDE_RATE)  

!*                 SPECIFY CLOUD TYPE
!*

DO JL=KIDIA,KFDIA
  IF (LDCUM(JL)) THEN
    IF (KTYPE(JL) /= 3) THEN
      ZPBMPT=PAPH(JL,KCBOT(JL))-PAPH(JL,KCTOP(JL))
      IF (ZPBMPT >= RDEPTHS2) THEN
        KTYPE(JL)=1
      ELSE
        KTYPE(JL)=2
      ENDIF
    ENDIF
  ENDIF
ENDDO

DO JL=KIDIA,KFDIA
  ZRFL(JL)=ZDMFUP(JL,1)
ENDDO
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    ZRFL(JL)=ZRFL(JL)+ZDMFUP(JL,JK)
  ENDDO
ENDDO

! Initializations 

LLDDRAF(:)=.FALSE.
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PMFD(JL,JK)=0.0_JPRB
    ZMFDS(JL,JK)=0.0_JPRB
    ZMFDQ(JL,JK)=0.0_JPRB
    ZDMFDP(JL,JK)=0.0_JPRB
    ZDPMEL(JL,JK)=0.0_JPRB
    PMFDDE_RATE(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

!-----------------------------------------------------------------------

!*    5.           CUMULUS DOWNDRAFT CALCULATIONS
!                  ------------------------------

IF(LMFDD2) THEN

!*                 DETERMINE LFS AND DOWNDRAFTS IN 'CUDDRAFN2'
!                  SIMPLIFIED SCHEME
!                  -------------------------------------------

  CALL CUDDRAFN2 &
   & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
   & KCBOT,    KCTOP,    LDLAND,   LDCUM,  LDRAIN,&
   & ZTENH,    ZQENH,    PUEN,     PVEN,&
   & PTEN,     PQSEN,    PGEO,&
   & PGEOH,    PAPH,     PTU,      PQU,      PLU,&
   & ZUU,      ZVU,      ZRFL,&
   & ZTD,      ZQD,      ZUD,      ZVD,      PMFU,&
   & PMFD,     ZMFDS,    ZMFDQ,    ZDMFDP,&
   & IDTOP,    LLDDRAF,&
   & PMFDDE_RATE )  

ENDIF

!*    6.        SIMPLIFIED CONVECTION SCHEME:
!*              CALCULATE CLOUD BASE MASSFLUX FROM A
!*              CAPE CLOSURE FOR ALL TYPES OF CONVECTION,
!*              AND FROM THE PROFILE OF RATIO M(z)/Mbase
!*              WHICH WAS CALCULATED IN CUASCN2.
!*              RESCALE ALL MASS-FLUXES ACCORDINGLY.
!           ---------------------------------------------

DO JL=KIDIA,KFDIA
  ZHEAT(JL)=0.0_JPRB
  PCAPE(JL)=0.0_JPRB
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL) .AND. KTYPE(JL) /= 2 .AND.JK <= KCBOT(JL) &
     & .AND.JK > KCTOP(JL)) THEN
      ZRO=PAPH(JL,JK)/(RD*ZTENH(JL,JK))
      ZDZ=(PAPH(JL,JK)-PAPH(JL,JK-1))/(RG*ZRO)
      ZDS=(PTEN(JL,JK-1)-PTEN(JL,JK)+RG*ZDZ/RCPD)/ZTENH(JL,JK)
      ZHEAT(JL)=ZHEAT(JL) +&
       & ( ZDS + 0.608_JPRB*(PQEN(JL,JK-1)-PQEN(JL,JK)) ) *&
       & (RG*(PMFU(JL,JK)+PMFD(JL,JK)))/ZRO
      PCAPE(JL)=PCAPE(JL) + RG &
       & *( (PTU(JL,JK)/ZTENH(JL,JK)-1.0_JPRB)&
       & +0.608_JPRB*(PQU(JL,JK)-ZQENH(JL,JK))&
       & -PLU(JL,JK) ) * ZDZ
    ENDIF
  ENDDO
ENDDO

! CFL rescaling for cloud base mass flux
ZRESCAL(:)=0._JPRB
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    IF (LDCUM(JL) .AND. (JK >= KCTOP(JL) .AND. JK <= KCBOT(JL))) THEN
      ZMFMAX=(PAPH(JL,JK)-PAPH(JL,JK-1))*ZCONS2
      ZRESCAL(JL)=MAX(ZRESCAL(JL),PMFU(JL,JK)/ZMFMAX)
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  IF(LDCUM(JL)) THEN
    IKB=KCBOT(JL)
    ZMFMAX=1.0_JPRB/ZRESCAL(JL)
    IF (KTYPE(JL) /= 2) THEN
      ZMFUB(JL)=PCAPE(JL)/(ZHEAT(JL)*RTAU2)
    ELSE
      IF (ZDHPBL(JL) > 0.0_JPRB) THEN
        ZQUMQE=PQU(JL,IKB)+PLU(JL,IKB)-ZQENH(JL,IKB)
        ZDQMIN=0.01_JPRB*ZQENH(JL,IKB)
        IF (ZDQMIN < ZEPS) ZDQMIN=ZEPS
        ZDH=ZCONS3*(PTU(JL,IKB)-ZTENH(JL,IKB))+ZCONS4*ZQUMQE
        ZDQMIN=ZCONS1*1.0E5_JPRB*ZDQMIN
        IF (ZDH < ZDQMIN) ZDH=ZDQMIN
        ZDH=RG*ZDH
        ZMFUB(JL)=ZDHPBL(JL)/ZDH
!EPS: temporary solution
        IF(PTSPHY > 1800._JPRB) THEN
          ZMFMAX=3._JPRB*ZMFMAX
        ENDIF
      ELSE
        ZMFUB(JL)=ZMFMAX*0.1_JPRB
      ENDIF
!LOP Reduce cloud base mass flux for shallow convection
      ZMFUB(JL)=ZMFUB(JL)*0.3_JPRB
    ENDIF
    ZMFUB(JL)=MAX(ZMFUB(JL),0.001_JPRB)
    ZMFUB(JL)=MIN(ZMFUB(JL),ZMFMAX)
  ELSE
    ZMFUB(JL)=0.0_JPRB
  ENDIF
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PMFU(JL,JK)  = ZMFUB(JL) * PMFU(JL,JK)
    ZMFUQ(JL,JK) = ZMFUB(JL) * ZMFUQ(JL,JK)
    ZMFUS(JL,JK) = ZMFUB(JL) * ZMFUS(JL,JK)
    ZMFUL(JL,JK) = ZMFUB(JL) * ZMFUL(JL,JK)
    PLUDE(JL,JK) = ZMFUB(JL) * PLUDE(JL,JK)
    ZDMFUP(JL,JK)= ZMFUB(JL) * ZDMFUP(JL,JK)
    PMFD(JL,JK)  = ZMFUB(JL) * PMFD(JL,JK)
    ZMFDQ(JL,JK) = ZMFUB(JL) * ZMFDQ(JL,JK)
    ZMFDS(JL,JK) = ZMFUB(JL) * ZMFDS(JL,JK)
    ZDMFDP(JL,JK)= ZMFUB(JL) * ZDMFDP(JL,JK)
    PMFUDE_RATE(JL,JK) = ZMFUB(JL) * PMFUDE_RATE(JL,JK)
    PMFDDE_RATE(JL,JK) = ZMFUB(JL) * PMFDDE_RATE(JL,JK)
  ENDDO
ENDDO

!-----------------------------------------------------------------------

!*    7.        DETERMINE FINAL CONVECTIVE FLUXES IN CUFLX2
!               -------------------------------------------

CALL CUFLX2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & LDRAIN,   PTSPHY,&
 & PTEN,     PQEN,     PQSEN,    ZTENH,    ZQENH,&
 & PAPH,     PAP,      PGEOH,    LDCUM,&
 & KCBOT,    KCTOP,    IDTOP,    ITOPM2,&
 & KTYPE,    LLDDRAF,&
 & PMFU,     PMFD,     ZMFUS,    ZMFDS,&
 & ZMFUQ,    ZMFDQ,    ZMFUL,    PLUDE,&
 & ZDMFUP,   ZDMFDP,   ZDPMEL,   ZLGLAC,&
 & PMFLXR,   PMFLXS,   PRAIN )  

!- rescale DD fluxes if total mass flux becomes negative
!- correct DD detrainment rates if entrainment becomes negative
!- correct UD detrainment rates if entrainment becomes negative
!- conservation correction for precip

ZMFS(:)=1.0_JPRB
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    IF ( LLDDRAF(JL) .AND. JK>=IDTOP(JL)-1 ) THEN
       ZMFMAX=PMFU(JL,JK)*0.98_JPRB
       IF(PMFD(JL,JK)+ZMFMAX+1.E-15_JPRB<0.0_JPRB) THEN
          ZMFS(JL)=MIN(ZMFS(JL),-ZMFMAX/PMFD(JL,JK))
       ENDIF
    ENDIF
  ENDDO
ENDDO
ZMFUUB(:)=0.0_JPRB
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    IF ( ZMFS(JL)<1.0_JPRB .AND. JK>=IDTOP(JL)-1 ) THEN
      PMFD(JL,JK)=PMFD(JL,JK)*ZMFS(JL)
      ZMFDS(JL,JK)=ZMFDS(JL,JK)*ZMFS(JL)
      ZMFDQ(JL,JK)=ZMFDQ(JL,JK)*ZMFS(JL)
      PMFDDE_RATE(JL,JK)=PMFDDE_RATE(JL,JK)*ZMFS(JL)
      ZMFUUB(JL)=ZMFUUB(JL)-(1.0_JPRB-ZMFS(JL))*ZDMFDP(JL,JK)
      PMFLXR(JL,JK+1)=PMFLXR(JL,JK+1)+ZMFUUB(JL)
      ZDMFDP(JL,JK)=ZDMFDP(JL,JK)*ZMFS(JL)
    ENDIF
  ENDDO
ENDDO

!----------------------------------------------------------------------

!*    8.          UPDATE TENDENCIES FOR T AND Q IN SUBROUTINE CUDTDQN2
!                 ----------------------------------------------------

CALL CUDTDQN2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & ITOPM2,   KTYPE,    LDLAND,   LDRAIN, LDCUM,    PTSPHY,&
 & PAPH,     PTEN,     ZLGLAC,   PLUDE,&
 & ZMFUS,    ZMFDS,    ZMFUQ,    ZMFDQ,&
 & ZMFUL,    ZDMFUP,   ZDMFDP,   ZDPMEL,&
 & PTENT,    PTENQ,    PENTH )  

!----------------------------------------------------------------------

!*    9.         UPDATE TENDENCIES FOR U AND V IN SUBROUTINE CUDUDV2
!                ---------------------------------------------------

IF(LMFDUDV2) THEN

! EPS: Begin
! Intermediate Solution for stability in EPS: 
! rescale massfluxes of  shallow convection for stability in Momentum
!-------------------------------------------------------------------

  DO JL=KIDIA,KFDIA
    ZMFS(JL)=1.0_JPRB
    LLDDRAF2(JL)=LDCUM(JL).AND.KTYPE(JL) == 2 .AND. PTSPHY>1800._JPRB
  ENDDO
  DO JK=2,KLEV
    DO JL=KIDIA,KFDIA
      IF(LLDDRAF2(JL)) THEN
        ZMFMAX=(PAPH(JL,JK)-PAPH(JL,JK-1))*ZCONS2
        IF(PMFU(JL,JK)>ZMFMAX.AND.JK>=KCTOP(JL)) &
         & ZMFS(JL)=MIN(ZMFS(JL),ZMFMAX/PMFU(JL,JK))  
      ENDIF
    ENDDO
  ENDDO
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZMFUUS(JL,JK)=PMFU(JL,JK)
      ZMFDUS(JL,JK)=PMFD(JL,JK)
      IF(LLDDRAF2(JL).AND.JK>=KCTOP(JL)) THEN
        ZMFUUS(JL,JK)=PMFU(JL,JK)*ZMFS(JL)
        ZMFDUS(JL,JK)=PMFD(JL,JK)*ZMFS(JL)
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
   & ITOPM2,   KTYPE,    KCBOT,    LDCUM,    PAPH,&
   & PUEN,     PVEN,     ZMFUUS,   ZMFDUS,&
   & ZUU,      ZUD,      ZVU,      ZVD,&
   & PTENU,    PTENV     )  

ENDIF

!----------------------------------------------------------------------

!*   10.0          CHEMICAL TRACER TRANSPORT
!                  -------------------------

IF ( LMFTRAC .AND. KTRAC > 0 ) THEN

! transport switched off for mid-level convection
  DO JL=KIDIA,KFDIA
    IF (LDCUM(JL) .AND. KTYPE(JL)/=3 .AND. KCBOT(JL)-KCTOP(JL) >= 1) THEN
      LLDCUM(JL)=.TRUE.
      LLDDRAF3(JL)=LLDDRAF(JL)
    ELSE
      LLDCUM(JL)=.FALSE.
      LLDDRAF3(JL)=.FALSE.
    ENDIF
  ENDDO
  
! check and correct mass fluxes for CFL criterion

  ZMFS(:)=1.0_JPRB

  IF (RMFSOLCT <= 0.5_JPRB) THEN
    DO JK=2,KLEV
      DO JL=KIDIA,KFDIA
        IF (LLDCUM(JL) .AND. JK >= KCTOP(JL)) THEN
          ZMFMAX=(PAPH(JL,JK)-PAPH(JL,JK-1))*0.8_JPRB*ZCONS2
          IF(PMFU(JL,JK) > ZMFMAX) &
           & ZMFS(JL)=MIN(ZMFS(JL),ZMFMAX/PMFU(JL,JK))  
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      IF (LLDCUM(JL) .AND. JK >= KCTOP(JL)-1) THEN
        ZMFUUS(JL,JK)=PMFU(JL,JK)*ZMFS(JL)
        ZMFUDR(JL,JK)=PMFUDE_RATE(JL,JK)*ZMFS(JL)
      ELSE
        ZMFUUS(JL,JK)=0.0_JPRB
        ZMFUDR(JL,JK)=0.0_JPRB
      ENDIF
      IF ( LLDDRAF3(JL) .AND. JK>=IDTOP(JL)-1) THEN
        ZMFDUS(JL,JK)=PMFD(JL,JK)*ZMFS(JL)
        ZMFDDR(JL,JK)=PMFDDE_RATE(JL,JK)*ZMFS(JL)
      ELSE
        ZMFDUS(JL,JK)=0.0_JPRB
        ZMFDDR(JL,JK)=0.0_JPRB
      ENDIF
    ENDDO
  ENDDO

  CALL CUCTRACER &
   & ( KIDIA,    KFDIA,    KLON,    KTDIA,  KLEV,   KTRAC,&
   &   KTYPE,    KCTOP,    KCBOT,   ISTUP,   IDTOP,&
   &   LLDCUM,   LLDDRAF3, PTSPHY,  PAPH,&
   &   ZMFUUS,   ZMFDUS,   ZMFUDR,  ZMFDDR,&
   &   PCEN,     PTENC )  

ENDIF

!----------------------------------------------------------------------

!*   11.           PUT DETRAINMENT RATES FROM MFLX UNITS IN UNITS MFLX/M 
!                  FOR ERA40
!                  ---------------------------------------------------

DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    IF ( LDCUM(JL) ) THEN
      ZRHO=(PGEOH(JL,JK+1)-PGEOH(JL,JK))/RG  ! dz
      PMFUDE_RATE(JL,JK)=PMFUDE_RATE(JL,JK)/ZRHO
      PMFDDE_RATE(JL,JK)=PMFDDE_RATE(JL,JK)/ZRHO
    ENDIF
  ENDDO
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
   IF (.NOT.LDCUM(JL)) THEN
      PLUDE(JL,JK)=0.0_JPRB
      PLU(JL,JK)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO
!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUMASTRN2',1,ZHOOK_HANDLE)
END SUBROUTINE CUMASTRN2
