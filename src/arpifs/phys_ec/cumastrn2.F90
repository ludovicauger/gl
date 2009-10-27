SUBROUTINE CUMASTRN2 &
 & (  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KSTEP,    KSTART,   LDLAND,   LDRAIN1D,  PTSPHY,&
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

!     PAPER ON MASSFLUX SCHEME (TIEDTKE, 1989)
!     DRAFT PAPER ON MASSFLUX SCHEME (NORDENG, 1995)
!     PAPER ON LINEARIZED CONVECTION SCHEME (LOPEZ and MOREAU, 2005)

!     MODIFICATIONS
!     -------------
!     M.Hamrud     01-Oct-2003 CY28 Cleaning
!     P.Lopez      01-Oct-2005 New version of linearized convection
!     P.Lopez      14-02-2006  Added transport of tracers 
!     P.Lopez      11-Jan-2007 Changed use of LDRAIN1D
!     P.Lopez      11-Apr-2007 Optimization (LCVOPT)
!     P.Lopez      19-Oct-2007 Revised version to improve match to Tiedtke scheme
!     A.Geer       01-Oct-2008 LDRAIN1D name change to reflect usage

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,&
 & RLVTT    ,RLSTT   ,RTT  , RETV       
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICECU_R    ,RTWAT_RTICE_R  
USE YOECUMF2 , ONLY : LMFDD2    ,LMFDUDV2  ,RTAU2      ,RDEPTHS2,&
                    & RUVPER2   ,RMFSOLCT2 ,RMFSOLTQ2  ,RMFSOLUV2  ,&
                    & RMFCMIN2  ,RMFCFL2   ,RMFLIC2    ,RMFLIA2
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
LOGICAL           ,INTENT(IN)    :: LDRAIN1D 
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
REAL(KIND=JPRB) ::     ZERATEU(KLON,KLEV),     ZERATED(KLON,KLEV)

INTEGER(KIND=JPIM) ::  ILAB(KLON,KLEV),  IDTOP(KLON),ICTOP0(KLON),ILWMIN(KLON)
INTEGER(KIND=JPIM) ::  ISTUP(KLON)
REAL(KIND=JPRB)    ::  ZHEAT(KLON)

LOGICAL ::  LLDDRAF(KLON), LLDDRAF2(KLON), LLDDRAF3(KLON), LLDCUM(KLON)

INTEGER(KIND=JPIM) :: IKB, ITOPM2, JK, JL, IK
  
REAL(KIND=JPRB) :: ZCONS2, ZDZ, ZMFMAX, ZPBMPT, ZRO, ZDS
REAL(KIND=JPRB) :: ZCONS, ZCONS1, ZCONS3, ZCONS4, ZEPS
REAL(KIND=JPRB) :: ZQUMQE, ZDQMIN, ZDH, ZTENDH, ZTAU
REAL(KIND=JPRB) :: ZFACT5, ZFACT7, ZFACT8, ZFACT9, ZFACT10, ZFACT12
REAL(KIND=JPRB) :: ZWM, ZTV, ZZBUO
REAL(KIND=JPRB) :: ZRCPD, ZMFA, ZRMFCMIN
          
REAL(KIND=JPRB) :: ZRHO            ! air density

! scaling factor for momentum and tracer mass flux
REAL(KIND=JPRB) :: ZMFS(KLON), ZMFUUS(KLON,KLEV), ZMFDUS(KLON,KLEV),& 
           &       ZMFUDR(KLON,KLEV), ZMFDDR(KLON,KLEV)
REAL(KIND=JPRB) :: ZDMFCOR(KLON)
REAL(KIND=JPRB) :: ZWMEAN(KLON)
REAL(KIND=JPRB) :: ZMFUUB(KLON), ZMFUVB(KLON)

LOGICAL            :: LLCVOPT
LOGICAL            :: LLDUM1(KLON), LLDUM(KLON,KLEV)
REAL(KIND=JPRB)    :: ZDUM1(KLON), ZDUM(KLON,KLEV), ZDUM3(KLON,3,KLEV)
INTEGER(KIND=JPIM) :: IDUM1(KLON), IDUM(KLON,KLEV)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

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
ZRCPD=1.0_JPRB/RCPD
ZCONS1=1.0E-06_JPRB
ZCONS =1.0_JPRB/(RG*PTSPHY)
ZCONS2=RMFCFL2/(RG*PTSPHY)
ZCONS3=RCPD*ZCONS1
ZCONS4=RLVTT*ZCONS1
ZRMFCMIN=1.0_JPRB/RMFCMIN2

!----------------------------------------------------------------------

!*    2.           INITIALIZE VALUES AT VERTICAL GRID POINTS IN 'CUINI'
!                  ---------------------------------------------------

CALL CUININ2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & LDRAIN1D,&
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
 & LDRAIN1D, LLCVOPT,  LDLAND,&
 & ZTENH,    ZQENH,    PGEOH,    PAP,      PAPH,&
 & PQHFL,    PAHFS,    PSSTRU,   PSSTRV,&
 & PTEN,     PQEN,     PQSEN,    PGEO,&
 & PTU,      PQU,      PLU,&
 & ZBUOH,    ZWUBASE,  ZLGLAC,   ZQPRCV,&
 & KTYPE,    ILAB,     LDCUM,    LDSC,&
 & KCBOT,    KBOTSC,   ICTOP0,   ISTUP,&
 & ZDUM,     ZDUM,     ZDUM,&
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
 & LDRAIN1D, PTSPHY,   PTEN,     ZTENH,    ZQENH,&
 & PGEO,     PGEOH,    PQEN,     PQSEN,&
 & PAP,      PAPH,&
 & ZLGLAC,   ZQPRCV,&
 & ZBUOH,    ZWUBASE,  LDCUM,    KTYPE,&
 & PTU,      PQU,      PLU,&
 & PMFU ,    ZMFUB,&
 & ZMFUS,    ZMFUQ,    ZMFUL,    PLUDE,    ZDMFUP,&
 & KCBOT,    KCTOP,    ISTUP,    PMFUDE_RATE,  ZWMEAN,&
 & ZERATEU)  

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
    ZERATED(JL,JK)=0.0_JPRB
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
   & KCBOT,    KCTOP,    LDCUM,  LDRAIN1D,&
   & ZTENH,    ZQENH,&
   & PTEN,     PQSEN,    PGEO,&
   & PGEOH,    PAPH,     PTU,      PQU,&
   & ZRFL,     ZTD,      ZQD,      PMFU,&
   & PMFD,     ZMFDS,    ZMFDQ,    ZDMFDP,&
   & IDTOP,    LLDDRAF,&
   & PMFDDE_RATE, ZERATED )  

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
      ZTV=ZTENH(JL,JK)*(1.0_JPRB+RETV*ZQENH(JL,JK))
      ZRO=PAPH(JL,JK)/(RD*ZTV)
      ZDZ=PGEOH(JL,JK-1)-PGEOH(JL,JK)
      ZFACT5=1.0_JPRB/ZTENH(JL,JK)
      ZDS=(PTEN(JL,JK-1)-PTEN(JL,JK)+ZDZ/RCPD)*ZFACT5
      ZHEAT(JL)=ZHEAT(JL) +&
       & ( ZDS + RETV*(PQEN(JL,JK-1)-PQEN(JL,JK)) ) *&
       & (RG*(PMFU(JL,JK)+PMFD(JL,JK)))/ZRO
      ZZBUO=PTU(JL,JK)*ZFACT5-1.0_JPRB
      PCAPE(JL)=PCAPE(JL) + &
       & ( ZZBUO+RETV*(PQU(JL,JK)-ZQENH(JL,JK))&
       & - PLU(JL,JK) ) * ZDZ
    ENDIF
  ENDDO
ENDDO

! CFL rescaling for cloud base mass flux
ZRESCAL(:)=0.0_JPRB
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    IF (LDCUM(JL) .AND. (JK >= KCTOP(JL) .AND. JK <= KCBOT(JL))) THEN
      ZMFMAX=(PAPH(JL,JK)-PAPH(JL,JK-1))*ZCONS2*RMFLIC2+RMFLIA2
      ZRESCAL(JL)=MAX(ZRESCAL(JL),PMFU(JL,JK)/ZMFMAX)
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  IF(LDCUM(JL)) THEN
    IKB=KCBOT(JL)
    ZMFMAX=1.0_JPRB/ZRESCAL(JL)
    IF (KTYPE(JL) /= 2) THEN
      IK=KCTOP(JL)
      IF (ZWMEAN(JL) < 15.0_JPRB) THEN
        ZWM = 2.0_JPRB + ZWMEAN(JL)
      ELSE
        ZWM = 17.0_JPRB
      ENDIF
      ZFACT7=RTAU2/(ZWM*RG)
      ZTAU=(PGEOH(JL,IK)-PGEOH(JL,IKB))*ZFACT7
      ZFACT8=1.0_JPRB/(ZHEAT(JL)*ZTAU)
      ZMFUB(JL)= PCAPE(JL)*ZFACT8
    ELSE
      IF (ZDHPBL(JL) > 0.0_JPRB) THEN
        ZQUMQE=PQU(JL,IKB)+PLU(JL,IKB)-ZQENH(JL,IKB)
        ZDQMIN=0.01_JPRB*ZQENH(JL,IKB)
        IF (ZDQMIN < ZEPS) ZDQMIN=ZEPS
        ZDH=ZCONS3*(PTU(JL,IKB)-ZTENH(JL,IKB))+ZCONS4*ZQUMQE
        ZDQMIN=ZCONS1*1.0E5_JPRB*ZDQMIN
        IF (ZDH < ZDQMIN) ZDH=ZDQMIN
        ZDH=RG*ZDH
        ZFACT9=1.0_JPRB/ZDH
        ZMFUB(JL)=ZDHPBL(JL)*ZFACT9
!EPS: temporary solution
        IF(PTSPHY > 1800._JPRB) THEN
          ZMFMAX=3._JPRB*ZMFMAX
        ENDIF
      ELSE
        ZMFUB(JL)=ZMFMAX*0.1_JPRB
      ENDIF
!LOP Reduce cloud base mass flux for shallow convection
!LLL      ZMFUB(JL)=ZMFUB(JL)*0.3_JPRB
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
    ZDMFUP(JL,JK)= ZMFUB(JL) * ZDMFUP(JL,JK)
    PMFD(JL,JK)  = ZMFUB(JL) * PMFD(JL,JK)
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
 & LDRAIN1D, LDLAND,   PTSPHY,&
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
       IF (PMFD(JL,JK)+ZMFMAX+1.E-15_JPRB<0.0_JPRB) THEN
         ZFACT10=1.0_JPRB/PMFD(JL,JK)
         ZMFS(JL)=MIN(ZMFS(JL),-ZMFMAX*ZFACT10)
       ENDIF
    ENDIF
  ENDDO
ENDDO
ZDMFCOR(:)=0.0_JPRB
DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    IF ( ZMFS(JL)<1.0_JPRB .AND. JK>=IDTOP(JL)-1 ) THEN
      PMFD(JL,JK)=PMFD(JL,JK)*ZMFS(JL)
      ZMFDS(JL,JK)=ZMFDS(JL,JK)*ZMFS(JL)
      ZMFDQ(JL,JK)=ZMFDQ(JL,JK)*ZMFS(JL)
      PMFDDE_RATE(JL,JK)=PMFDDE_RATE(JL,JK)*ZMFS(JL)
      ZDMFCOR(JL)=ZDMFCOR(JL)-(1.0_JPRB-ZMFS(JL))*ZDMFDP(JL,JK)
      PMFLXR(JL,JK+1)=PMFLXR(JL,JK+1)+ZDMFCOR(JL)
      ZDMFDP(JL,JK)=ZDMFDP(JL,JK)*ZMFS(JL)
    ENDIF
  ENDDO
ENDDO

!----------------------------------------------------------------------

!*    8.          UPDATE TENDENCIES FOR T AND Q IN SUBROUTINE CUDTDQN2
!                 ----------------------------------------------------

IF ( RMFSOLTQ2 > 0.0_JPRB) THEN
! derive draught properties for implicit
  DO JK=KLEV,2,-1
    DO JL=KIDIA,KFDIA
      IF (LDCUM(JL)) THEN
        IF (JK > KCBOT(JL)) THEN
          IF (PMFU(JL,JK) > 1.E-15_JPRB) THEN
            ZMFA=1.0_JPRB/PMFU(JL,JK)
          ELSE
            ZMFA=1.E+15_JPRB
          ENDIF
          PQU(JL,JK)=ZQENH(JL,JK)+ZMFUQ(JL,JK)*ZMFA
          PTU(JL,JK)=ZTENH(JL,JK)+ZMFUS(JL,JK)*ZMFA*ZRCPD
          ZMFUS(JL,JK)=PMFU(JL,JK)*(RCPD*PTU(JL,JK)+PGEOH(JL,JK))
          ZMFUQ(JL,JK)=PMFU(JL,JK)*PQU(JL,JK)
          IF (LLDDRAF(JL)) THEN
            IF (PMFD(JL,JK) < -1.E-15_JPRB) THEN
              ZMFA=1.0_JPRB/PMFD(JL,JK)
            ELSE
              ZMFA=-1.E+15_JPRB
            ENDIF
            ZQD(JL,JK)=ZQENH(JL,JK)+ZMFDQ(JL,JK)*ZMFA
            ZTD(JL,JK)=ZTENH(JL,JK)+ZMFDS(JL,JK)*ZMFA*ZRCPD
            ZMFDQ(JL,JK)=PMFD(JL,JK)*ZQD(JL,JK)
            ZMFDS(JL,JK)=PMFD(JL,JK)*(RCPD*ZTD(JL,JK)+PGEOH(JL,JK))
          ENDIF
        ELSEIF (JK <= KCBOT(JL).AND.JK >= KCTOP(JL)) THEN
          ZMFUS(JL,JK)=PMFU(JL,JK)*(RCPD*PTU(JL,JK)+PGEOH(JL,JK))
          ZMFUQ(JL,JK)=PMFU(JL,JK)*PQU(JL,JK)
          ZMFDS(JL,JK)=PMFD(JL,JK)*(RCPD*ZTD(JL,JK)+PGEOH(JL,JK))
          ZMFDQ(JL,JK)=PMFD(JL,JK)*ZQD(JL,JK)
        ENDIF
      ENDIF
    ENDDO
  ENDDO
ENDIF

CALL CUDTDQN2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & ITOPM2,   KCTOP,    IDTOP,&
 & LDRAIN1D, LDCUM,    LLDDRAF,  PTSPHY,&
 & PAPH,     PGEOH,    PGEO,&
 & PTEN,     ZTENH,    PQEN,     ZQENH,    PQSEN,&
 & ZLGLAC,   PLUDE,    PMFU,     PMFD,&
 & ZMFUS,    ZMFDS,    ZMFUQ,    ZMFDQ,&
 & ZMFUL,    ZDMFUP,   ZDMFDP,   ZDPMEL,&
 & PTENT,    PTENQ,    PENTH )  

!----------------------------------------------------------------------

!*    9.0          COMPUTE MOMENTUM IN UPDRAUGHT AND DOWNDRAUGHT
!                  ---------------------------------------------

IF(LMFDUDV2) THEN

! Updraught and downdraught wind computations
!--------------------------------------------

  DO JK=KLEV-1,2,-1
    IK=JK+1
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        IF(JK==KCBOT(JL).AND.KTYPE(JL)<3) THEN
           IKB=ISTUP(JL)
           ZUU(JL,JK)=PUEN(JL,IKB-1)
           ZVU(JL,JK)=PVEN(JL,IKB-1)
        ELSEIF(JK==KCBOT(JL).AND.KTYPE(JL)==3) THEN
           ZUU(JL,JK)=PUEN(JL,JK-1)
           ZVU(JL,JK)=PVEN(JL,JK-1)
        ENDIF
        IF(JK<KCBOT(JL).AND.JK>=KCTOP(JL)) THEN
          ZUU(JL,JK)=ZUU(JL,IK)*(1.0_JPRB-ZERATEU(JL,JK))+PUEN(JL,JK)*ZERATEU(JL,JK)
          ZVU(JL,JK)=ZVU(JL,IK)*(1.0_JPRB-ZERATEU(JL,JK))+PVEN(JL,JK)*ZERATEU(JL,JK)
        ENDIF
      ENDIF
    ENDDO
  ENDDO
  DO JK=3,KLEV
    IK=JK-1
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL) .AND. LLDDRAF(JL)) THEN
        IF(JK==IDTOP(JL)) THEN
          ZUD(JL,JK)=0.5_JPRB*(ZUU(JL,JK)+PUEN(JL,IK))
          ZVD(JL,JK)=0.5_JPRB*(ZVU(JL,JK)+PVEN(JL,IK))
        ELSEIF(JK>IDTOP(JL)) THEN
          ZUD(JL,JK)=ZUD(JL,IK)*(1.0_JPRB-ZERATED(JL,JK))+PUEN(JL,IK)*ZERATED(JL,JK)
          ZVD(JL,JK)=ZVD(JL,IK)*(1.0_JPRB-ZERATED(JL,JK))+PVEN(JL,IK)*ZERATED(JL,JK)
        ENDIF
      ENDIF
    ENDDO
  ENDDO

!*    9.1        UPDATE TENDENCIES FOR U AND V IN SUBROUTINE CUDUDV2
!                ---------------------------------------------------

! Rescale mass fluxes for stability in momentum
!----------------------------------------------

  DO JL=KIDIA,KFDIA
    ZMFS(JL)=1.0_JPRB
  ENDDO

  IF (RMFSOLUV2 <= 1.0_JPRB) THEN
    DO JK=2,KLEV
      DO JL=KIDIA,KFDIA
        IF (LDCUM(JL) .AND. JK >= KCTOP(JL)-1) THEN
          ZMFMAX=(PAPH(JL,JK)-PAPH(JL,JK-1))*ZCONS
          IF (PMFU(JL,JK) > ZMFMAX .AND. JK >= KCTOP(JL)) THEN
            ZFACT10=1.0_JPRB/PMFU(JL,JK)
            ZMFS(JL)=MIN(ZMFS(JL),ZMFMAX*ZFACT10) 
          ENDIF 
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZMFUUS(JL,JK)=PMFU(JL,JK)
      ZMFDUS(JL,JK)=PMFD(JL,JK)
      IF (LDCUM(JL) .AND. JK >= KCTOP(JL)-1) THEN
        ZMFUUS(JL,JK)=PMFU(JL,JK)*ZMFS(JL)
        ZMFDUS(JL,JK)=PMFD(JL,JK)*ZMFS(JL)
      ENDIF
    ENDDO
  ENDDO

! Recompute draught properties below for implicit
! based on linear flux profiles

  IF (RMFSOLUV2 > 0.0_JPRB) THEN

    DO JL=KIDIA,KFDIA
      IF (LDCUM(JL)) THEN
        JK=KCBOT(JL)
        IK=JK-1
        ZMFUUB(JL)=ZMFUUS(JL,JK)*(ZUU(JL,JK)-PUEN(JL,IK))
        ZMFUVB(JL)=ZMFUUS(JL,JK)*(ZVU(JL,JK)-PVEN(JL,IK))
      ENDIF
    ENDDO

    DO JK=2,KLEV
      IK=JK-1
      DO JL=KIDIA,KFDIA
        IF (LDCUM(JL) .AND. JK > KCBOT(JL)) THEN
          IKB=KCBOT(JL)
          ZFACT12=1.0_JPRB/(PAPH(JL,KLEV+1)-PAPH(JL,IKB))
          ZDZ=(PAPH(JL,KLEV+1)-PAPH(JL,JK))*ZFACT12
          IF (KTYPE(JL) == 3) THEN
            ZDZ=ZDZ*ZDZ
          ENDIF
          IF (ZMFUUS(JL,JK) > RMFCMIN2) THEN
            ZMFA=1.0_JPRB/ZMFUUS(JL,JK)
          ELSE
            ZMFA=ZRMFCMIN
          ENDIF
          ZUU(JL,JK)=PUEN(JL,IK)+ZMFUUB(JL)*ZDZ*ZMFA
          ZVU(JL,JK)=PVEN(JL,IK)+ZMFUVB(JL)*ZDZ*ZMFA

          ZMFDUS(JL,JK)=ZMFDUS(JL,IKB)*ZDZ
          ZUD(JL,JK)=PUEN(JL,IK)+ZUD(JL,IKB)-PUEN(JL,IKB-1)
          ZVD(JL,JK)=PVEN(JL,IK)+ZVD(JL,IKB)-PVEN(JL,IKB-1)
        ENDIF
! Add UV perturb to correct wind bias
        IF (LDCUM(JL) .AND. JK >= KCTOP(JL)) THEN
          ZUU(JL,JK)=ZUU(JL,JK)-RUVPER2*SIGN(1.0_JPRB,ZUU(JL,JK))
          ZVU(JL,JK)=ZVU(JL,JK)-RUVPER2*SIGN(1.0_JPRB,ZVU(JL,JK))
        ENDIF
      ENDDO
    ENDDO

  ENDIF

!-------------------------------------------------------------------

  CALL CUDUDV2 &
   & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
   &   ITOPM2,   KTYPE,    KCBOT,    KCTOP,    LDCUM,    PTSPHY,&
   &   PAPH,     PUEN,     PVEN,     ZMFUUS,   ZMFDUS,&
   &   ZUU,      ZUD,      ZVU,      ZVD,&
   &   PTENU,    PTENV     )  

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

  IF (RMFSOLCT2 <= 0.5_JPRB) THEN
    DO JK=2,KLEV
      DO JL=KIDIA,KFDIA
        IF (LLDCUM(JL) .AND. JK >= KCTOP(JL)) THEN
          ZMFMAX=(PAPH(JL,JK)-PAPH(JL,JK-1))*0.8_JPRB*ZCONS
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
