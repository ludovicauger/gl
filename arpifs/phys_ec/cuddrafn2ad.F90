SUBROUTINE CUDDRAFN2AD &
 & (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KCBOT,    KCTOP,    LDLAND,   LDCUM,&
 & PTENH5,   PQENH5,   PUEN5,    PVEN5,&
 & PTEN5,    PQSEN5,   PGEO5,&
 & PGEOH5,   PAPH5,    PTU5,     PQU5,     PLU5,&
 & PUU5,     PVU5,     PRFL5,&
 & PTD5,     PQD5,     PUD5,     PVD5,     PMFU5,&
 & PMFD5,    PMFDS5,   PMFDQ5,   PDMFDP5,&
 & KDTOP,    LDDRAF,&
 & PMFDDE_RATE5,&
 & PTENH,    PQENH,    PUEN,     PVEN,&
 & PTEN,     PQSEN,    PGEO,&
 & PGEOH,    PAPH,     PTU,      PQU,      PLU,&
 & PUU,      PVU,      PRFL,&
 & PTD,      PQD,      PUD,      PVD,      PMFU,&
 & PMFD,     PMFDS,    PMFDQ,    PDMFDP,&
 & PMFDDE_RATE )  

!          THIS ROUTINE CALCULATES LEVEL OF FREE SINKING FOR
!          CUMULUS DOWNDRAFTS, PROFILES OF T,Q,U AND V VALUES,
!          AND PROFILE OF Md(Z)/Md(LFS).
!          (ADJOINT VERSION)

!          P.LOPEZ      E.C.M.W.F.   August 2002 
!          Inspired from Tietdke's original scheme (1989/1993).

!          PURPOSE.
!          --------
!          TO PRODUCE CUMULUS DOWNDRAFTS FOR THE
!          SIMPLIFIED MASSFLUX CUMULUS PARAMETERIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTRNAD*.
!          INPUT ARE ENVIRONMENTAL VALUES OF T,Q,U,V,P,PHI
!          AND UPDRAFT VALUES T,Q,U AND V AND ALSO
!          CLOUD BASE MASSFLUX AND CU-PRECIPITATION RATE.
!          IT RETURNS T,Q,U AND V VALUES AND MASSFLUX AT LFS.

!          METHOD.

!          CHECK FOR NEGATIVE BUOYANCY OF AIR OF EQUAL PARTS OF
!          MOIST ENVIRONMENTAL AIR AND CLOUD AIR.

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KCBOT*        CLOUD BASE LEVEL
!    *KCTOP*        CLOUD TOP LEVEL

!    INPUT PARAMETERS (LOGICAL):

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS

!    INPUT PARAMETERS (REAL):

!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS        (Trajectory)
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS     (Trajectory)
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)     (Trajectory)
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)     (Trajectory)
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)    (Trajectory)
!    *PQSEN5*       ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)  (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                 (Trajectory)
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                  (Trajectory)
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS          (Trajectory)
!    *PTU5*         TEMPERATURE IN UPDRAFTS                      (Trajectory)
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS                   (Trajectory)
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS             (Trajectory)
!    *PUU5*         U-VELOCITY IN UPDRAFTS                       (Trajectory)
!    *PVU5*         V-VELOCITY IN UPDRAFTS                       (Trajectory)
!    *PMFU5*        MASSFLUX IN UPDRAFTS                         (Trajectory)

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS          K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS     KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)      M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)      M/S
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)   KG/KG
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA
!    *PTU*          TEMPERATURE IN UPDRAFTS                        K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                   KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS             KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                        M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                        M/S
!    *PMFU*         MASSFLUX IN UPDRAFTS                         KG/(M2*S)

!    UPDATED PARAMETERS (REAL):

!    *PRFL5*        PRECIPITATION RATE                           (Trajectory)

!    *PRFL*         PRECIPITATION RATE                           KG/(M2*S)

!    OUTPUT PARAMETERS (REAL):

!    *PTD5*         TEMPERATURE IN DOWNDRAFTS                    (Trajectory)
!    *PQD5*         SPEC. HUMIDITY IN DOWNDRAFTS                 (Trajectory)
!    *PUD5*         U-VELOCITY IN DOWNDRAFTS                     (Trajectory)
!    *PVD5*         V-VELOCITY IN DOWNDRAFTS                     (Trajectory)
!    *PMFD5*        MASSFLUX IN DOWNDRAFTS                       (Trajectory)
!    *PMFDS5*       FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS      (Trajectory)
!    *PMFDQ5*       FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS         (Trajectory)
!    *PDMFDP5*      FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS     (Trajectory)
!    *PMFDDE_RATE5* DOWNDRAFT DETRAINMENT RATE                   (Trajectory)

!    *PTD*          TEMPERATURE IN DOWNDRAFTS                      K
!    *PQD*          SPEC. HUMIDITY IN DOWNDRAFTS                 KG/KG
!    *PUD*          U-VELOCITY IN DOWNDRAFTS                      M/S
!    *PVD*          V-VELOCITY IN DOWNDRAFTS                      M/S
!    *PMFD*         MASSFLUX IN DOWNDRAFTS                       KG/(M2*S)
!    *PMFDS*        FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS       J/(M2*S)
!    *PMFDQ*        FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS         KG/(M2*S)
!    *PDMFDP*       FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS     KG/(M2*S)
!    *PMFDDE_RATE*  DOWNDRAFT DETRAINMENT RATE                   KG/(M2*S)

!    OUTPUT PARAMETERS (INTEGER):

!    *KDTOP*        TOP LEVEL OF DOWNDRAFTS

!    OUTPUT PARAMETERS (LOGICAL):

!    *LDDRAF*       .TRUE. IF DOWNDRAFTS EXIST

!          EXTERNALS
!          ---------
!          *CUADJTQSAD* FOR CALCULATING WET BULB T AND Q AT LFS

!          MODIFICATIONS
!          -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RCPD     ,RETV     ,RLVTT    ,RLSTT    ,RTT  ,&
 & RG  
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOECUMF2 , ONLY : RMFDEPS2  ,LMFDD2    ,LMFDUDV2
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1
USE YOMCUMFS , ONLY : LREGCV

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCBOT(KLON) ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCTOP(KLON) ! Argument NOT used
LOGICAL                          :: LDLAND(KLON) ! Argument NOT used
LOGICAL                          :: LDCUM(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENH5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQENH5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQU5(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PLU5(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRFL5(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFDS5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFDQ5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDMFDP5(KLON,KLEV) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KDTOP(KLON) 
LOGICAL           ,INTENT(OUT)   :: LDDRAF(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFDDE_RATE5(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQSEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQU(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PLU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRFL(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFDS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFDQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDMFDP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFDDE_RATE(KLON,KLEV)

! local arrays 
INTEGER(KIND=JPIM) ::        IKHSMIN(KLON)
REAL(KIND=JPRB) :: ZTENWB5(KLON,KLEV),     ZQENWB5(KLON,KLEV),&
 & ZTENWB15(KLON,KLEV),    ZQENWB15(KLON,KLEV),&
 & ZCOND15(KLON,KLEV),     ZPH5(KLON),&
 & ZHSMIN5(KLON),          ZSDH5(KLON,KLEV),&
 & ZSENH5(KLON,KLEV),      ZBUO15(KLON,KLEV),&
 & ZFOEEWI5(KLON,KLEV),    ZFOEEWL5(KLON,KLEV),&
 & ZHSK5(KLON,KLEV),       ZOEALFA5(KLON,KLEV),&
 & ZOELHM5(KLON,KLEV),     ZQTEST5(KLON,KLEV),&
 & ZTTEST5(KLON,KLEV),     ZTARG5(KLON,KLEV),&
 & ZENT5(KLON,KLEV),       ZDET5(KLON,KLEV),&
 & ZQF5(KLON,KLEV),        ZSF5(KLON,KLEV),&
 & ZRAIN5(KLON,KLEV),      ZMIXUV5(KLON,KLEV),&
 & ZDMIX25(KLON,KLEV),&
 & ZDMIX35(KLON,KLEV),     ZDZ5(KLON,KLEV),&
 & ZRFL15(KLON,KLEV),      ZMFD25(KLON,KLEV),     &
 & ZTD15(KLON,KLEV),       ZQD15(KLON,KLEV),&
 & ZMFD15(KLON,KLEV),      ZHSMIN15(KLON,KLEV),&  
 & ZSDH15(KLON,KLEV),      ZQD155(KLON,KLEV), &
 & ZDMFDE5(KLON,KLEV)  

REAL(KIND=JPRB) :: ZTENWB(KLON,KLEV),      ZQENWB(KLON,KLEV),&
 & ZCOND(KLON),            ZPH(KLON),&
 & ZHSMIN(KLON),           ZSDH(KLON,KLEV),&
 & ZSENH(KLON,KLEV),&
 & ZDZ(KLON),              ZDMFDE(KLON,KLEV)

LOGICAL ::  LLO2(KLON), LLO21(KLON,KLEV), LLO22(KLON,KLEV)

INTEGER(KIND=JPIM) :: ICALL, IK, IKE, IS, JK, JL

INTEGER(KIND=JPIM) :: IS1(KLEV), IS2(KLEV)

REAL(KIND=JPRB) :: ZBUO, ZFOEEWI, ZFOEEWL, ZHSK, ZMFTOP, ZOEALFA,&
 & ZOELHM, ZQTEST, ZTARG, ZTTEST, ZFACT1, ZFACT2,&
 & ZCUV, ZEPS, ZENT, ZDET, ZCD, ZQF, ZSF, ZRAIN, ZMIXUV  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cuadjtqs.intfb.h"
#include "cuadjtqsad.intfb.h"

#include "fcttre.h"
#include "fcttread.h"
!----------------------------------------------------------------------

!     0.           INITIALIZATION OF CONSTANTS AND ARRAYS
!                  --------------------------------------

IF (LHOOK) CALL DR_HOOK('CUDDRAFN2AD',0,ZHOOK_HANDLE)
ZCUV=1.0_JPRB
ZCD=0.3_JPRB

ZSDH5(:,:)=0.0_JPRB

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZSENH5(JL,JK) = RCPD*PTENH5(JL,JK)+PGEOH5(JL,JK)
  ENDDO
ENDDO

! Dummy arrays for storage of trajectory

ZSDH15(:,:)=0.0_JPRB
ZMFD15(:,:)=0.0_JPRB
ZMFD25(:,:)=0.0_JPRB
ZTENWB15(:,:)=PTD5(:,:)
ZQENWB15(:,:)=PQD5(:,:)
ZTD15(:,:)=PTD5(:,:)
ZQD15(:,:)=PQD5(:,:)
ZQD155(:,:)=PQD5(:,:)
ZHSMIN15(:,:)=1.E8_JPRB
ZDMFDE5(:,:)=0.0_JPRB
DO JK=1,KLEV
  ZRFL15(:,JK)=PRFL5(:)
ENDDO

!     1.           SET DEFAULT VALUES FOR DOWNDRAFTS
!                  ---------------------------------

DO JL=KIDIA,KFDIA
  LDDRAF(JL)=.FALSE.
  KDTOP(JL)=KLEV+1
  IKHSMIN(JL)=KLEV+1
  ZHSMIN5(JL)=1.E8_JPRB
ENDDO

IF(LMFDD2) THEN

!----------------------------------------------------------------------

!     2.           DETERMINE LEVEL OF FREE SINKING:
!                  DOWNDRAFTS SHALL START AT MODEL LEVEL OF MINIMUM
!                  OF SATURATION MOIST STATIC ENERGY OR BELOW
!                  RESPECTIVELY

!                  FOR EVERY POINT AND PROCEED AS FOLLOWS:

!                    (1) DETERMINE LEVEL OF MINIMUM OF HS
!                    (2) DETERMINE WET BULB ENVIRONMENTAL T AND Q
!                    (3) DO MIXING WITH CUMULUS CLOUD AIR
!                    (4) CHECK FOR NEGATIVE BUOYANCY
!                    (5) IF BUOYANCY>0 REPEAT (2) TO (4) FOR NEXT
!                        LEVEL BELOW

!                  THE ASSUMPTION IS THAT AIR OF DOWNDRAFTS IS MIXTURE
!                  OF 50% CLOUD AIR + 50% ENVIRONMENTAL AIR AT WET BULB
!                  TEMPERATURE (I.E. WHICH BECAME SATURATED DUE TO
!                  EVAPORATION OF RAIN AND CLOUD WATER)
!                  ----------------------------------------------------

  DO JK=3,KLEV-2
    IF (LPHYLIN) THEN
      DO JL=KIDIA,KFDIA
        ZTARG5(JL,JK)=PTEN5(JL,JK)
        ZOEALFA5(JL,JK)=0.5_JPRB*(TANH(RLPAL1*(ZTARG5(JL,JK)-RLPTRC))+1.0_JPRB)
        ZFOEEWL5(JL,JK)=R2ES*EXP(R3LES*(ZTARG5(JL,JK)-RTT) &
         & /(ZTARG5(JL,JK)-R4LES))  
        ZFOEEWI5(JL,JK)=R2ES*EXP(R3IES*(ZTARG5(JL,JK)-RTT) &
         & /(ZTARG5(JL,JK)-R4IES))  
        ZOELHM5(JL,JK)=ZOEALFA5(JL,JK)*ZFOEEWL5(JL,JK) &
         & +(1.0_JPRB-ZOEALFA5(JL,JK))*ZFOEEWI5(JL,JK)  
        ZHSK5(JL,JK)=RCPD*PTEN5(JL,JK)+PGEO5(JL,JK) &
         & +ZOELHM5(JL,JK)*PQSEN5(JL,JK)  
        ZHSMIN15(JL,JK)=ZHSMIN5(JL)
        IF(ZHSK5(JL,JK) < ZHSMIN5(JL)) THEN
          ZHSMIN5(JL)=ZHSK5(JL,JK)
          IKHSMIN(JL)=JK
        ENDIF
      ENDDO
    ELSE
      DO JL=KIDIA,KFDIA
        ZHSK5(JL,JK)=RCPD*PTEN5(JL,JK)+PGEO5(JL,JK) &
         & +FOELHMCU(PTEN5(JL,JK))*PQSEN5(JL,JK)  
        ZHSMIN15(JL,JK)=ZHSMIN5(JL)
        IF(ZHSK5(JL,JK) < ZHSMIN5(JL)) THEN
          ZHSMIN5(JL)=ZHSK5(JL,JK)
          IKHSMIN(JL)=JK
        ENDIF
      ENDDO
    ENDIF
  ENDDO

  IKE=KLEV-3
  DO JK=3,IKE

!     2.1          CALCULATE WET-BULB TEMPERATURE AND MOISTURE
!                  FOR ENVIRONMENTAL AIR IN *CUADJTQ*
!                  -------------------------------------------

    IS=0
    DO JL=KIDIA,KFDIA
      ZTENWB5(JL,JK)=PTENH5(JL,JK)
      ZQENWB5(JL,JK)=PQENH5(JL,JK)
      ZPH5(JL)=PAPH5(JL,JK)
      LLO2(JL)=LDCUM(JL).AND.PRFL5(JL) > 0.0_JPRB.AND..NOT.LDDRAF(JL).AND.&
       & (JK < KCBOT(JL).AND.JK > KCTOP(JL)).AND.&
       & JK >= IKHSMIN(JL)  
      LLO21(JL,JK)=LLO2(JL)
      IF(LLO2(JL))THEN
        IS=IS+1
      ENDIF
    ENDDO
    IS1(JK)=IS
    IF(IS == 0) CYCLE

    ZTENWB15(:,JK)=ZTENWB5(:,JK)
    ZQENWB15(:,JK)=ZQENWB5(:,JK)

    IK=JK
    ICALL=2
    CALL CUADJTQS &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IK,&
     & ZPH5,     ZTENWB5,  ZQENWB5,&
     & LLO2,     ICALL)  

!     2.2          DO MIXING OF CUMULUS AND ENVIRONMENTAL AIR
!                  AND CHECK FOR NEGATIVE BUOYANCY.
!                  THEN SET VALUES FOR DOWNDRAFT AT LFS.
!                  ----------------------------------------

!DIR$ IVDEP
!OCL NOVREC
    DO JL=KIDIA,KFDIA
      IF(LLO2(JL)) THEN
        ZTTEST5(JL,JK)=0.5_JPRB*(PTU5(JL,JK)+ZTENWB5(JL,JK))
        ZQTEST5(JL,JK)=0.5_JPRB*(PQU5(JL,JK)+ZQENWB5(JL,JK))
        ZBUO15(JL,JK)= ZTTEST5(JL,JK)*(1.0_JPRB+RETV*ZQTEST5(JL,JK)) &
         & - PTENH5(JL,JK)*(1.0_JPRB+RETV*PQENH5(JL,JK))  
        ZCOND15(JL,JK)=PQENH5(JL,JK)-ZQENWB5(JL,JK)
        ZMFTOP=-RMFDEPS2
        ZRFL15(JL,JK)=PRFL5(JL)
        IF(ZBUO15(JL,JK) < 0.0_JPRB.AND. &
           & PRFL5(JL) > 10._JPRB*ZMFTOP*ZCOND15(JL,JK)) THEN  
          KDTOP(JL)=JK
          LDDRAF(JL)=.TRUE.
          PTD5(JL,JK)=ZTTEST5(JL,JK)
          PQD5(JL,JK)=ZQTEST5(JL,JK)
          ZSDH5(JL,JK)=RCPD*PTD5(JL,JK)+PGEOH5(JL,JK)
          PMFD5(JL,JK)=ZMFTOP
          PMFDS5(JL,JK)=PMFD5(JL,JK)*ZSDH5(JL,JK)
          PMFDQ5(JL,JK)=PMFD5(JL,JK)*PQD5(JL,JK)
          PDMFDP5(JL,JK-1)=-0.5_JPRB*PMFD5(JL,JK)*ZCOND15(JL,JK)
          PRFL5(JL)=PRFL5(JL)+PDMFDP5(JL,JK-1)
          ZDMFDE5(JL,JK)=ZMFTOP/(PAPH5(JL,KLEV+1)-PAPH5(JL,JK))  
        ENDIF
      ENDIF
    ENDDO
    IF(LMFDUDV2) THEN
      ZMFD25(:,:)=PMFD5(:,:)
      DO JL=KIDIA,KFDIA
        IF(PMFD5(JL,JK) < 0.0_JPRB) THEN
          PUD5(JL,JK)=0.5_JPRB*(PUU5(JL,JK)+PUEN5(JL,JK-1))
          PVD5(JL,JK)=0.5_JPRB*(PVU5(JL,JK)+PVEN5(JL,JK-1))
        ENDIF
      ENDDO
    ENDIF

  ENDDO

!   ** COMPUTE VERTICAL PROFILES OF DOWNDRAFT CHARACTERISTICS
!   ** WITH INCLUSION OF ENTRAINMENT 
!   ** COMPUTE VERTICAL PROFILE OF Md(z)/Md(LSF) 
!   ** WITH INCLUSION OF ENTRAINMENT AND DETRAINMENT

  DO JK=3,KLEV

    IS=0 
    DO JL=KIDIA,KFDIA
      LLO2(JL)=LDDRAF(JL).AND.PMFD5(JL,JK-1) < 0.0_JPRB
      LLO22(JL,JK)=LLO2(JL)
      IF(LLO2(JL)) THEN
        IS=IS+1
      ENDIF
    ENDDO
    IS2(JK)=IS
    IF(IS == 0) CYCLE

    DO JL=KIDIA,KFDIA
      IF (LLO2(JL)) THEN
        ZDZ5(JL,JK) = (PGEOH5(JL,JK-1) - PGEOH5(JL,JK))/RG
        ZEPS = 2.E-04_JPRB
        ZENT5(JL,JK)= 0.5_JPRB*ZDZ5(JL,JK)*ZEPS
        ZDET5(JL,JK)= 0.5_JPRB*ZDZ5(JL,JK)*(1.E-04_JPRB &
         & + ZCD*RG/(PGEO5(JL,JK-1)-PGEOH5(JL,KLEV+1)))  
        ZDMIX35(JL,JK) = 1.0_JPRB/(1.0_JPRB+ZENT5(JL,JK))

! Downdraft temperature and specific humidity
        ZQF5(JL,JK)= (PQENH5(JL,JK-1)+ PQENH5(JL,JK))*0.5_JPRB
        ZSF5(JL,JK)= (ZSENH5(JL,JK-1)+ ZSENH5(JL,JK))*0.5_JPRB

        PQD5(JL,JK)= (PQD5(JL,JK-1)*(1.0_JPRB-ZENT5(JL,JK))&
         & + ZQF5(JL,JK)*2.0_JPRB*ZENT5(JL,JK))*ZDMIX35(JL,JK)  

        ZSDH5(JL,JK)= (ZSDH5(JL,JK-1)*(1.0_JPRB-ZENT5(JL,JK))&
         & + ZSF5(JL,JK)*2.0_JPRB*ZENT5(JL,JK))*ZDMIX35(JL,JK)  

        ZCOND15(JL,JK)= PQD5(JL,JK)
        PTD5(JL,JK) = (ZSDH5(JL,JK)-PGEOH5(JL,JK))/RCPD
        ZPH5(JL) = PAPH5(JL,JK)

! Downdraft momentum
        IF(LMFDUDV2) THEN
          ZMIXUV5(JL,JK)=ZCUV*ZENT5(JL,JK)
          ZDMIX25(JL,JK)=1.0_JPRB/(1.0_JPRB+ZMIXUV5(JL,JK))
         
          PUD5(JL,JK)= (PUD5(JL,JK-1)*(1.0_JPRB-ZMIXUV5(JL,JK)) &
           & + PUEN5(JL,JK-1)*2.0_JPRB*ZMIXUV5(JL,JK)) &
           & * ZDMIX25(JL,JK)  
          PVD5(JL,JK)= (PVD5(JL,JK-1)*(1.0_JPRB-ZMIXUV5(JL,JK)) &
           & + PVEN5(JL,JK-1)*2.0_JPRB*ZMIXUV5(JL,JK)) &
           & * ZDMIX25(JL,JK)  
        ENDIF

! Downdraft mass-flux
        PMFD5(JL,JK)=PMFD5(JL,JK-1)-ZDMFDE5(JL,JK)*(PAPH5(JL,JK)-PAPH5(JL,JK-1))
 
        PMFDDE_RATE5(JL,JK)= -ZDMFDE5(JL,JK)*(PAPH5(JL,JK)-PAPH5(JL,JK-1))
      ENDIF
    ENDDO

    ZTD15(:,JK)=PTD5(:,JK)
    ZQD15(:,JK)=PQD5(:,JK)
    ZQD155(:,JK)=PQD5(:,JK)
    ZSDH15(:,JK)=ZSDH5(:,JK)

    IK=JK
    ICALL=2
 
    CALL CUADJTQS &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IK,&
     & ZPH5,     PTD5,     PQD5,&
     & LLO2,   ICALL)  

    DO JL=KIDIA,KFDIA
      IF(LLO2(JL)) THEN
        ZSDH5(JL,JK)=RCPD*PTD5(JL,JK)+PGEOH5(JL,JK)
        ZCOND15(JL,JK)=ZCOND15(JL,JK)-PQD5(JL,JK)
        ZBUO15(JL,JK)=PTD5(JL,JK)*(1.0_JPRB+RETV  *PQD5(JL,JK)) &
         & -PTENH5(JL,JK)*(1.0_JPRB+RETV  *PQENH5(JL,JK))  
        ZRFL15(JL,JK)=PRFL5(JL)
        IF(PRFL5(JL) > 0.0_JPRB.AND.PMFU5(JL,JK) > 0.0_JPRB) THEN
          ZRAIN5(JL,JK)= PRFL5(JL)/PMFU5(JL,JK)
          ZBUO15(JL,JK)=ZBUO15(JL,JK)-PTD5(JL,JK)*ZRAIN5(JL,JK)
        ENDIF
        ZMFD15(JL,JK)=PMFD5(JL,JK)
        IF(ZBUO15(JL,JK) >= 0.0_JPRB.OR. &
           & PRFL5(JL) <= (PMFD5(JL,JK)*ZCOND15(JL,JK)).OR.&
           & PMFD5(JL,JK) > 0.0_JPRB) THEN  
          PMFD5(JL,JK)=0.0_JPRB
        ENDIF
        PMFDS5(JL,JK)=(RCPD*PTD5(JL,JK)+PGEOH5(JL,JK))*PMFD5(JL,JK)
        PMFDQ5(JL,JK)=PQD5(JL,JK)*PMFD5(JL,JK)
        PDMFDP5(JL,JK-1)=-ZCOND15(JL,JK)*PMFD5(JL,JK)
        PRFL5(JL)=PRFL5(JL)+PDMFDP5(JL,JK-1)
      ENDIF
    ENDDO

  ENDDO
  
ENDIF

!     -----------------------------------------------------------
!     -----------------------------------------------------------

!     *****               ADJOINT CALCULATIONS             ******

!     -----------------------------------------------------------
!     -----------------------------------------------------------

!*         0.     INITIALIZATIONS
!                 ---------------

ZSDH(:,:)=0.0_JPRB
ZQENWB(:,:)=0.0_JPRB
ZTENWB(:,:)=0.0_JPRB
ZSENH(:,:)=0.0_JPRB
ZDMFDE(:,:)=0.0_JPRB

IF(LMFDD2) THEN

!   ** COMPUTE VERTICAL PROFILES OF DOWNDRAFT CHARACTERISTICS
!   ** WITH INCLUSION OF ENTRAINMENT
!   ** COMPUTE VERTICAL PROFILE OF Md(z)/Md(LSF)
!   ** WITH INCLUSION OF ENTRAINMENT AND DETRAINMENT

  DO JK=KLEV,3,-1

    IF (IS2(JK) > 0) THEN 

      ZCOND(:)=0.0_JPRB
      ZPH(:)=0.0_JPRB

      DO JL=KIDIA,KFDIA
        IF(LLO22(JL,JK)) THEN

          ZBUO=0.0_JPRB
          ZRAIN=0.0_JPRB

          PDMFDP(JL,JK-1)=PDMFDP(JL,JK-1)+PRFL(JL)

          PMFD(JL,JK)=PMFD(JL,JK)-PDMFDP(JL,JK-1)*ZCOND15(JL,JK)
          ZCOND(JL)  =ZCOND(JL)  -PDMFDP(JL,JK-1)*PMFD5(JL,JK)
          PDMFDP(JL,JK-1)=0.0_JPRB

          PMFD(JL,JK)=PMFD(JL,JK)+PMFDQ(JL,JK)*PQD5(JL,JK)
          PQD(JL,JK) =PQD(JL,JK) +PMFDQ(JL,JK)*PMFD5(JL,JK)
          PMFDQ(JL,JK)=0.0_JPRB

          PTD(JL,JK)  =PTD(JL,JK)  +PMFDS(JL,JK)*RCPD*PMFD5(JL,JK)
          PGEOH(JL,JK)=PGEOH(JL,JK)+PMFDS(JL,JK)*PMFD5(JL,JK)
          PMFD(JL,JK) =PMFD(JL,JK) +PMFDS(JL,JK) &
           & *(RCPD*PTD5(JL,JK)+PGEOH5(JL,JK))  
          PMFDS(JL,JK)=0.0_JPRB

          IF(ZBUO15(JL,JK) >= 0.0_JPRB.OR. &
             & ZRFL15(JL,JK) <= (ZMFD15(JL,JK)*ZCOND15(JL,JK)).OR.&
             & ZMFD15(JL,JK) > 0.0_JPRB) THEN  
            PMFD(JL,JK)=0.0_JPRB
          ENDIF

          IF(ZRFL15(JL,JK) > 0.0_JPRB.AND.PMFU5(JL,JK) > 0.0_JPRB) THEN
            ZRAIN=ZRAIN-ZBUO*PTD5(JL,JK)
            PTD(JL,JK)=PTD(JL,JK)-ZBUO*ZRAIN5(JL,JK)

            PRFL(JL)=PRFL(JL)+ZRAIN/PMFU5(JL,JK)
            PMFU(JL,JK)=PMFU(JL,JK)-ZRAIN*ZRFL15(JL,JK) &
             & /(PMFU5(JL,JK)**2)  
            ZRAIN=0.0_JPRB
          ENDIF 

!  Reduce buoyancy perturbation if required
          IF (LREGCV) THEN
            ZBUO= ZBUO*0.35_JPRB
          ENDIF

          PTD(JL,JK)=PTD(JL,JK)+ZBUO*(1.0_JPRB+RETV*PQD5(JL,JK))
          PQD(JL,JK)=PQD(JL,JK)+ZBUO*PTD5(JL,JK)*RETV
          PTENH(JL,JK)=PTENH(JL,JK)-ZBUO*(1.0_JPRB+RETV*PQENH5(JL,JK))
          PQENH(JL,JK)=PQENH(JL,JK)-ZBUO*PTENH5(JL,JK)*RETV
          ZBUO=0.0_JPRB

          PQD(JL,JK)=PQD(JL,JK)-ZCOND(JL)

          PTD(JL,JK)=PTD(JL,JK)+ZSDH(JL,JK)*RCPD
          PGEOH(JL,JK)=PGEOH(JL,JK)+ZSDH(JL,JK)
          ZSDH(JL,JK)=0.0_JPRB

        ENDIF
      ENDDO

      LLO2(:)=LLO22(:,JK)
      ZPH5(:)=PAPH5(:,JK)

      IK=JK
      ICALL=2

      CALL CUADJTQSAD &
       & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
       & IK,&
       & ZPH5,     ZTD15,    ZQD15,&
       & ZPH,      PTD,      PQD,&
       & LLO2,    ICALL)  

      ZDZ(:)=0.0_JPRB

      DO JL=KIDIA,KFDIA
        IF (LLO22(JL,JK)) THEN

          ZENT=0.0_JPRB
          ZDET=0.0_JPRB
          ZSF=0.0_JPRB
          ZQF=0.0_JPRB

! Detrainment rate
          ZDMFDE(JL,JK)=ZDMFDE(JL,JK)-PMFDDE_RATE(JL,JK)*(PAPH5(JL,JK)-PAPH5(JL,JK-1))
          PAPH(JL,JK  )=PAPH(JL,JK  )-PMFDDE_RATE(JL,JK)*ZDMFDE5(JL,JK)
          PAPH(JL,JK-1)=PAPH(JL,JK-1)+PMFDDE_RATE(JL,JK)*ZDMFDE5(JL,JK)
          PMFDDE_RATE(JL,JK)=0.0_JPRB

! Downdraft mass-flux 
          ZDMFDE(JL,JK)=ZDMFDE(JL,JK)-PMFD(JL,JK)*(PAPH5(JL,JK)-PAPH5(JL,JK-1))
          PAPH(JL,JK  )=PAPH(JL,JK  )-PMFD(JL,JK)*ZDMFDE5(JL,JK)
          PAPH(JL,JK-1)=PAPH(JL,JK-1)+PMFD(JL,JK)*ZDMFDE5(JL,JK)
          PMFD(JL,JK-1)=PMFD(JL,JK-1)+PMFD(JL,JK)
          PMFD(JL,JK)=0.0_JPRB

! Downdraft momentum
          IF(LMFDUDV2) THEN
            ZMIXUV=0.0_JPRB

            PVD(JL,JK-1)=PVD(JL,JK-1)+PVD(JL,JK) &
             & *(1.0_JPRB-ZMIXUV5(JL,JK))*ZDMIX25(JL,JK)  
            ZMIXUV=ZMIXUV+PVD(JL,JK)*(2.0_JPRB*PVEN5(JL,JK-1) &
             & -PVD5(JL,JK-1)-PVD5(JL,JK))*ZDMIX25(JL,JK)  
            PVEN(JL,JK-1)=PVEN(JL,JK-1)+PVD(JL,JK) &
             & *2.0_JPRB*ZMIXUV5(JL,JK)*ZDMIX25(JL,JK)  
            PVD(JL,JK)=0.0_JPRB
          
            PUD(JL,JK-1)=PUD(JL,JK-1)+PUD(JL,JK) &
             & *(1.0_JPRB-ZMIXUV5(JL,JK))*ZDMIX25(JL,JK)  
            ZMIXUV=ZMIXUV+PUD(JL,JK)*(2.0_JPRB*PUEN5(JL,JK-1) &
             & -PUD5(JL,JK-1)-PUD5(JL,JK))*ZDMIX25(JL,JK)  
            PUEN(JL,JK-1)=PUEN(JL,JK-1)+PUD(JL,JK) &
             & *2.0_JPRB*ZMIXUV5(JL,JK)*ZDMIX25(JL,JK)  
            PUD(JL,JK)=0.0_JPRB

            ZENT=ZENT+ZMIXUV*ZCUV
            ZMIXUV=0.0_JPRB
          ENDIF

! Downdraft temperature and specific humidity

          PAPH(JL,JK)=PAPH(JL,JK)+ZPH(JL)
          ZPH(JL)=0.0_JPRB

          ZSDH(JL,JK)=ZSDH(JL,JK)+PTD(JL,JK)/RCPD
          PGEOH(JL,JK)=PGEOH(JL,JK)-PTD(JL,JK)/RCPD
          PTD(JL,JK)=0.0_JPRB

          PQD(JL,JK)=PQD(JL,JK)+ZCOND(JL)
          ZCOND(JL)=0.0_JPRB

          ZSDH(JL,JK-1)=ZSDH(JL,JK-1)+ZSDH(JL,JK) &
           & *(1.0_JPRB-ZENT5(JL,JK))*ZDMIX35(JL,JK)   
          ZENT=ZENT+ZSDH(JL,JK)*(2.0_JPRB*ZSF5(JL,JK) &
           & -(ZSDH5(JL,JK-1)+ZSDH15(JL,JK)))*ZDMIX35(JL,JK)  
          ZSF=ZSF+ZSDH(JL,JK)*2.0_JPRB*ZENT5(JL,JK)*ZDMIX35(JL,JK)
          ZSDH(JL,JK)=0.0_JPRB

          PQD(JL,JK-1)=PQD(JL,JK-1)+PQD(JL,JK) &
           & *(1.0_JPRB-ZENT5(JL,JK))*ZDMIX35(JL,JK)  
          ZENT=ZENT+PQD(JL,JK)*(-(PQD5(JL,JK-1)+ZQD155(JL,JK)) &
           & +2.0_JPRB*ZQF5(JL,JK))*ZDMIX35(JL,JK)  
          ZQF=ZQF+PQD(JL,JK)*2.0_JPRB*ZENT5(JL,JK)*ZDMIX35(JL,JK)
          PQD(JL,JK)=0.0_JPRB
        
          ZSENH(JL,JK-1)=ZSENH(JL,JK-1)+ZSF*0.5_JPRB
          ZSENH(JL,JK  )=ZSENH(JL,JK  )+ZSF*0.5_JPRB
          ZSF=0.0_JPRB

          PQENH(JL,JK-1)=PQENH(JL,JK-1)+ZQF*0.5_JPRB
          PQENH(JL,JK  )=PQENH(JL,JK  )+ZQF*0.5_JPRB
          ZQF=0.0_JPRB
   
          ZFACT1=0.5_JPRB*ZDZ5(JL,JK) &
           & *ZCD*RG/(PGEO5(JL,JK-1)-PGEOH5(JL,KLEV+1))**2  
          PGEO (JL,JK-1)  =PGEO (JL,JK-1)  - ZFACT1*ZDET
          PGEOH(JL,KLEV+1)=PGEOH(JL,KLEV+1)+ ZFACT1*ZDET
          ZDZ(JL)=ZDZ(JL)+ZDET*ZDET5(JL,JK)/ZDZ5(JL,JK) 
          ZDET=0.0_JPRB

          ZDZ(JL)=ZDZ(JL)+ZENT*0.5_JPRB*ZEPS
          ZENT=0.0_JPRB

          PGEOH(JL,JK-1)=PGEOH(JL,JK-1)+ZDZ(JL)/RG
          PGEOH(JL,JK  )=PGEOH(JL,JK  )-ZDZ(JL)/RG
          ZDZ(JL)=0.0_JPRB

        ENDIF
      ENDDO
    
! TEST IF (IS2(JK) == 0)
    ENDIF

! LOOP OVER JK
  ENDDO

  IKE=KLEV-3
  DO JK=IKE,3,-1

    ZPH(:)=0.0_JPRB

    IF (IS1(JK) > 0) THEN 

!     2.2          DO MIXING OF CUMULUS AND ENVIRONMENTAL AIR
!                  AND CHECK FOR NEGATIVE BUOYANCY.
!                  THEN SET VALUES FOR DOWNDRAFT AT LFS.
!                  ----------------------------------------

      IF(LMFDUDV2) THEN
        DO JL=KIDIA,KFDIA
          IF(ZMFD25(JL,JK) < 0.0_JPRB) THEN
            PVU(JL,JK)=PVU(JL,JK)+PVD(JL,JK)*0.5_JPRB
            PVEN(JL,JK-1)=PVEN(JL,JK-1)+PVD(JL,JK)*0.5_JPRB
            PVD(JL,JK)=0.0_JPRB

            PUU(JL,JK)=PUU(JL,JK)+PUD(JL,JK)*0.5_JPRB
            PUEN(JL,JK-1)=PUEN(JL,JK-1)+PUD(JL,JK)*0.5_JPRB
            PUD(JL,JK)=0.0_JPRB
          ENDIF
        ENDDO
      ENDIF

      ZCOND(:)=0.0_JPRB

!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        IF(LLO21(JL,JK)) THEN

          ZQTEST=0.0_JPRB
          ZTTEST=0.0_JPRB
          ZBUO=0.0_JPRB

          ZMFTOP=-RMFDEPS2
          IF(ZBUO15(JL,JK) < 0.0_JPRB.AND. &
             & ZRFL15(JL,JK) > 10._JPRB*ZMFTOP*ZCOND15(JL,JK)) THEN  

            ZFACT2=1.0_JPRB/(PAPH5(JL,KLEV+1)-PAPH5(JL,JK))**2.0_JPRB
            PAPH(JL,KLEV+1)=PAPH(JL,KLEV+1)-ZDMFDE(JL,JK)*ZMFTOP*ZFACT2
            PAPH(JL,JK    )=PAPH(JL,JK    )+ZDMFDE(JL,JK)*ZMFTOP*ZFACT2
            ZDMFDE(JL,JK)=0.0_JPRB
  
            PDMFDP(JL,JK-1)=PDMFDP(JL,JK-1)+PRFL(JL)

            ZCOND(JL)=ZCOND(JL)-PDMFDP(JL,JK-1)*0.5_JPRB*PMFD5(JL,JK)
            PMFD(JL,JK)=PMFD(JL,JK)-PDMFDP(JL,JK-1)*0.5_JPRB*ZCOND15(JL,JK)
            PDMFDP(JL,JK-1)=0.0_JPRB

            PQD(JL,JK)=PQD(JL,JK)+PMFDQ(JL,JK)*PMFD5(JL,JK)
            PMFD(JL,JK)=PMFD(JL,JK)+PMFDQ(JL,JK)*PQD5(JL,JK)
            PMFDQ(JL,JK)=0.0_JPRB

            ZSDH(JL,JK)=ZSDH(JL,JK)+PMFDS(JL,JK)*PMFD5(JL,JK)
            PMFD(JL,JK)=PMFD(JL,JK)+PMFDS(JL,JK)*ZSDH5(JL,JK)
            PMFDS(JL,JK)=0.0_JPRB

            PMFD(JL,JK)=0.0_JPRB

            PTD(JL,JK)=PTD(JL,JK)+ZSDH(JL,JK)*RCPD
            PGEOH(JL,JK)=PGEOH(JL,JK)+ZSDH(JL,JK)
            ZSDH(JL,JK)=0.0_JPRB

            ZQTEST=ZQTEST+PQD(JL,JK)
            PQD(JL,JK)=0.0_JPRB
 
            ZTTEST=ZTTEST+PTD(JL,JK)
            PTD(JL,JK)=0.0_JPRB

          ENDIF

          PQENH(JL,JK)=PQENH(JL,JK)+ZCOND(JL)
          ZQENWB(JL,JK)=ZQENWB(JL,JK)-ZCOND(JL)
          ZCOND(JL)=0.0_JPRB

!  Reduce buoyancy perturbation if required
          IF (LREGCV) THEN
            ZBUO= ZBUO*0.35_JPRB
          ENDIF

          ZTTEST=ZTTEST+ZBUO*(1.0_JPRB+RETV*ZQTEST5(JL,JK))
          ZQTEST=ZQTEST+ZBUO*ZTTEST5(JL,JK)*RETV
          PTENH(JL,JK)=PTENH(JL,JK)-ZBUO*(1.0_JPRB+RETV*PQENH5(JL,JK))
          PQENH(JL,JK)=PQENH(JL,JK)-ZBUO*PTENH5(JL,JK)*RETV
          ZBUO=0.0_JPRB

          PQU(JL,JK)=PQU(JL,JK)+ZQTEST*0.5_JPRB
          ZQENWB(JL,JK)=ZQENWB(JL,JK)+ZQTEST*0.5_JPRB
          ZQTEST=0.0_JPRB

          PTU(JL,JK)=PTU(JL,JK)+ZTTEST*0.5_JPRB
          ZTENWB(JL,JK)=ZTENWB(JL,JK)+ZTTEST*0.5_JPRB
          ZTTEST=0.0_JPRB

        ENDIF
      ENDDO

!     2.1          CALCULATE WET-BULB TEMPERATURE AND MOISTURE
!                  FOR ENVIRONMENTAL AIR IN *CUADJTQ*
!                  -------------------------------------------

      LLO2(:)=LLO21(:,JK)
      ZPH5(:)=PAPH5(:,JK)

      IK=JK
      ICALL=2
      CALL CUADJTQSAD &
       & ( KIDIA,    KFDIA,     KLON,     KTDIA,    KLEV,&
       & IK,&
       & ZPH5,     ZTENWB15,  ZQENWB15,&
       & ZPH,      ZTENWB,    ZQENWB,   LLO2,     ICALL)  

! TEST IF (IS1(JK) > 0)
    ENDIF
 
    DO JL=KIDIA,KFDIA
      PAPH(JL,JK)=PAPH(JL,JK)+ZPH(JL)
      ZPH(JL)=0.0_JPRB
     
      PQENH(JL,JK)=PQENH(JL,JK)+ZQENWB(JL,JK)
      ZQENWB(JL,JK)=0.0_JPRB

      PTENH(JL,JK)=PTENH(JL,JK)+ZTENWB(JL,JK)
      ZTENWB(JL,JK)=0.0_JPRB 
    ENDDO

! LOOP OVER JK
  ENDDO

!----------------------------------------------------------------------

!     2.           DETERMINE LEVEL OF FREE SINKING:
!                  DOWNDRAFTS SHALL START AT MODEL LEVEL OF MINIMUM
!                  OF SATURATION MOIST STATIC ENERGY OR BELOW
!                  RESPECTIVELY

!                  FOR EVERY POINT AND PROCEED AS FOLLOWS:

!                    (1) DETERMINE LEVEL OF MINIMUM OF HS
!                    (2) DETERMINE WET BULB ENVIRONMENTAL T AND Q
!                    (3) DO MIXING WITH CUMULUS CLOUD AIR
!                    (4) CHECK FOR NEGATIVE BUOYANCY
!                    (5) IF BUOYANCY>0 REPEAT (2) TO (4) FOR NEXT
!                        LEVEL BELOW

!                  THE ASSUMPTION IS THAT AIR OF DOWNDRAFTS IS MIXTURE
!                  OF 50% CLOUD AIR + 50% ENVIRONMENTAL AIR AT WET BULB
!                  TEMPERATURE (I.E. WHICH BECAME SATURATED DUE TO
!                  EVAPORATION OF RAIN AND CLOUD WATER)
!                  ----------------------------------------------------

  ZHSMIN(:)=0.0_JPRB

  DO JK=KLEV-2,3,-1

    IF (LPHYLIN) THEN
      DO JL=KIDIA,KFDIA

        ZHSK=0.0_JPRB
        ZOELHM=0.0_JPRB
        ZFOEEWL=0.0_JPRB
        ZFOEEWI=0.0_JPRB
        ZOEALFA=0.0_JPRB
        ZTARG=0.0_JPRB

        IF(ZHSK5(JL,JK) < ZHSMIN15(JL,JK)) THEN
          ZHSK=ZHSK+ZHSMIN(JL)
          ZHSMIN(JL)=0.0_JPRB
        ENDIF

        PTEN(JL,JK) =PTEN(JL,JK) +ZHSK*RCPD
        PGEO(JL,JK) =PGEO(JL,JK) +ZHSK
        PQSEN(JL,JK)=PQSEN(JL,JK)+ZHSK*ZOELHM5(JL,JK)
        ZOELHM      =ZOELHM      +ZHSK*PQSEN5(JL,JK)
        ZHSK=0.0_JPRB

        ZFOEEWL=ZFOEEWL+ZOELHM*ZOEALFA5(JL,JK)
        ZOEALFA=ZOEALFA+ZOELHM*(ZFOEEWL5(JL,JK)-ZFOEEWI5(JL,JK))
        ZFOEEWI=ZFOEEWI+ZOELHM*(1.0_JPRB-ZOEALFA5(JL,JK))
        ZOELHM=0.0_JPRB

        ZTARG=ZTARG+ZFOEEWI*ZFOEEWI5(JL,JK)*R3IES*(RTT-R4IES) &
         & /(ZTARG5(JL,JK)-R4IES)**2  
        ZFOEEWI=0.0_JPRB

        ZTARG=ZTARG+ZFOEEWL*ZFOEEWL5(JL,JK)*R3LES*(RTT-R4LES) &
         & /(ZTARG5(JL,JK)-R4LES)**2  
        ZFOEEWL=0.0_JPRB

        ZTARG=ZTARG+ZOEALFA*0.5_JPRB*RLPAL1  &
         & *(1.0_JPRB-TANH(RLPAL1*(ZTARG5(JL,JK)-RLPTRC))**2)  
        ZOEALFA=0.0_JPRB

        PTEN(JL,JK)=PTEN(JL,JK)+ZTARG
        ZTARG=0.0_JPRB
      ENDDO

    ELSE

      DO JL=KIDIA,KFDIA
        ZHSK=0.0_JPRB

        IF(ZHSK5(JL,JK) < ZHSMIN15(JL,JK)) THEN
          ZHSK=ZHSK+ZHSMIN(JL)
          ZHSMIN(JL)=0.0_JPRB
        ENDIF      
 
        PTEN(JL,JK) =PTEN(JL,JK) +ZHSK*RCPD
        PGEO(JL,JK) =PGEO(JL,JK) +ZHSK
        PQSEN(JL,JK)=PQSEN(JL,JK)+ZHSK*FOELHMCU(PTEN5(JL,JK))
        PTEN(JL,JK) =PTEN(JL,JK) +FOELHMCUAD(ZHSK,PTEN5(JL,JK))
        ZHSK=0.0_JPRB
      ENDDO

    ENDIF

  ENDDO
      
! TEST IF LMFDD2
ENDIF

!     1.           SET DEFAULT VALUES FOR DOWNDRAFTS
!                  ---------------------------------

DO JL=KIDIA,KFDIA
  ZHSMIN(JL)=0.0_JPRB
ENDDO

!     0.           INITIALIZATION OF CONSTANTS AND ARRAYS
!                  --------------------------------------

DO JK=KLEV,1,-1
  DO JL=KIDIA,KFDIA
    PTENH(JL,JK)=PTENH(JL,JK)+ZSENH(JL,JK)*RCPD
    PGEOH(JL,JK)=PGEOH(JL,JK)+ZSENH(JL,JK)
    ZSENH(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

ZSDH(:,:)=0.0_JPRB

IF (LHOOK) CALL DR_HOOK('CUDDRAFN2AD',1,ZHOOK_HANDLE)
END SUBROUTINE CUDDRAFN2AD
