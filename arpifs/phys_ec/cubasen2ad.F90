SUBROUTINE CUBASEN2AD &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTENH5,   PQENH5,   PGEOH5,   PAPH5,&
 & PQHFL5,   PAHFS5,   PSSTRU5,  PSSTRV5,&
 & PTEN5,    PQEN5,    PQSEN5,   PGEO5,&
 & PUEN5,    PVEN5,&
 & PTU5,     PQU5,     PLU5,     PUU5,     PVU5,&
 & PBUOH5,   PWUBASE5, PLGLAC5,  PQPRCV5,&
 & KTYPE,    KLAB,     LDCUM,    LDSC,&
 & KCBOT,    KBOTSC,   KCTOP,    KSTUP,&
 & PTENH,    PQENH,    PGEOH,    PAPH,&
 & PQHFL,    PAHFS,    PSSTRU,   PSSTRV,&
 & PTEN,     PQEN,     PQSEN,    PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      PUU,      PVU,&
 & PBUOH,    PWUBASE,  PLGLAC,   PQPRCV )  

!          THIS ROUTINE CALCULATES CLOUD BASE FIELDS
!          CLOUD BASE HEIGHT AND CLOUD TOP HEIGHT
!          (ADJOINT VERSION)

!          Ph LOPEZ (ECMWF) (07/2002) 
!          Inspired from A. Pier Siebesma  (KNMI)
!          and C. Jakob (ECMWF) (01/2001)

!          PURPOSE.
!          --------
!          TO PRODUCE CLOUD BASE AND CLOUD TOP VALUES FOR 
!          SIMPLIFIED CONVECTIVE PARAMETRIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTRN2AD*.
!          INPUT ARE ENVIRONM. VALUES OF T,Q,P,PHI AT HALF LEVELS.
!          IT RETURNS CLOUD FIELDS VALUES AND FLAGS AS FOLLOWS;
!                 KLAB=0 FOR STABLE LAYERS
!                 KLAB=1 FOR SUBCLOUD LEVELS
!                 KLAB=2 FOR CLOUD LEVELS LEVEL

!          METHOD.
!          --------
!          LIFT SURFACE AIR DRY-ADIABATICALLY TO CLOUD TOP
!          (ENTRAINING PLUME, WITH ENTRAINMENT PROPORTIONAL TO (1/Z))

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (REAL):

!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS         (Trajectory)
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS      (Trajectory)                
!    *PQHFL5*       MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        (Trajectory)
!    *PAHFS5*       SENSIBLE HEAT FLUX                            (Trajectory)
!    *PSSTRU5*      KINEMATIC surface U-MOMENTUM FLUX             (Trajectory)
!    *PSSTRV5*      KINEMATIC surface V-MOMENTUM FLUX             (Trajectory)
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                   (Trajectory)
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS           (Trajectory)
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)     (Trajectory)
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  (Trajectory)
!    *PQSEN5*       PROVISIONAL ENVIRONMENT SAT. SPEC. HUMIDITY (T+1)  (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                  (Trajectory)
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)      (Trajectory)
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)      (Trajectory)
!    *PQHFL5*       MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        (Trajectory)
!    *PAHFS5*       SENSIBLE HEAT FLUX                            (Trajectory)

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS           K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS      KG/KG
!    *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                            W/M2
!    *PSSTRU*       KINEMATIC surface U-MOMENTUM FLUX             (M/S)^2
!    *PSSTRV*       KINEMATIC surface V-MOMENTUM FLUX             (M/S)^2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS             PA
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PQSEN*        PROVISIONAL ENVIRONMENT SAT. SPEC. HUMIDITY (T+1)  KG/KG
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                            W/M2

!    UPDATED PARAMETERS (REAL):

!    *PTU5*         TEMPERATURE IN UPDRAFTS                       (Trajectory)
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS                    (Trajectory)
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS              (Trajectory)
!    *PUU5*         U-VELOCITY IN UPDRAFTS                        (Trajectory)
!    *PVU5*         V-VELOCITY IN UPDRAFTS                        (Trajectory)

!    *PTU*          TEMPERATURE IN UPDRAFTS                         K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                    KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS              KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                         M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                         M/S

!    UPDATED PARAMETERS (INTEGER):

!    *KLAB*         FLAG KLAB=1 FOR SUBCLOUD LEVELS
!                        KLAB=2 FOR CLOUD LEVELS

!    OUTPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDSC*         FLAG: .TRUE. IF BL-CLOUDS EXIST

!    OUTPUT PARAMETERS (INTEGER):

!    *KTYPE*       TYPE OF CONVECTION    
!    *KSTUP*       LEVEL AT WHICH THE UPDRAFT STARTS
!    *KCBOT*       CLOUD BASE LEVEL !    
!    *KCTOP*       CLOUD TOP LEVEL = HEIGHEST HALF LEVEL 
!                     WITH A NON-ZERO CLOUD UPDRAFT.
!    *KBOTSC*      CLOUD BASE LEVEL OF BL-CLOUDS

!    OUTPUT PARAMETERS (REAL):

!    *PBUOH5*      BUOYANCY ON HALF LEVELS                      (Trajectory)
!    *PLGLAC5*     FROZEN CLOUD WATER CONTENT                   (Trajectory)
!    *PQPRCV5*     CONVECTIVE PRECIPITATION CONTENT             (Trajectory)

!    *PBUOH*       BUOYANCY ON HALF LEVELS                       M/S2
!    *PLGLAC*      FROZEN CLOUD WATER CONTENT                   KG/KG 
!    *PQPRCV*      CONVECTIVE PRECIPITATION CONTENT             KG/KG 

!          EXTERNALS
!          ---------
!          *CUADJTQ* FOR ADJUSTING T AND Q DUE TO CONDENSATION IN ASCENT
!          *CUPDRA*  FOR COMPUTING CHARACTERISTICS OF UPDRAFT

!          MODIFICATIONS
!          -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RCPD, RETV, RD, RG
USE YOEVDF   , ONLY : RKAP
USE YOECUMF  , ONLY : LMFDUDV, LMFMID
USE YOMCUMFS , ONLY : LREGCV

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KLON! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KLEV! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KIDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KFDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KTDIA ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENH5(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PQENH5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGEOH5(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAPH5(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQHFL5(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAHFS5(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSSTRU5(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSSTRV5(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTEN5(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PQEN5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSEN5(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PGEO5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PUEN5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PVEN5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTU5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQU5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PLU5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PUU5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PVU5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PBUOH5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PWUBASE5(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PLGLAC5(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQPRCV5(KLON,KLEV) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(OUT)   :: KTYPE(KLON) 
INTEGER(KIND=JPIM)               :: KLAB(KLON,KLEV) ! UNDETERMINED INTENT
LOGICAL                          :: LDCUM(KLON) ! UNDETERMINED INTENT
LOGICAL                          :: LDSC(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KCBOT(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KBOTSC(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KCTOP(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KSTUP(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENH(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PQENH(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGEOH(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAPH(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQHFL(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAHFS(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSSTRU(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSSTRV(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTEN(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PQEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQSEN(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGEO(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PUEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PVEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PTU(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQU(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PLU(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PUU(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PVU(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PBUOH(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PWUBASE(KLON) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PLGLAC(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQPRCV(KLON,KLEV) ! UNDETERMINED INTENT
!             LOCAL STORAGE
!             ----- -------

LOGICAL ::   LL_LDBASE(KLON),  LLGO_ON(KLON),  LLMID(KLON)
LOGICAL ::   LLGO_ON2(KLON,KLEV), LL_LDO_ASC(KLEV)
LOGICAL ::   LL_LMIDTEST(KLON,KLEV)
INTEGER(KIND=JPIM) :: I_KCBOT2(KLON,KLEV), I_KLAB2(KLON,KLEV)

INTEGER(KIND=JPIM) :: IKSTART, JK, JL, IKB

REAL(KIND=JPRB)    :: ZSENH5(KLON,KLEV+1),   ZSUH5(KLON,KLEV),&
 & ZWU2H5(KLON,KLEV)  
REAL(KIND=JPRB)    :: ZSENH(KLON,KLEV+1),    ZSUH(KLON,KLEV),&
 & ZWU2H(KLON,KLEV)  

REAL(KIND=JPRB)    :: ZTVENH15(KLON,KLEV),   ZTVENH25(KLON,KLEV),&
 & ZTVUH15(KLON,KLEV),    ZTVUH25(KLON,KLEV),&
 & ZUU15(KLON,KLEV),      ZVU15(KLON,KLEV)  

REAL(KIND=JPRB)    :: ZRHO5(KLON),  ZUST5(KLON),  ZKHVFL5(KLON),&
 & ZWS5(KLON),   ZFACT5(KLON),&
 & ZFACT3(KLON), ZFACT4(KLON)  

REAL(KIND=JPRB) :: ZRHO        ! DENSITY AT SURFACE            (KG/M^3) 
REAL(KIND=JPRB) :: ZUST        ! U_STAR                  (M/S)
REAL(KIND=JPRB) :: ZKHVFL    ! SURFACE BUOYANCY FLUX            (K M/S)
REAL(KIND=JPRB) :: ZWS        ! SIGMA_W            AT LOWEST MODEL HALFLEVEL    (M/S)
REAL(KIND=JPRB) :: ZQEXC        ! HUMIDITY    EXCESS AT LOWEST MODEL HALFLEVEL    (#)
REAL(KIND=JPRB) :: ZTEXC        ! TEMPERATURE EXCESS AT LOWEST MODEL HALFLEVEL    (K)
REAL(KIND=JPRB) :: ZTVENH    ! ENVIRONMENT VIRTUAL TEMPERATURE AT HALF LEVELS (K)  
REAL(KIND=JPRB) :: ZTVUH     ! UPDRAFT VIRTUAL TEMPERATURE AT HALF LEVELS     (K)
REAL(KIND=JPRB) :: ZQEXC5, ZTEXC5, ZFACT6, ZFACT7
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cupdra.intfb.h"
#include "cupdraad.intfb.h"

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!                  -------------------------------
!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUBASEN2AD',0,ZHOOK_HANDLE)
LLMID(:)=.FALSE.
LLGO_ON(:)=.FALSE.
LLGO_ON2(:,:)=.FALSE.
LL_LDO_ASC(:)=.FALSE.
LL_LMIDTEST(:,:)=.FALSE.
I_KCBOT2(:,:)=-1

PWUBASE5(:)=0.0_JPRB
ZUU15(:,:)=PUU5(:,:)
ZVU15(:,:)=PVU5(:,:)

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PBUOH5(JL,JK)=0.0_JPRB
    PQPRCV5(JL,JK)=0.0_JPRB
    PLGLAC5(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

!----------------------------------------------------------------------
!       -----------------------------------------------------------
!       1.1  PREPARE FIELDS ON HALF LEVELS BY LINEAR INTERPOLATION
!             OF SPECIFIC HUMIDITY AND STATIC ENERGY
!       -----------------------------------------------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZSUH5(JL,JK)=0.0_JPRB
    ZWU2H5(JL,JK)=0.0_JPRB
    ZSENH5(JL,JK)= RCPD*PTENH5(JL,JK)+PGEOH5(JL,JK)
  ENDDO
ENDDO

KCBOT  (:)  =-1      ! cloud base level for convection, (-1 if not found)
KSTUP  (:)  =-1      ! level at which the updraft starts (-1 if not found)
KBOTSC (:)  =-1      ! sc    base level for sc-clouds , (-1 if not found)
KCTOP  (:)  =-1      ! cloud top for convection (-1 if not found)
KTYPE  (:)  =0       ! convection type (0 if no convection)
LDCUM  (:)  =.FALSE. ! on exit: true if convection on
LDSC   (:)  =.FALSE. ! on exit: true if cloudbase=found
LL_LDBASE (:)  =.FALSE. ! on exit: true if cloudbase=found

DO JK=KLEV-1,3,-1

  IF (JK == KLEV-1) THEN

!        ---------------------------------------------------------
!        1.2    INITIALISE FIELDS AT LOWEST HALF MODEL LEVEL
!        ---------------------------------------------------------

    LL_LDO_ASC(JK)=.TRUE.

    DO JL=KIDIA,KFDIA
  
      ZRHO5(JL) = PAPH5(JL,KLEV+1)/(RD*(PTEN5(JL,KLEV)*(1.0_JPRB+RETV*PQEN5(JL,KLEV))))

!LOP    ZSQRTUV5(JL)=SQRT(PSSTRU5(JL)**2 + PSSTRV5(JL)**2)
!LOP    IF (ZSQRTUV5(JL) > REPUST) THEN
!LOP      ZUST5(JL) = ZSQRTUV5(JL)
!LOP    ELSE
!LOP      ZUST5(JL) = REPUST
!LOP    ENDIF
      ZUST5(JL) = 0.1_JPRB

      ZKHVFL5(JL) = (PAHFS5(JL,KLEV+1)/RCPD &
       & + RETV*PTEN5(JL,KLEV)*PQHFL5(JL,KLEV+1))/ZRHO5(JL)  

      ZFACT3(JL) = ZUST5(JL)**3._JPRB &
       & - 1.5_JPRB*RKAP*ZKHVFL5(JL)*PGEOH5(JL,KLEV)/PTEN5(JL,KLEV)  
      ZWS5(JL) = 1.2_JPRB * MAX(ZFACT3(JL),0.0_JPRB)**(1.0_JPRB/3._JPRB)

      IF (ZWS5(JL)  >  0.0_JPRB) THEN
        LLGO_ON(JL)=.TRUE.
        LLGO_ON2(JL,JK)=LLGO_ON(JL)
        KLAB(JL,KLEV)= 1
        ZFACT4(JL)=-1.5_JPRB*PAHFS5(JL,KLEV+1)/(ZRHO5(JL)*ZWS5(JL)*RCPD)
        ZTEXC5 = MAX(ZFACT4(JL),0.0_JPRB)
        ZFACT5(JL)=-1.5_JPRB*PQHFL5(JL,KLEV+1)/(ZRHO5(JL)*ZWS5(JL))
        ZQEXC5 = MAX(ZFACT5(JL),0.0_JPRB)
        PQU5(JL,KLEV) = PQENH5(JL,KLEV) + ZQEXC5
        ZSUH5(JL,KLEV)= ZSENH5(JL,KLEV) + RCPD*ZTEXC5
        PTU5(JL,KLEV) = (ZSENH5(JL,KLEV)-PGEOH5(JL,KLEV))/RCPD + ZTEXC5
        ZWU2H5(JL,KLEV)= ZWS5(JL)*ZWS5(JL)

!  determine buoyancy at lowest half level

        ZTVENH15(JL,JK)=(1.0_JPRB+RETV*PQENH5(JL,KLEV)) &
         & * (ZSENH5(JL,KLEV)-PGEOH5(JL,KLEV))/RCPD  
        ZTVUH15(JL,JK) = (1.0_JPRB+RETV*PQU5(JL,KLEV))*PTU5(JL,KLEV)
        PBUOH5(JL,KLEV) = (ZTVUH15(JL,JK)-ZTVENH15(JL,JK)) &
         & * RG/ZTVENH15(JL,JK)  
      ELSE
        LLGO_ON(JL)=.FALSE.           ! non-convective point
        LLGO_ON2(JL,JK)=LLGO_ON(JL)
      ENDIF
    ENDDO

  ELSEIF (LMFMID) THEN

!        -------------------------------------------------
!        1.3    CHECK FOR "MID-LEVEL" CONVECTION 
!               AND INITIALISE FIELDS BEFORE ASCENT 
!               (SIMPLIFIED SCHEME)
!        -------------------------------------------------
 
    LL_LDO_ASC(JK)=.TRUE.

    DO JL=KIDIA,KFDIA
 
      LL_LMIDTEST(JL,JK)=(.NOT.LDCUM(JL) .AND. &
       & PGEOH5(JL,JK+1) < 1.5E+05_JPRB .AND.&
       & PQEN5(JL,JK) > 0.8_JPRB*PQSEN5(JL,JK))  

      IF (LL_LMIDTEST(JL,JK)) THEN

        LLGO_ON(JL)=.TRUE.
        LLGO_ON2(JL,JK)=LLGO_ON(JL)
        LLMID(JL)=.TRUE.
        KLAB(JL,JK+1)=1
 
        PTU5(JL,JK+1)=PTEN5(JL,JK)+(PGEO5(JL,JK)-PGEOH5(JL,JK+1))/RCPD
        PQU5(JL,JK+1)=PQEN5(JL,JK)
        ZSUH5(JL,JK+1)=RCPD*PTU5(JL,JK+1)+PGEOH5(JL,JK+1)
        PLU5(JL,JK+1)=0.0_JPRB
        ZWU2H5(JL,JK+1)=1.0_JPRB
 
        IF(LMFDUDV) THEN
          PUU5(JL,JK+1)=PUEN5(JL,JK)
          PVU5(JL,JK+1)=PVEN5(JL,JK)
        ENDIF
 
!  determine buoyancy 
 
        ZTVENH25(JL,JK) = (1.0_JPRB+RETV*PQENH5(JL,JK+1)) &
         & *(ZSENH5(JL,JK+1)-PGEOH5(JL,JK+1))/RCPD  
        ZTVUH25(JL,JK) = (1.0_JPRB+RETV*PQU5(JL,JK+1))*PTU5(JL,JK+1)
        PBUOH5(JL,JK+1) = (ZTVUH25(JL,JK)-ZTVENH25(JL,JK)) &
         & * RG/ZTVENH25(JL,JK)  

      ENDIF

    ENDDO

  ENDIF

!----------------------------------------------------------------------

!     2.0          DO ASCENT IN SUBCLOUD AND LAYER,
!                  CHECK FOR EXISTENCE OF CONDENSATION LEVEL,
!                  ADJUST T,Q AND L ACCORDINGLY IN *CUADJTQ*,
!                  CHECK FOR BUOYANCY AND SET FLAGS
!                  -------------------------------------
!       ------------------------------------------------------------
!        2.1  DO THE VERTICAL ASCENT UNTIL VELOCITY BECOMES NEGATIVE
!       ------------------------------------------------------------

  ZUU15(:,JK+1)=PUU5(:,JK+1)
  ZVU15(:,JK+1)=PVU5(:,JK+1)

  IF (LL_LDO_ASC(JK)) THEN

    IKSTART=JK
    I_KCBOT2(:,JK)=KCBOT(:)
    I_KLAB2(:,JK)=KLAB(:,IKSTART+1)

    CALL CUPDRA &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IKSTART,  LLGO_ON,&
     & PQENH5,   PGEOH5,   PAPH5,&
     & PQHFL5,   PAHFS5,&
     & PQEN5,    PGEO5,&
     & PUEN5,    PVEN5,&
     & PTU5,     PQU5,     PLU5,     PUU5,     PVU5,&
     & ZSENH5,   ZWU2H5,   ZSUH5,&
     & PBUOH5,   PWUBASE5, PLGLAC5,  PQPRCV5,&
     & KLAB,     LDCUM,    LDSC,     KCBOT,&
     & KBOTSC,   KCTOP,    KSTUP )  

    LL_LDO_ASC(JK-1)=.FALSE.

  ENDIF

ENDDO

!----------------------------------------------------------------------

! Set flag for mid-level convection in simplified scheme

IF (LMFMID) THEN
  DO JL=KIDIA,KFDIA
    IF (LDCUM(JL).AND.LLMID(JL)) KTYPE(JL)=3
  ENDDO
ENDIF

! Set updraft vertical velocity at cloud base 

DO JL=KIDIA,KFDIA
  IF (LDCUM(JL)) THEN
    IKB=KCBOT(JL)
    IF (ZWU2H5(JL,IKB) > 0.0_JPRB) THEN 
      PWUBASE5(JL)=SQRT(ZWU2H5(JL,IKB))
    ELSE
      PWUBASE5(JL)=0.0_JPRB
    ENDIF 
  ENDIF
ENDDO

!     -----------------------------------------------------------
!     -----------------------------------------------------------

!     *****               ADJOINT CALCULATIONS             ******

!     -----------------------------------------------------------
!     -----------------------------------------------------------

!*         0.     INITIALIZATIONS
!                 ---------------

ZSENH(:,:)=0.0_JPRB
ZSUH(:,:) =0.0_JPRB
ZWU2H(:,:)=0.0_JPRB

!     -----------------------------------------------------------

! Set updraft vertical velocity at cloud base

DO JL=KIDIA,KFDIA
  IF (LDCUM(JL)) THEN
    IKB=KCBOT(JL)
    IF (ZWU2H5(JL,IKB) > 0.0_JPRB) THEN
      ZWU2H(JL,IKB)=ZWU2H(JL,IKB)+0.5_JPRB*PWUBASE(JL) &
       & /PWUBASE5(JL)  
    ENDIF
    PWUBASE(JL)=0.0_JPRB
  ENDIF
ENDDO

DO JK=3,KLEV-1

!----------------------------------------------------------------------

!     2.0          DO ASCENT IN SUBCLOUD AND LAYER,
!                  CHECK FOR EXISTENCE OF CONDENSATION LEVEL,
!                  ADJUST T,Q AND L ACCORDINGLY IN *CUADJTQ*,
!                  CHECK FOR BUOYANCY AND SET FLAGS
!                  -------------------------------------
!       ------------------------------------------------------------
!        2.1  DO THE VERTICAL ASCENT UNTIL VELOCITY BECOMES NEGATIVE
!       ------------------------------------------------------------

  IF (LL_LDO_ASC(JK)) THEN

    IKSTART=JK
    LLGO_ON(:)=LLGO_ON2(:,JK)

    DO JL=KIDIA,KFDIA
      IF (LLGO_ON(JL)) THEN
        KLAB(JL,IKSTART+1)=I_KLAB2(JL,JK)
        PLU5(JL,IKSTART+1)=0.0_JPRB
      ENDIF
    ENDDO

    CALL CUPDRAAD &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IKSTART,  LLGO_ON,&
     & PQENH5,   PGEOH5,   PAPH5,&
     & PQHFL5,   PAHFS5,&
     & PQEN5,    PGEO5,&
     & PUEN5,    PVEN5,&
     & PTU5,     PQU5,     PLU5,     ZUU15,    ZVU15,&
     & ZSENH5,   ZWU2H5,   ZSUH5,&
     & PBUOH5,   PWUBASE5, PLGLAC5,  PQPRCV5,&
     & KLAB,     LDCUM,    LDSC,     I_KCBOT2(1,JK),&
     & KBOTSC,   KCTOP,    KSTUP,&
     & PQENH,    PGEOH,    PAPH,&
     & PQHFL,    PAHFS,&
     & PQEN,     PGEO,&
     & PUEN,     PVEN,&
     & PTU,      PQU,      PLU,      PUU,      PVU,&
     & ZSENH,    ZWU2H,    ZSUH,&
     & PBUOH,    PWUBASE,  PLGLAC,   PQPRCV )  

  ENDIF

  IF (JK == KLEV-1) THEN

!        ---------------------------------------------------------
!        1.2    INITIALISE FIELDS AT LOWEST HALF MODEL LEVEL
!        ---------------------------------------------------------

    DO JL=KIDIA,KFDIA

      ZWS=0.0_JPRB
      ZUST=0.0_JPRB
      ZKHVFL=0.0_JPRB
      ZRHO=0.0_JPRB

      IF (ZWS5(JL)  >  0.0_JPRB) THEN

!  determine buoyancy at lowest half level

        ZTVUH=0.0_JPRB
        ZTVENH=0.0_JPRB
        ZTEXC=0.0_JPRB
        ZQEXC=0.0_JPRB

! Reduce buoyancy perturbation if required
        IF (LREGCV) THEN
          PBUOH(JL,KLEV) = PBUOH(JL,KLEV)*0.35_JPRB
        ENDIF

        ZTVUH=ZTVUH+RG*PBUOH(JL,KLEV)/ZTVENH15(JL,JK)
        ZTVENH=ZTVENH-RG*PBUOH(JL,KLEV)*ZTVUH15(JL,JK) &
         & /(ZTVENH15(JL,JK)**2)     
        PBUOH(JL,KLEV)=0.0_JPRB
      
        PQU(JL,KLEV)=PQU(JL,KLEV)+ZTVUH*RETV*PTU5(JL,KLEV)
        PTU(JL,KLEV)=PTU(JL,KLEV)+ZTVUH*(1.0_JPRB+RETV*PQU5(JL,KLEV))
        ZTVUH=0.0_JPRB

        PQENH(JL,KLEV)=PQENH(JL,KLEV)+ZTVENH*RETV/RCPD &
         & *(ZSENH5(JL,KLEV)-PGEOH5(JL,KLEV))  
        ZSENH(JL,KLEV)=ZSENH(JL,KLEV)+ZTVENH &
         & *(1.0_JPRB+RETV*PQENH5(JL,KLEV))/RCPD  
        PGEOH(JL,KLEV)=PGEOH(JL,KLEV)-ZTVENH &
         & *(1.0_JPRB+RETV*PQENH5(JL,KLEV))/RCPD  
        ZTVENH=0.0_JPRB

        ZWS=ZWS+2.0_JPRB*ZWU2H(JL,KLEV)*ZWS5(JL)
        ZWU2H(JL,KLEV)=0.0_JPRB

        ZSENH(JL,KLEV)=ZSENH(JL,KLEV)+PTU(JL,KLEV)/RCPD
        PGEOH(JL,KLEV)=PGEOH(JL,KLEV)-PTU(JL,KLEV)/RCPD
        ZTEXC=ZTEXC+PTU(JL,KLEV)
        PTU(JL,KLEV)=0.0_JPRB

        ZSENH(JL,KLEV)=ZSENH(JL,KLEV)+ZSUH(JL,KLEV)
        ZTEXC=ZTEXC+RCPD*ZSUH(JL,KLEV)
        ZSUH(JL,KLEV)=0.0_JPRB
 
        PQENH(JL,KLEV)=PQENH(JL,KLEV)+PQU(JL,KLEV)
        ZQEXC=ZQEXC+PQU(JL,KLEV)
        PQU(JL,KLEV)=0.0_JPRB

        IF (ZFACT5(JL) > 0.0_JPRB) THEN
          PQHFL(JL,KLEV+1)=PQHFL(JL,KLEV+1)+ZQEXC*ZFACT5(JL) &
           & /PQHFL5(JL,KLEV+1)  
          ZRHO=ZRHO-ZQEXC*ZFACT5(JL)/ZRHO5(JL)
          ZWS=ZWS-ZQEXC*ZFACT5(JL)/ZWS5(JL)
        ENDIF
        ZQEXC=0.0_JPRB

        IF (ZFACT4(JL) > 0.0_JPRB) THEN
          PAHFS(JL,KLEV+1)=PAHFS(JL,KLEV+1)+ZTEXC*ZFACT4(JL) &
           & /PAHFS5(JL,KLEV+1)  
          ZRHO=ZRHO-ZTEXC*ZFACT4(JL)/ZRHO5(JL)
          ZWS=ZWS-ZTEXC*ZFACT4(JL)/ZWS5(JL)  
        ENDIF
        ZTEXC=0.0_JPRB

      ENDIF

      IF (ZFACT3(JL) > 0.0_JPRB) THEN
! Reduce perturbation of w* if required
        IF (LREGCV .AND. ABS(ZWS5(JL)) < 0.5_JPRB) THEN
!LOP          ZWS = ZWS*0.35_JPRB
          ZWS=0.0_JPRB
        ENDIF

        ZFACT7=1.0_JPRB/(ZWS5(JL)*ZWS5(JL))
        ZFACT6=1.728_JPRB*0.5_JPRB*RKAP/PTEN5(JL,KLEV)*ZFACT7
        ZUST=ZUST+ZWS*1.728_JPRB*ZFACT7*ZUST5(JL)*ZUST5(JL)
        ZKHVFL=ZKHVFL-ZWS*ZFACT6*PGEOH5(JL,KLEV)
        PGEOH(JL,KLEV)=PGEOH(JL,KLEV)-ZWS*ZFACT6*ZKHVFL5(JL)
        PTEN(JL,KLEV)=PTEN(JL,KLEV)+ZWS*ZFACT6*ZKHVFL5(JL) &
         & *PGEOH5(JL,KLEV)/PTEN5(JL,KLEV)   
      ENDIF
      ZWS=0.0_JPRB

      PAHFS(JL,KLEV+1)=PAHFS(JL,KLEV+1)+ZKHVFL/(RCPD*ZRHO5(JL))
      PTEN(JL,KLEV)=PTEN(JL,KLEV)+ZKHVFL*RETV*PQHFL5(JL,KLEV+1) &
       & /ZRHO5(JL)  
      PQHFL(JL,KLEV+1)=PQHFL(JL,KLEV+1)+ZKHVFL*RETV*PTEN5(JL,KLEV) &
       & /ZRHO5(JL)  
      ZRHO=ZRHO-ZKHVFL*ZKHVFL5(JL)/ZRHO5(JL)
      ZKHVFL=0.0_JPRB
    
!LOP    IF (ZSQRTUV5(JL) > REPUST) THEN
!LOP      PSSTRU(JL)=PSSTRU(JL)+ZUST*PSSTRU5(JL)/ZUST5(JL)
!LOP      PSSTRV(JL)=PSSTRV(JL)+ZUST*PSSTRV5(JL)/ZUST5(JL)
!LOP    ENDIF
      ZUST=0.0_JPRB
    
      PAPH(JL,KLEV+1)=PAPH(JL,KLEV+1)+ZRHO*ZRHO5(JL)/PAPH5(JL,KLEV+1)
      PTEN(JL,KLEV)=PTEN(JL,KLEV)-ZRHO*ZRHO5(JL)/PTEN5(JL,KLEV)
      PQEN(JL,KLEV)=PQEN(JL,KLEV)-ZRHO*RETV*ZRHO5(JL) &
       & /(1.0_JPRB+RETV*PQEN5(JL,KLEV))  
      ZRHO=0.0_JPRB

    ENDDO

  ELSEIF (LMFMID) THEN

!        -------------------------------------------------
!        1.3    CHECK FOR "MID-LEVEL" CONVECTION
!               AND INITIALISE FIELDS BEFORE ASCENT
!               (SIMPLIFIED SCHEME)
!        -------------------------------------------------

    DO JL=KIDIA,KFDIA

      IF (LL_LMIDTEST(JL,JK)) THEN

        ZTVUH=0.0_JPRB
        ZTVENH=0.0_JPRB

! Reduce buoyancy perturbation if required
        IF (LREGCV) THEN
          PBUOH(JL,JK+1) = PBUOH(JL,JK+1)*0.35_JPRB
        ENDIF

!  determine buoyancy

        ZTVUH=ZTVUH+PBUOH(JL,JK+1)*RG/ZTVENH25(JL,JK)
        ZTVENH=ZTVENH-PBUOH(JL,JK+1)*RG*ZTVUH25(JL,JK) &
         & /(ZTVENH25(JL,JK)**2)  
        PBUOH(JL,JK+1)=0.0_JPRB

        PQU(JL,JK+1)=PQU(JL,JK+1)+ZTVUH*RETV*PTU5(JL,JK+1) 
        PTU(JL,JK+1)=PTU(JL,JK+1)+ZTVUH*(1.0_JPRB+RETV*PQU5(JL,JK+1))
        ZTVUH=0.0_JPRB

        PQENH(JL,JK+1)=PQENH(JL,JK+1)+ZTVENH*RETV/RCPD &
         & *(ZSENH5(JL,JK+1)-PGEOH5(JL,JK+1))  
        ZSENH(JL,JK+1)=ZSENH(JL,JK+1)+ZTVENH &
         & *(1.0_JPRB+RETV*PQENH5(JL,JK+1))/RCPD  
        PGEOH(JL,JK+1)=PGEOH(JL,JK+1)-ZTVENH &
         & *(1.0_JPRB+RETV*PQENH5(JL,JK+1))/RCPD  
        ZTVENH=0.0_JPRB

        IF(LMFDUDV) THEN
          PVEN(JL,JK)=PVEN(JL,JK)+PVU(JL,JK+1)
          PVU(JL,JK+1)=0.0_JPRB
          PUEN(JL,JK)=PUEN(JL,JK)+PUU(JL,JK+1)
          PUU(JL,JK+1)=0.0_JPRB
        ENDIF

        ZWU2H(JL,JK+1)=0.0_JPRB
        PLU(JL,JK+1)=0.0_JPRB

        PTU(JL,JK+1)=PTU(JL,JK+1)+RCPD*ZSUH(JL,JK+1)            
        PGEOH(JL,JK+1)=PGEOH(JL,JK+1)+ZSUH(JL,JK+1)
        ZSUH(JL,JK+1)=0.0_JPRB

        PQEN(JL,JK)=PQEN(JL,JK)+PQU(JL,JK+1)
        PQU(JL,JK+1)=0.0_JPRB

        PTEN(JL,JK)=PTEN(JL,JK)+PTU(JL,JK+1)
        PGEO(JL,JK)=PGEO(JL,JK)+PTU(JL,JK+1)/RCPD
        PGEOH(JL,JK+1)=PGEOH(JL,JK+1)-PTU(JL,JK+1)/RCPD
        PTU(JL,JK+1)=0.0_JPRB
      
      ENDIF

    ENDDO

  ENDIF

ENDDO

!----------------------------------------------------------------------
!       -----------------------------------------------------------
!       1.1  PREPARE FIELDS ON HALF LEVELS BY LINEAR INTERPOLATION
!             OF SPECIFIC HUMIDITY AND STATIC ENERGY
!       -----------------------------------------------------------

DO JK=KLEV,1,-1
  DO JL=KIDIA,KFDIA
    PTENH(JL,JK)=PTENH(JL,JK)+RCPD*ZSENH(JL,JK)
    PGEOH(JL,JK)=PGEOH(JL,JK)+ZSENH(JL,JK)
    ZSENH(JL,JK)=0.0_JPRB
    ZWU2H(JL,JK)=0.0_JPRB
    ZSUH(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!                  -------------------------------
!----------------------------------------------------------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PLGLAC(JL,JK)=0.0_JPRB
    PQPRCV(JL,JK)=0.0_JPRB
    PBUOH(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  PWUBASE(JL)=0.0_JPRB
ENDDO

IF (LHOOK) CALL DR_HOOK('CUBASEN2AD',1,ZHOOK_HANDLE)
END SUBROUTINE CUBASEN2AD
