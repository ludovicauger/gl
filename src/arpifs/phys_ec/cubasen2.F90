SUBROUTINE CUBASEN2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTENH,    PQENH,    PGEOH,    PAPH,&
 & PQHFL,    PAHFS,    PSSTRU,   PSSTRV,&
 & PTEN,     PQEN,     PQSEN,    PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      PUU,      PVU,&
 & pbuoh,    pwubase,  PLGLAC,   PQPRCV,&
 & KTYPE,    KLAB,     LDCUM,    LDSC,&
 & KCBOT,    KBOTSC,   KCTOP,    KSTUP  )  

!          THIS ROUTINE CALCULATES CLOUD BASE FIELDS
!          CLOUD BASE HEIGHT AND CLOUD TOP HEIGHT

!          P. LOPEZ   ECMWF  (01/2002)
!          Inspired from A. Pier Siebesma  (KNMI)
!          and C. Jakob (ECMWF) (01/2001) 

!          PURPOSE.
!          --------
!          TO PRODUCE CLOUD BASE AND CLOUD TOP VALUES FOR 
!          SIMPLIFIED CONVECTIVE PARAMETRIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTRN2*.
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

! not used at the moment because we want to use linear intepolation
! for fields on the half levels.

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

!    *PBUOH*       BUOYANCY ON HALF LEVELS                       M/S2
!    *PLGLAC*      FROZEN CLOUD WATER CONTENT                   KG/KG 
!    *PQPRCV*      CONVECTIVE PRECIPITATION CONTENT             KG/KG 

!          EXTERNALS
!          ---------
!          *CUADJTQ* FOR ADJUSTING T AND Q DUE TO CONDENSATION IN ASCENT
!          *CUPDRA*  FOR COMPUTING CHARACTERISTICS OF UPDRAFT

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RCPD, RETV, RD, RG
USE YOEVDF   , ONLY : RKAP
USE YOECUMF  , ONLY : LMFDUDV, LMFMID

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KLON! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KLEV! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KIDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KFDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KTDIA ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENH(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PQENH(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGEOH(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAPH(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PQHFL(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PAHFS(KLON,KLEV+1) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSSTRU(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSSTRV(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTEN(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PQEN(KLON,KLEV) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSEN(KLON,KLEV) 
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
INTEGER(KIND=JPIM),INTENT(OUT)   :: KTYPE(KLON) 
INTEGER(KIND=JPIM)               :: KLAB(KLON,KLEV) ! UNDETERMINED INTENT
LOGICAL                          :: LDCUM(KLON) ! UNDETERMINED INTENT
LOGICAL                          :: LDSC(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KCBOT(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KBOTSC(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KCTOP(KLON) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KSTUP(KLON) ! UNDETERMINED INTENT
!             LOCAL STORAGE
!             ----- -------

LOGICAL ::   LL_LDBASE(KLON),  LLGO_ON(KLON),  LLMID(KLON), LL_LDO_ASC

INTEGER(KIND=JPIM) :: IKSTART, JK, JL, IKB

REAL(KIND=JPRB)    :: ZSENH(KLON,KLEV+1),  ZSUH (KLON,KLEV),&
 & ZWU2H(KLON,KLEV)  

REAL(KIND=JPRB) :: ZRHO        ! DENSITY AT SURFACE            (KG/M^3) 
REAL(KIND=JPRB) :: ZUST        ! U_STAR                  (M/S)
REAL(KIND=JPRB) :: ZKHVFL    ! SURFACE BUOYANCY FLUX            (K M/S)
REAL(KIND=JPRB) :: ZWS        ! SIGMA_W            AT LOWEST MODEL HALFLEVEL    (M/S)
REAL(KIND=JPRB) :: ZQEXC        ! HUMIDITY    EXCESS AT LOWEST MODEL HALFLEVEL    (#)
REAL(KIND=JPRB) :: ZTEXC        ! TEMPERATURE EXCESS AT LOWEST MODEL HALFLEVEL    (K)
REAL(KIND=JPRB) :: ZTVENH    ! ENVIRONMENT VIRTUAL TEMPERATURE AT HALF LEVELS (K)  
REAL(KIND=JPRB) :: ZTVUH     ! UPDRAFT VIRTUAL TEMPERATURE AT HALF LEVELS     (K)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cupdra.intfb.h"

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!                  -------------------------------
!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUBASEN2',0,ZHOOK_HANDLE)
DO JL=KIDIA,KFDIA
  LLGO_ON(JL)=.FALSE.
  LLMID(JL)=.FALSE.
ENDDO
 
do jl=kidia,kfdia
  pwubase(jl)=0.0_JPRB
enddo

do jk=1,klev
  do jl=kidia,kfdia
    pbuoh(jl,jk)=0.0_JPRB
    pqprcv(jl,jk)=0.0_JPRB
    plglac(jl,jk)=0.0_JPRB
  enddo
enddo

!----------------------------------------------------------------------
!       -----------------------------------------------------------
!       1.1  PREPARE FIELDS ON HALF LEVELS BY LINEAR INTERPOLATION
!             OF SPECIFIC HUMIDITY AND STATIC ENERGY
!       -----------------------------------------------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    zsuh(jl,jk)=0.0_JPRB
    zwu2h(jl,jk)=0.0_JPRB
    zsenh(jl,jk) = rcpd*ptenh(jl,jk)+pgeoh(jl,jk)
  ENDDO
ENDDO

KCBOT  (:)  =-1      ! cloud base level for convection, (-1 if not found)
KSTUP  (:)  =-1      ! level at which the updraft starts (-1 if not found)
KBOTSC (:)  =-1      ! sc    base level for sc-clouds , (-1 if not found)
KCTOP  (:)  =-1      ! cloud top for convection (-1 if not found)
KTYPE  (:)  =0       ! convection type (0 if no convection)
LDCUM  (:)  =.FALSE. ! on exit: true if cloudbase=found
LDSC   (:)  =.FALSE. ! on exit: true if cloudbase=found
LL_LDBASE (:)  =.FALSE. ! on exit: true if cloudbase=found

DO JK=KLEV-1,3,-1

  IF (JK == KLEV-1) THEN

!        ---------------------------------------------------------
!        1.2    INITIALISE FIELDS AT LOWEST HALF MODEL LEVEL
!        ---------------------------------------------------------

    LL_LDO_ASC=.TRUE.

    DO JL=KIDIA,KFDIA
  
      ZRHO  = PAPH(JL,KLEV+1)/(RD*(PTEN(JL,KLEV)*(1.+RETV*PQEN(JL,KLEV))))

!LOP    ZUST  = MAX(SQRT(PSSTRU(JL)**2 + PSSTRV(JL)**2),REPUST)
      ZUST  = 0.1_JPRB

      ZKHVFL  = (PAHFS(JL,KLEV+1)/RCPD+&
       & RETV*PTEN(JL,KLEV)*PQHFL(JL,KLEV+1)&
       & )/ZRHO  
      ZWS          = 1.2_JPRB*(MAX(ZUST**3._JPRB &
       & - 1.5_JPRB*RKAP*ZKHVFL*PGEOH(JL,KLEV)/PTEN(JL,KLEV),0.0_JPRB)&
       & )**(1.0_JPRB/3._JPRB)  
      IF (ZWS  >  0.0_JPRB) THEN
        LLGO_ON(JL)  = .TRUE.
        KLAB(JL,KLEV)= 1
        ZTEXC = MAX(-1.5_JPRB*PAHFS(JL,KLEV+1)/(ZRHO*ZWS*RCPD),0.0_JPRB)
        ZQEXC = MAX(-1.5_JPRB*PQHFL(JL,KLEV+1)/(ZRHO*ZWS),0.0_JPRB)
        PQU (JL,KLEV) = PQENH(JL,KLEV) + ZQEXC
        ZSUH (JL,KLEV) = ZSENH(JL,KLEV) + RCPD*ZTEXC
        PTU (JL,KLEV) = (ZSENH(JL,KLEV)-PGEOH(JL,KLEV))/RCPD + ZTEXC
        ZWU2H(JL,KLEV) = ZWS*ZWS

!  determine buoyancy at lowest half level

        ZTVENH            = (1.0_JPRB+RETV*PQENH(JL,KLEV)) &
         & *(ZSENH(JL,KLEV)-PGEOH(JL,KLEV))/RCPD  
        ZTVUH             = (1.0_JPRB+RETV*PQU(JL,KLEV))*PTU(JL,KLEV)
        PBUOH(JL,KLEV) = (ZTVUH-ZTVENH)*RG/ZTVENH
      ELSE
        LLGO_ON(JL)=.FALSE.    ! non-convective point
      ENDIF
    ENDDO

  ELSEIF (LMFMID) THEN

!        -------------------------------------------------
!        1.3    CHECK FOR "MID-LEVEL" CONVECTION 
!               AND INITIALISE FIELDS BEFORE ASCENT 
!               (SIMPLIFIED SCHEME)
!        -------------------------------------------------
 
    LL_LDO_ASC=.TRUE.

    DO JL=KIDIA,KFDIA
 
      IF (.NOT.LDCUM(JL) .AND. PGEOH(JL,JK+1) < 1.5E+05_JPRB .AND.&
         & PQEN(JL,JK) > 0.8_JPRB*PQSEN(JL,JK) ) THEN  
 
        LLGO_ON(JL)=.TRUE.
        LLMID(JL)=.TRUE.
        KLAB(JL,JK+1)=1
 
        PTU(JL,JK+1)=PTEN(JL,JK)+(PGEO(JL,JK)-PGEOH(JL,JK+1))/RCPD
        PQU(JL,JK+1)=PQEN(JL,JK)
        ZSUH(JL,JK+1)=RCPD*PTU(JL,JK+1)+PGEOH(JL,JK+1)
        PLU(JL,JK+1)=0.0_JPRB
        ZWU2H(JL,JK+1)=1.0_JPRB
 
        IF(LMFDUDV) THEN
          PUU(JL,JK+1)=PUEN(JL,JK)
          PVU(JL,JK+1)=PVEN(JL,JK)
        ENDIF
 
!  determine buoyancy 
 
        ZTVENH = (1.0_JPRB+RETV*PQENH(JL,JK+1)) &
         & *(ZSENH(JL,JK+1)-PGEOH(JL,JK+1))/RCPD  
        ZTVUH = (1.0_JPRB+RETV*PQU(JL,JK+1))*PTU(JL,JK+1)
        PBUOH(JL,JK+1) = (ZTVUH-ZTVENH)*RG/ZTVENH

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

  IF (LL_LDO_ASC) THEN

    IKSTART=JK

    CALL CUPDRA &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IKSTART,  LLGO_ON,&
     & PQENH,    PGEOH,    PAPH,&
     & PQHFL,    PAHFS,&
     & PQEN,     PGEO,&
     & PUEN,     PVEN,&
     & PTU,      PQU,      PLU,      PUU,      PVU,&
     & ZSENH,    ZWU2H,    ZSUH,&
     & pbuoh,    pwubase,  PLGLAC,   PQPRCV,&
     & KLAB,     LDCUM,    LDSC,     KCBOT,&
     & KBOTSC,   KCTOP,    KSTUP  )  

    LL_LDO_ASC=.FALSE.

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
    PWUBASE(JL)=SQRT(MAX(ZWU2H(JL,IKB),0.0_JPRB))
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('CUBASEN2',1,ZHOOK_HANDLE)
END SUBROUTINE CUBASEN2
