SUBROUTINE CUBASEN2TL &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTENH5,   PQENH5,   PGEOH5,   PAPH5,&
 & PQHFL5,   PAHFS5,   PSSTRU5,  PSSTRV5,&
 & PTEN5,    PQEN5,    PQSEN5,   PGEO5,&
 & PUEN5,    PVEN5,&
 & PTU5,     PQU5,     PLU5,     PUU5,     PVU5,&
 & pbuoh5,   pwubase5, PLGLAC5,  PQPRCV5,&
 & KTYPE,    KLAB,     LDCUM,    LDSC,&
 & KCBOT,    KBOTSC,   KCTOP,    KSTUP,&
 & PTENH,    PQENH,    PGEOH,    PAPH,&
 & PQHFL,    PAHFS,    PSSTRU,   PSSTRV,&
 & PTEN,     PQEN,     PQSEN,    PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      PUU,      PVU,&
 & pbuoh,    pwubase,  PLGLAC,   PQPRCV )  

!          THIS ROUTINE CALCULATES CLOUD BASE FIELDS
!          CLOUD BASE HEIGHT AND CLOUD TOP HEIGHT
!          (TANGENT LINEAR VERSION)

!          P. LOPEZ    ECMWF   (05/2002) 
!          Inspired from A. Pier Siebesma  (KNMI)
!          and C. Jakob (ECMWF) (01/2001)

!          PURPOSE.
!          --------
!          TO PRODUCE CLOUD BASE AND CLOUD TOP VALUES FOR 
!          SIMPLIFIED CONVECTIVE PARAMETRIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTRN2TL*.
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
!          *CUADJTQSTL* FOR ADJUSTING T AND Q DUE TO CONDENSATION IN ASCENT
!          *CUPDRATL*   FOR COMPUTING CHARACTERISTICS OF UPDRAFT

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

LOGICAL ::   LL_LDBASE(KLON),  LLGO_ON(KLON),  LLMID(KLON), LL_LDO_ASC

INTEGER(KIND=JPIM) :: IKSTART, JK, JL, IKB

REAL(KIND=JPRB)    :: ZSENH5(KLON,KLEV+1),  ZSUH5(KLON,KLEV),&
 & ZWU2H5(KLON,KLEV)  
REAL(KIND=JPRB)    :: ZSENH(KLON,KLEV+1),   ZSUH(KLON,KLEV),&
 & ZWU2H(KLON,KLEV)  

REAL(KIND=JPRB) :: ZRHO        ! DENSITY AT SURFACE            (KG/M^3) 
REAL(KIND=JPRB) :: ZUST        ! U_STAR                  (M/S)
REAL(KIND=JPRB) :: ZKHVFL    ! SURFACE BUOYANCY FLUX            (K M/S)
REAL(KIND=JPRB) :: ZWS        ! SIGMA_W            AT LOWEST MODEL HALFLEVEL    (M/S)
REAL(KIND=JPRB) :: ZQEXC        ! HUMIDITY    EXCESS AT LOWEST MODEL HALFLEVEL    (#)
REAL(KIND=JPRB) :: ZTEXC        ! TEMPERATURE EXCESS AT LOWEST MODEL HALFLEVEL    (K)
REAL(KIND=JPRB) :: ZTVENH    ! ENVIRONMENT VIRTUAL TEMPERATURE AT HALF LEVELS (K)  
REAL(KIND=JPRB) :: ZTVUH     ! UPDRAFT VIRTUAL TEMPERATURE AT HALF LEVELS     (K)
REAL(KIND=JPRB) :: ZRHO5, ZUST5, ZKHVFL5, ZWS5, ZQEXC5, ZTEXC5,&
 & ZTVENH5,ZTVUH5,ZFACT3,ZFACT4,ZFACT5,&
 & ZFACT6,ZFACT7  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include  "cupdratl.intfb.h"

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!                  -------------------------------
!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUBASEN2TL',0,ZHOOK_HANDLE)
DO JL=KIDIA,KFDIA
  LLGO_ON(JL)=.FALSE.
  LLMID(JL)=.FALSE.
ENDDO
 
do jl=kidia,kfdia
  pwubase5(jl)=0.0_JPRB
  pwubase(jl)=0.0_JPRB
enddo

do jk=1,klev
  do jl=kidia,kfdia
    pbuoh5(jl,jk)=0.0_JPRB
    pbuoh(jl,jk)=0.0_JPRB
    pqprcv5(jl,jk)=0.0_JPRB
    pqprcv(jl,jk)=0.0_JPRB
    plglac5(jl,jk)=0.0_JPRB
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
    zsuh5(jl,jk) =0.0_JPRB
    zsuh(jl,jk)  =0.0_JPRB
    zwu2h5(jl,jk)=0.0_JPRB
    zwu2h(jl,jk) =0.0_JPRB
    zsenh5(jl,jk)= rcpd*ptenh5(jl,jk)+pgeoh5(jl,jk)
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
  
      ZRHO5 = PAPH5(JL,KLEV+1)/(RD*(PTEN5(JL,KLEV)*(1.0_JPRB+RETV*PQEN5(JL,KLEV))))
      ZRHO  = ZRHO5 * ( PAPH(JL,KLEV+1)/PAPH5(JL,KLEV+1) &
       & - PTEN(JL,KLEV)/PTEN5(JL,KLEV) &
       & - RETV*PQEN(JL,KLEV)/(1.0_JPRB+RETV*PQEN5(JL,KLEV)) )  

!LOP    ZSQRTUV5=SQRT(PSSTRU5(JL)**2 + PSSTRV5(JL)**2)
!LOP    IF (ZSQRTUV5 > REPUST) THEN
!LOP      ZUST5 = ZSQRTUV5
!LOP      ZUST = (PSSTRU(JL)*PSSTRU5(JL)+PSSTRV(JL)*PSSTRV5(JL))/ZUST5
!LOP    ELSE
!LOP      ZUST5 = REPUST
!LOP      ZUST = _ZERO_
!LOP    ENDIF
      ZUST5 = 0.1_JPRB
      ZUST = 0.0_JPRB

      ZKHVFL5 = (PAHFS5(JL,KLEV+1)/RCPD &
       & + RETV*PTEN5(JL,KLEV)*PQHFL5(JL,KLEV+1))/ZRHO5  
      ZKHVFL  = (PAHFS(JL,KLEV+1)/RCPD &
       & + RETV*(PTEN(JL,KLEV)*PQHFL5(JL,KLEV+1) &
       & + PTEN5(JL,KLEV)*PQHFL(JL,KLEV+1)) &
       & - ZKHVFL5*ZRHO) / ZRHO5  

      ZFACT3 = ZUST5**3._JPRB &
       & - 1.5_JPRB*RKAP*ZKHVFL5*PGEOH5(JL,KLEV)/PTEN5(JL,KLEV)  
      ZWS5  = 1.2_JPRB * MAX(ZFACT3,0.0_JPRB)**(1.0_JPRB/3._JPRB)
      IF (ZFACT3 > 0.0_JPRB) THEN
        ZFACT7=1.0_JPRB/(ZWS5*ZWS5)
        ZFACT6=1.728_JPRB*0.5_JPRB*RKAP/PTEN5(JL,KLEV)*ZFACT7
        ZWS = 1.728_JPRB * ZFACT7 * ( ZUST*ZUST5*ZUST5 ) &
         & - ZFACT6 * (ZKHVFL*PGEOH5(JL,KLEV) &
         & + ZKHVFL5*PGEOH(JL,KLEV)-ZKHVFL5*PGEOH5(JL,KLEV)*PTEN(JL,KLEV) &
         & / PTEN5(JL,KLEV))  
! Reduce perturbation of w* if required
        IF (LREGCV .AND. ABS(ZWS5) < 0.5_JPRB) THEN
!LOP          ZWS = ZWS*0.35_JPRB
          ZWS = 0.0_JPRB
        ENDIF
      ELSE
        ZWS = 0.0_JPRB
      ENDIF

      IF (ZWS5  >  0.0_JPRB) THEN
        LLGO_ON(JL)  = .TRUE.
        KLAB(JL,KLEV)= 1
        ZFACT4=-1.5_JPRB*PAHFS5(JL,KLEV+1)/(ZRHO5*ZWS5*RCPD)
        ZTEXC5 = MAX(ZFACT4,0.0_JPRB)
        IF (ZFACT4 > 0.0_JPRB) THEN
          ZTEXC = ZFACT4*(PAHFS(JL,KLEV+1)/PAHFS5(JL,KLEV+1) &
           & - ZRHO/ZRHO5 - ZWS/ZWS5)   
        ELSE
          ZTEXC = 0.0_JPRB
        ENDIF
        ZFACT5=-1.5_JPRB*PQHFL5(JL,KLEV+1)/(ZRHO5*ZWS5)
        ZQEXC5 = MAX(ZFACT5,0.0_JPRB)
        IF (ZFACT5 > 0.0_JPRB) THEN
          ZQEXC = ZFACT5*(PQHFL(JL,KLEV+1)/PQHFL5(JL,KLEV+1) &
           & - ZRHO/ZRHO5 - ZWS/ZWS5)   
        ELSE
          ZQEXC = 0.0_JPRB
        ENDIF
        PQU5(JL,KLEV) = PQENH5(JL,KLEV) + ZQEXC5
        PQU (JL,KLEV) = PQENH(JL,KLEV)  + ZQEXC
        ZSUH5(JL,KLEV)= ZSENH5(JL,KLEV) + RCPD*ZTEXC5
        ZSUH (JL,KLEV)= ZSENH(JL,KLEV)  + RCPD*ZTEXC
        PTU5(JL,KLEV) = (ZSENH5(JL,KLEV)-PGEOH5(JL,KLEV))/RCPD + ZTEXC5
        PTU (JL,KLEV) = (ZSENH(JL,KLEV)-PGEOH(JL,KLEV))/RCPD + ZTEXC
        ZWU2H5(JL,KLEV)= ZWS5*ZWS5
        ZWU2H(JL,KLEV) = 2.0_JPRB*ZWS*ZWS5

!  determine buoyancy at lowest half level

        ZTVENH5=(1.0_JPRB+RETV*PQENH5(JL,KLEV)) &
         & * (ZSENH5(JL,KLEV)-PGEOH5(JL,KLEV))/RCPD  
        ZTVENH=(RETV*PQENH(JL,KLEV)*(ZSENH5(JL,KLEV)-PGEOH5(JL,KLEV)) &
         & + (1.0_JPRB+RETV*PQENH5(JL,KLEV))*(ZSENH(JL,KLEV)-PGEOH(JL,KLEV))) &
         & / RCPD  
        ZTVUH5 = (1.0_JPRB+RETV*PQU5(JL,KLEV))*PTU5(JL,KLEV)
        ZTVUH  = RETV*PQU(JL,KLEV)*PTU5(JL,KLEV) &
         & + (1.0_JPRB+RETV*PQU5(JL,KLEV))*PTU(JL,KLEV)  
        PBUOH5(JL,KLEV) = (ZTVUH5-ZTVENH5)*RG/ZTVENH5
        PBUOH(JL,KLEV) = RG*(ZTVUH*ZTVENH5-ZTVUH5*ZTVENH)/(ZTVENH5**2)

! Reduce buoyancy perturbation if required
        IF (LREGCV) THEN
          PBUOH(JL,KLEV) = PBUOH(JL,KLEV)*0.35_JPRB
        ENDIF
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
 
      IF (.NOT.LDCUM(JL) .AND. PGEOH5(JL,JK+1) < 1.5E+05_JPRB .AND.&
         & PQEN5(JL,JK) > 0.8_JPRB*PQSEN5(JL,JK) ) THEN  
 
        LLGO_ON(JL)=.TRUE.
        LLMID(JL)=.TRUE.
        KLAB(JL,JK+1)=1
 
        PTU5(JL,JK+1)=PTEN5(JL,JK)+(PGEO5(JL,JK)-PGEOH5(JL,JK+1))/RCPD
        PTU(JL,JK+1)=PTEN(JL,JK)+(PGEO(JL,JK)-PGEOH(JL,JK+1))/RCPD
        PQU5(JL,JK+1)=PQEN5(JL,JK)
        PQU(JL,JK+1)=PQEN(JL,JK)
        ZSUH5(JL,JK+1)=RCPD*PTU5(JL,JK+1)+PGEOH5(JL,JK+1)
        ZSUH(JL,JK+1)=RCPD*PTU(JL,JK+1)+PGEOH(JL,JK+1)
        PLU5(JL,JK+1)=0.0_JPRB
        PLU(JL,JK+1)=0.0_JPRB
        ZWU2H5(JL,JK+1)=1.0_JPRB
        ZWU2H(JL,JK+1)=0.0_JPRB
 
        IF(LMFDUDV) THEN
          PUU5(JL,JK+1)=PUEN5(JL,JK)
          PUU (JL,JK+1)=PUEN (JL,JK)
          PVU5(JL,JK+1)=PVEN5(JL,JK)
          PVU (JL,JK+1)=PVEN (JL,JK)
        ENDIF
 
!  determine buoyancy 
 
        ZTVENH5 = (1.0_JPRB+RETV*PQENH5(JL,JK+1)) &
         & *(ZSENH5(JL,JK+1)-PGEOH5(JL,JK+1))/RCPD  
        ZTVENH = ( RETV*PQENH(JL,JK+1)*(ZSENH5(JL,JK+1)-PGEOH5(JL,JK+1)) &
         & + (1.0_JPRB+RETV*PQENH5(JL,JK+1)) &
         & * (ZSENH(JL,JK+1)-PGEOH(JL,JK+1)) )/RCPD  
        ZTVUH5 = (1.0_JPRB+RETV*PQU5(JL,JK+1))*PTU5(JL,JK+1)
        ZTVUH = RETV*PQU(JL,JK+1)*PTU5(JL,JK+1) &
         & + (1.0_JPRB+RETV*PQU5(JL,JK+1))*PTU(JL,JK+1)  
        PBUOH5(JL,JK+1) = (ZTVUH5-ZTVENH5)*RG/ZTVENH5
        PBUOH(JL,JK+1) = RG*(ZTVUH*ZTVENH5-ZTVUH5*ZTVENH)/(ZTVENH5**2)

! Reduce buoyancy perturbation if required
        IF (LREGCV) THEN
          PBUOH(JL,JK+1) = PBUOH(JL,JK+1)*0.35_JPRB
        ENDIF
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

    CALL CUPDRATL &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IKSTART,  LLGO_ON,&
     & PQENH5,   PGEOH5,   PAPH5,&
     & PQHFL5,   PAHFS5,&
     & PQEN5,    PGEO5,&
     & PUEN5,    PVEN5,&
     & PTU5,     PQU5,     PLU5,     PUU5,      PVU5,&
     & ZSENH5,   ZWU2H5,   ZSUH5,&
     & pbuoh5,   pwubase5, PLGLAC5,  PQPRCV5,&
     & KLAB,     LDCUM,    LDSC,     KCBOT,&
     & KBOTSC,   KCTOP,    KSTUP,&
     & PQENH,    PGEOH,    PAPH,&
     & PQHFL,    PAHFS,&
     & PQEN,     PGEO,&
     & PUEN,     PVEN,&
     & PTU,      PQU,      PLU,      PUU,      PVU,&
     & ZSENH,    ZWU2H,    ZSUH,&
     & pbuoh,    pwubase,  PLGLAC,   PQPRCV )  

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
    IF (ZWU2H5(JL,IKB) > 0.0_JPRB) THEN 
      PWUBASE5(JL)=SQRT(ZWU2H5(JL,IKB))
      PWUBASE (JL)=0.5_JPRB*ZWU2H(JL,IKB)/PWUBASE5(JL)
    ELSE
      PWUBASE5(JL)=0.0_JPRB
      PWUBASE (JL)=0.0_JPRB
    ENDIF 
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('CUBASEN2TL',1,ZHOOK_HANDLE)
END SUBROUTINE CUBASEN2TL
