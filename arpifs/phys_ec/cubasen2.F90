SUBROUTINE CUBASEN2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & LDRAIN,   LDCVOPT,&
 & PTENH,    PQENH,    PGEOH,    PAPH,&
 & PQHFL,    PAHFS,    PSSTRU,   PSSTRV,&
 & PTEN,     PQEN,     PQSEN,    PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      PUU,      PVU,&
 & PBUOH,    PWUBASE,  PLGLAC,   PQPRCV,&
 & KTYPE,    KLAB,     LDCUM,    LDSC,&
 & KCBOT,    KBOTSC,   KCTOP,    KSTUP,&
 & PTU5,     PQU5,     PUU5,     PVU5,&
 & PBUOH5,   PWU2H5,   PSUH5,    PWU2H15,&
 & PTVENH5,  PTVUH5,   PSUH25,   PQU25,&
 & PFACT35,  PFACT45,  PFACT55,  PWS5,&   
 & PKHVFL5,  PUST5,    PWUBASE5, PWORK15,  PWORK15T,&  
 & KCBOT5,   KLAB5,    LDCUM5,   LDTEST15,&
 & LDGO_ON5, LDMIDTEST5 )  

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
!          LIFT SURFACE AIR DRY-ADIABATICALLY TO CLOUD TOP.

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
!                  WITH A NON-ZERO CLOUD UPDRAFT.
!    *KBOTSC*      CLOUD BASE LEVEL OF BL-CLOUDS

!    OUTPUT PARAMETERS (REAL):

!    *PBUOH*       BUOYANCY ON HALF LEVELS                       M/S2
!    *PLGLAC*      FROZEN CLOUD WATER CONTENT                   KG/KG 
!    *PQPRCV*      CONVECTIVE PRECIPITATION CONTENT             KG/KG 

!          EXTERNALS
!          ---------
!          *CUPDRA*  FOR COMPUTING CHARACTERISTICS OF UPDRAFT

!          MODIFICATIONS
!          -------------
!          P.Lopez      01-Oct-2005 New version of linearized convection
!          P. Lopez     11-01-2007  Added LDRAIN switch       
!          P.Lopez      11-Apr-2007 Optimization (LDCVOPT)

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RCPD, RETV, RD, RG
USE YOEVDF   , ONLY : RKAP
USE YOECUMF2 , ONLY : LMFDUDV2, LMFMID2, RDEPTHS2, NJKT12

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KLON! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KLEV! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KIDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KFDIA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KTDIA ! UNDETERMINED INTENT
LOGICAL           ,INTENT(IN)    :: LDRAIN 
LOGICAL           ,INTENT(IN)    :: LDCVOPT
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
! arrays for optimization (storage of trajectory for adjoint)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTU5   (KLON,KLEV)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQU5   (KLON,KLEV)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUU5   (KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVU5   (KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBUOH5 (KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWU2H5 (KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSUH5  (KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWU2H15(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTVENH5(KLON,KLEV)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTVUH5 (KLON,KLEV)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSUH25 (KLON,KLEV)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQU25  (KLON,KLEV)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFACT35(KLON)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFACT45(KLON)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFACT55(KLON)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWS5   (KLON)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKHVFL5(KLON)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUST5  (KLON)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWUBASE5(KLON)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWORK15(KLON,KLEV)    
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWORK15T(KLON,3,KLEV)    
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCBOT5 (KLON)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLAB5  (KLON,KLEV)
LOGICAL           ,INTENT(OUT)   :: LDCUM5 (KLON)
LOGICAL           ,INTENT(OUT)   :: LDTEST15(KLON,KLEV)
LOGICAL           ,INTENT(OUT)   :: LDGO_ON5(KLON,KLEV)
LOGICAL           ,INTENT(OUT)   :: LDMIDTEST5(KLON,KLEV)

!             LOCAL STORAGE
!             ----- -------

LOGICAL ::   LLGO_ON(KLON),  LLMID(KLON), LL_LDO_ASC

INTEGER(KIND=JPIM) :: IKSTART, JK, JL, IKB, JKK, JKT1

REAL(KIND=JPRB)    :: ZSENH(KLON,KLEV+1),  ZSUH(KLON,KLEV),&
                    & ZWU2H(KLON,KLEV)  

REAL(KIND=JPRB)     :: ZTU(KLON,KLEV) 
REAL(KIND=JPRB)     :: ZQU(KLON,KLEV) 
REAL(KIND=JPRB)     :: ZLU(KLON,KLEV) 
REAL(KIND=JPRB)     :: ZUU(KLON,KLEV) 
REAL(KIND=JPRB)     :: ZVU(KLON,KLEV) 
REAL(KIND=JPRB)     :: ZBUOH(KLON,KLEV) 
REAL(KIND=JPRB)     :: ZLGLAC(KLON,KLEV) 
REAL(KIND=JPRB)     :: ZQPRCV(KLON,KLEV)
REAL(KIND=JPRB)     :: ZZWU2H(KLON,KLEV)
REAL(KIND=JPRB)     :: ZZSUH(KLON,KLEV) 
INTEGER(KIND=JPIM)  :: ILAB(KLON,KLEV) 
INTEGER(KIND=JPIM)  :: ICBOT(KLON) 
INTEGER(KIND=JPIM)  :: IBOTSC(KLON) 
INTEGER(KIND=JPIM)  :: ICTOP(KLON) 
INTEGER(KIND=JPIM)  :: ISTUP(KLON)
LOGICAL             :: LLCUM(KLON) 
LOGICAL             :: LLSC(KLON) 
LOGICAL             :: LLFOUND_CV(KLON) 

REAL(KIND=JPRB)     :: ZTU0(KLON,KLEV)
REAL(KIND=JPRB)     :: ZQU0(KLON,KLEV)
REAL(KIND=JPRB)     :: ZUU0(KLON,KLEV)
REAL(KIND=JPRB)     :: ZVU0(KLON,KLEV)

REAL(KIND=JPRB) :: ZDEPTH    ! Convective depth
REAL(KIND=JPRB) :: ZRHO      ! DENSITY AT SURFACE                             (KG/M3) 
REAL(KIND=JPRB) :: ZUST      ! U_STAR                                         (M/S)
REAL(KIND=JPRB) :: ZKHVFL    ! SURFACE BUOYANCY FLUX                          (K M/S)
REAL(KIND=JPRB) :: ZWS       ! SIGMA_W            AT LOWEST MODEL HALFLEVEL   (M/S)
REAL(KIND=JPRB) :: ZQEXC     ! HUMIDITY    EXCESS AT LOWEST MODEL HALFLEVEL   (KG/KG)
REAL(KIND=JPRB) :: ZTEXC     ! TEMPERATURE EXCESS AT LOWEST MODEL HALFLEVEL   (K)
REAL(KIND=JPRB) :: ZTVENH    ! ENVIRONMENT VIRTUAL TEMPERATURE AT HALF LEVELS (K)  
REAL(KIND=JPRB) :: ZTVUH     ! UPDRAFT VIRTUAL TEMPERATURE AT HALF LEVELS     (K)
REAL(KIND=JPRB) :: ZWORK1, ZWORK2, ZRCPD, ZFACT3, ZFACT4, ZFACT5
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL         :: LLTEST1

#include "cupdra.intfb.h"

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!                  -------------------------------
!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUBASEN2',0,ZHOOK_HANDLE)

JKT1=NJKT12
ZRCPD=1.0_JPRB/RCPD

DO JL=KIDIA,KFDIA
  LLGO_ON(JL)=.FALSE.
  LLMID(JL)=.FALSE.
ENDDO
 
DO JL=KIDIA,KFDIA
  PWUBASE(JL)=0.0_JPRB
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PBUOH(JL,JK)=0.0_JPRB
    PQPRCV(JL,JK)=0.0_JPRB
    PLGLAC(JL,JK)=0.0_JPRB   
  ENDDO
ENDDO

!----------------------------------------------------------------------
!       -----------------------------------------------------------
!       1.1  PREPARE FIELDS ON HALF LEVELS BY LINEAR INTERPOLATION
!             OF SPECIFIC HUMIDITY AND STATIC ENERGY
!       -----------------------------------------------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZSUH(JL,JK)=0.0_JPRB
    ZWU2H(JL,JK)=0.0_JPRB 
    ZSENH(JL,JK)=RCPD*PTENH(JL,JK)+PGEOH(JL,JK)
    ZTU0(JL,JK)=PTU(JL,JK)
    ZQU0(JL,JK)=PQU(JL,JK)
    ZUU0(JL,JK)=PUU(JL,JK)
    ZVU0(JL,JK)=PVU(JL,JK)
  ENDDO
ENDDO

! Initialize trajectory arrays (to be used in adjoint)
IF (LDCVOPT) THEN
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      LDTEST15(JL,JK)=.FALSE.
      LDMIDTEST5(JL,JK)=.FALSE.
      LDGO_ON5(JL,JK)=.FALSE.
    ENDDO
  ENDDO
  DO JL=KIDIA,KFDIA
    LDCUM5(JL)=.FALSE.
  ENDDO
ENDIF

KCBOT  (:)  =-1      ! cloud base level for convection, (-1 if not found)
KSTUP  (:)  =-1      ! level at which the updraft starts (-1 if not found)
KBOTSC (:)  =-1      ! sc    base level for sc-clouds , (-1 if not found)
KCTOP  (:)  =-1      ! cloud top for convection (-1 if not found)
KTYPE  (:)  =0       ! convection type (0 if no convection)
LDCUM  (:)  =.FALSE. ! on exit: true if cloudbase=found
LDSC   (:)  =.FALSE. ! on exit: true if cloudbase=found

LLFOUND_CV(:)=.FALSE.

DO JK=KLEV-1,JKT1,-1

! Initialize local arrays
  ICBOT(:)=-1
  ISTUP(:)=-1
  IBOTSC(:)=-1
  ICTOP(:)=-1
  LLCUM(:)=.FALSE.
  LLSC(:)=.FALSE.
  
  DO JKK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZBUOH (JL,JKK)=0.0_JPRB
      ZQPRCV(JL,JKK)=0.0_JPRB
      ZLGLAC(JL,JKK)=0.0_JPRB  
    ENDDO
  ENDDO
  DO JKK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZTU   (JL,JKK)=ZTU0(JL,JKK)
      ZQU   (JL,JKK)=ZQU0(JL,JKK)
      ZUU   (JL,JKK)=ZUU0(JL,JKK)
      ZVU   (JL,JKK)=ZVU0(JL,JKK)
    ENDDO
  ENDDO
  DO JKK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZLU   (JL,JKK)=0.0_JPRB
      ZZWU2H(JL,JKK)=0.0_JPRB
      ZZSUH (JL,JKK)=0.0_JPRB
    ENDDO
  ENDDO

  IF (JK == KLEV-1) THEN

!        ---------------------------------------------------------
!        1.2    INITIALISE FIELDS AT LOWEST HALF MODEL LEVEL
!        ---------------------------------------------------------

!LOP    LL_LDO_ASC=.TRUE.

    DO JL=KIDIA,KFDIA
  
      ZRHO  = PAPH(JL,KLEV+1)/(RD*(PTEN(JL,KLEV)*(1.+RETV*PQEN(JL,KLEV))))

!LOP      ZUST  = MAX(SQRT(PSSTRU(JL)**2 + PSSTRV(JL)**2),ZREPUST)
      ZUST  = 0.1_JPRB

      ZKHVFL  = (PAHFS(JL,KLEV+1)*ZRCPD+&
       & RETV*PTEN(JL,KLEV)*PQHFL(JL,KLEV+1)&
       & )/ZRHO  
      ZFACT3 = ZUST**3 - 1.5_JPRB*RKAP*ZKHVFL*PGEOH(JL,KLEV)/PTEN(JL,KLEV)  
      ZWS = 1.2_JPRB * MAX(ZFACT3,0.0_JPRB)**(1.0_JPRB/3._JPRB)
! Store trajectory for adjoint (to save time in CUBASEN2AD)
      IF (LDCVOPT) THEN 
        PUST5(JL) = ZUST
        PKHVFL5(JL) = ZKHVFL
        PFACT35(JL) = ZFACT3
        PWS5(JL) = ZWS
      ENDIF

      IF (ZKHVFL < 0.0_JPRB) THEN
        LLGO_ON(JL)  = .TRUE.
        ILAB(JL,KLEV)= 1
        ZFACT4 = -1.5_JPRB*PAHFS(JL,KLEV+1)/(ZRHO*ZWS*RCPD)
        ZTEXC = MAX(ZFACT4,0.0_JPRB)
        ZFACT5 = -1.5_JPRB*PQHFL(JL,KLEV+1)/(ZRHO*ZWS)
        ZQEXC = MAX(ZFACT5,0.0_JPRB)
        ZQU (JL,KLEV) = PQENH(JL,KLEV) + ZQEXC
        ZZSUH (JL,KLEV) = ZSENH(JL,KLEV) + RCPD*ZTEXC
        ZTU (JL,KLEV) = (ZSENH(JL,KLEV)-PGEOH(JL,KLEV))*ZRCPD + ZTEXC
        ZZWU2H(JL,KLEV) = ZWS*ZWS

!  determine buoyancy at lowest half level

        ZTVENH = (1.0_JPRB+RETV*PQENH(JL,KLEV)) &
         & *(ZSENH(JL,KLEV)-PGEOH(JL,KLEV))*ZRCPD  
        ZTVUH = (1.0_JPRB+RETV*ZQU(JL,KLEV))*ZTU(JL,KLEV)
        ZBUOH(JL,KLEV) = (ZTVUH-ZTVENH)*RG/ZTVENH

! Store trajectory for adjoint (to save time in CUBASEN2AD)
        IF (LDCVOPT) THEN
          PFACT45(JL) = ZFACT4
          PFACT55(JL) = ZFACT5
          PTVENH5(JL,JK) = ZTVENH
          PTVUH5(JL,JK) = ZTVUH
        ENDIF
      ELSE
        LLGO_ON(JL)=.FALSE.    ! non-convective point
      ENDIF
    ENDDO

  ELSE

!        -------------------------------------------------
!        1.3    CHECK FOR "MID-LEVEL" CONVECTION 
!               AND INITIALISE FIELDS BEFORE ASCENT 
!               (SIMPLIFIED SCHEME)
!        -------------------------------------------------
 
!LOP    LL_LDO_ASC=.TRUE.

    DO JL=KIDIA,KFDIA
      
      LLTEST1 = .NOT.LLFOUND_CV(JL) .AND. PGEOH(JL,JK+1) < 1.5E+05_JPRB 
! Store trajectory for adjoint (to save time in CUBASEN2AD)
      IF (LDCVOPT) LDMIDTEST5(JL,JK)=LLTEST1

      IF (LLTEST1) THEN
      
        LLGO_ON(JL)=.TRUE.
	
        ZTEXC=0.2_JPRB
        ZQEXC=1.E-04_JPRB
        ZQU (JL,JK+1)=PQENH(JL,JK+1) + ZQEXC
        ZZSUH (JL,JK+1)=ZSENH(JL,JK+1) + RCPD*ZTEXC
        ZTU (JL,JK+1)=(ZSENH(JL,JK+1)-PGEOH(JL,JK+1))*ZRCPD + ZTEXC
        ZLU (JL,JK+1)=0.0_JPRB
        ZZWU2H(JL,JK+1)=1.0_JPRB
        ILAB(JL,JK+1)=1

! construct mixed layer for parcels emanating in lowest 60 hPa
        IF (PAPH(JL,KLEV+1)-PAPH(JL,JK)<60.E2_JPRB) THEN
          ZQU(JL,JK+1)  =0.0_JPRB
          ZZSUH(JL,JK+1)=0.0_JPRB
          ZWORK1        =0.0_JPRB
          DO JKK=JK+2,JK,-1
! Store trajectory for adjoint (to save time in CUBASEN2AD)
            IF (LDCVOPT) PWORK15T(JL,JKK-JK+1,JK)= ZWORK1
            IF( ZWORK1 < 50.E2_JPRB ) THEN
              ZWORK2=PAPH(JL,JKK)-PAPH(JL,JKK-1)
              ZWORK1        =ZWORK1+ZWORK2
              ZQU(JL,JK+1)  =ZQU(JL,JK+1) +PQENH(JL,JKK)*ZWORK2
              ZZSUH(JL,JK+1)=ZZSUH(JL,JK+1)+ZSENH(JL,JKK)*ZWORK2
            ENDIF
          ENDDO
! Store trajectory for adjoint (to save time in CUBASEN2AD)
          IF (LDCVOPT) THEN
            PSUH25(JL,JK) = ZZSUH(JL,JK+1)
            PQU25(JL,JK) = ZQU(JL,JK+1)
            PWORK15(JL,JK) = ZWORK1
          ENDIF
          ZQU(JL,JK+1)  =ZQU(JL,JK+1)/ZWORK1+ZQEXC
          ZZSUH(JL,JK+1)=ZZSUH(JL,JK+1)/ZWORK1+RCPD*ZTEXC
          ZTU(JL,JK+1)  =(ZZSUH(JL,JK+1)-PGEOH(JL,JK+1))*ZRCPD+ZTEXC
        ENDIF  
      
        IF(LMFDUDV2) THEN
          ZUU(JL,JK+1)=PUEN(JL,JK)
          ZVU(JL,JK+1)=PVEN(JL,JK)
        ENDIF
 
!  determine buoyancy 
 
        ZTVENH = (1.0_JPRB+RETV*PQENH(JL,JK+1)) &
         & *(ZSENH(JL,JK+1)-PGEOH(JL,JK+1))*ZRCPD  
        ZTVUH = (1.0_JPRB+RETV*ZQU(JL,JK+1))*ZTU(JL,JK+1)
        ZBUOH(JL,JK+1) = (ZTVUH-ZTVENH)*RG/ZTVENH

! Store trajectory for adjoint (to save time in CUBASEN2AD)
        IF (LDCVOPT) THEN
          PTVENH5(JL,JK) = ZTVENH
          PTVUH5(JL,JK) = ZTVUH
        ENDIF
      ELSE
        LLGO_ON(JL)=.FALSE.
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

!LOP  IF (LL_LDO_ASC) THEN

    IKSTART=JK

! Store trajectory for adjoint (to save time in CUBASEN2AD)
    IF (LDCVOPT) THEN
      KLAB5(:,JK) = ILAB(:,IKSTART+1)
      PTU5(:,JK)  = ZTU(:,IKSTART+1) 
      PQU5(:,JK)  = ZQU(:,IKSTART+1) 
      PSUH5(:,JK) = ZZSUH(:,IKSTART+1) 
      PWU2H5(:,JK)= ZZWU2H(:,IKSTART+1) 
      PUU5(:,JK)  = ZUU(:,IKSTART+1)
      PVU5(:,JK)  = ZVU(:,IKSTART+1)
      PBUOH5(:,JK)= ZBUOH(:,IKSTART+1)
      LDGO_ON5(:,JK)=LLGO_ON(:)
    ENDIF

    CALL CUPDRA &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IKSTART,  LLGO_ON,  LDRAIN,&
     & PQENH,    PGEOH,    PAPH,     PGEO,&
     & PUEN,     PVEN,&
     & ZTU,      ZQU,      ZLU,      ZUU,      ZVU,&
     & ZSENH,    ZZWU2H,   ZZSUH,&
     & ZBUOH,    ZLGLAC,   ZQPRCV,&
     & ILAB,     LLCUM,    LLSC,     ICBOT,&
     & IBOTSC,   ICTOP,    ISTUP  )  

    DO JL=KIDIA,KFDIA
      IF (LLCUM(JL)) THEN
        ZDEPTH=(PAPH(JL,ICBOT(JL))-PAPH(JL,ICTOP(JL)))
        LLTEST1=(IKSTART == KLEV-1 .AND. ZDEPTH <  RDEPTHS2) .OR. &
              & (IKSTART  < KLEV-1 .AND. ZDEPTH >= RDEPTHS2)
! Store trajectory for adjoint (to save time in CUBASEN2AD)
        IF (LDCVOPT) LDTEST15(JL,JK)=LLTEST1
        IF (LLTEST1) THEN
          DO JKK=1,KLEV
            PTU(JL,JKK)=ZTU(JL,JKK)
            PQU(JL,JKK)=ZQU(JL,JKK)
            PLU(JL,JKK)=ZLU(JL,JKK)
            PUU(JL,JKK)=ZUU(JL,JKK)
            PVU(JL,JKK)=ZVU(JL,JKK)
            ZWU2H(JL,JKK)=ZZWU2H(JL,JKK)
            ZSUH(JL,JKK)=ZZSUH(JL,JKK)
            PBUOH(JL,JKK)=ZBUOH(JL,JKK)
            PLGLAC(JL,JKK)=ZLGLAC(JL,JKK)
            PQPRCV(JL,JKK)=ZQPRCV(JL,JKK)
            KLAB(JL,JKK)=ILAB(JL,JKK)
          ENDDO
          LDCUM(JL)=LLCUM(JL)
          LDSC(JL)=LLSC(JL)
          KCBOT(JL)=ICBOT(JL)
          KBOTSC(JL)=IBOTSC(JL)
          KCTOP(JL)=ICTOP(JL)
          KSTUP(JL)=ISTUP(JL)
          IF (IKSTART < KLEV-1) LLFOUND_CV(JL)=.TRUE.         
        ENDIF
      ENDIF
    ENDDO

!LOP    LL_LDO_ASC=.FALSE.

!LOP  ENDIF

ENDDO

!----------------------------------------------------------------------

! Set flag for mid-level convection in simplified scheme

IF (LMFMID2) THEN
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

! Store trajectory for adjoint (to save time in CUBASEN2AD)
IF (LDCVOPT) THEN
  DO JL=KIDIA,KFDIA
    IF (LDCUM(JL)) THEN
      IKB=KCBOT(JL)
      PWU2H15(JL)=ZWU2H(JL,IKB)
      PWUBASE5(JL)=PWUBASE(JL)
    ENDIF
    KCBOT5(JL)=KCBOT(JL)
    LDCUM5(JL)=LDCUM(JL)
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('CUBASEN2',1,ZHOOK_HANDLE)
END SUBROUTINE CUBASEN2
