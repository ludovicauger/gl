SUBROUTINE CUASCN2AD &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTSPHY,   PQENH5,   PTENQ5,&
 & PGEO5,    PGEOH5,   PAP5,     PAPH5,   PQPRCV5,&
 & PBUOH5,   PWUBASE5, LDCUM,    KTYPE,&
 & PTU5,     PQU5,     PLU5,&
 & PMFU5,    PMFUB5,&
 & PMFUS5,   PMFUQ5,   PMFUL5,   PLUDE5,   PDMFUP5,&
 & KCBOT,    KCTOP,    KSTUP,&
 & PQENH,    PTENQ,&
 & PMFUDE_RATE5,&
 & PGEO,     PGEOH,    PQPRCV,&
 & PBUOH,    PWUBASE,&
 & PTU,      PQU,      PLU,&
 & PMFU,     PMFUB,&
 & PMFUS,    PMFUQ,    PMFUL,    PLUDE,    PDMFUP, &
 & PMFUDE_RATE )  

!          THIS ROUTINE DOES THE CALCULATIONS OF THE MASS-FLUX PROFILE
!          FOR THE SIMPLIFIED CUMULUS PARAMETERIZATION (ADJOINT VERSION)

!          P.LOPEZ           E.C.M.W.F.     August 2002

!          PURPOSE.
!          --------
!          TO PRODUCE MASS-FLUX PROFILE FOR SIMPLIFIED 
!          CONVECTIVE PARAMETRIZATION 

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUMASTRN2AD*.

!          METHOD.
!          --------

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL
!    *KSTUP*        LEVEL AT WHICH THE UPDRAFT STARTS 

!    *PTSPHY*       PHYSICS TIMESTEP
!    *PQENH5*       SPECIFIC HUMIDITY ON HALF LEVELS            (Trajectory)
!    *PTENQ5*       SPECIFIC HUMIDITY TENDENCY                  (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                (Trajectory)
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                 (Trajectory)
!    *PAP5*         PROVISIONAL PRESSURE ON FULL LEVELS         (Trajectory)
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS         (Trajectory)
!    *PQPRCV5*      CONVECTIVE PRECIPITATION CONTENT            (Trajectory)
!    *PBUOH5*       BUOYANCY ON HALF-LEVELS                     (Trajectory)
!    *PWUBASE5*     UPDRAUGHT VELOCITY AT CLOUD BASE            (Trajectory)
!    *PTU5*         TEMPERATURE IN UPDRAFTS                     (Trajectory)
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS                  (Trajectory)
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS            (Trajectory)

!    *PQENH*        SPECIFIC HUMIDITY ON HALF LEVELS             KG/KG 
!    *PTENQ*        SPECIFIC HUMIDITY TENDENCY                   KG/KG/S 
!    *PGEO*         GEOPOTENTIAL                                 M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS          Pa
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS          Pa 
!    *PQPRCV*       CONVECTIVE PRECIPITATION CONTENT             KG/KG
!    *PBUOH*        BUOYANCY ON HALF-LEVELS                      M/S2
!    *PWUBASE*      UPDRAUGHT VELOCITY AT CLOUD BASE             M/S 
!    *PTU*          TEMPERATURE IN UPDRAFTS                      K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                   KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS             KG/KG

!    INPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    UPDATED PARAMETERS (INTEGER):

!    *KCTOP*        CLOUD TOP LEVEL

!    OUTPUT PARAMETERS (REAL):

!    *PMFU5*        MASSFLUX IN UPDRAFTS                        (Trajectory)
!    *PMFUB5*       MASSFLUX IN UPDRAFTS AT CLOUD BASE          (Trajectory)
!    *PMFUS5*       FLUX OF DRY STATIC ENERGY IN UPDRAFTS       (Trajectory)
!    *PMFUQ5*       FLUX OF SPEC. HUMIDITY IN UPDRAFTS          (Trajectory)
!    *PMFUL5*       FLUX OF LIQUID WATER IN UPDRAFTS            (Trajectory)
!    *PLUDE5*       DETRAINED LIQUID WATER                      (Trajectory)
!    *PDMFUP5*      FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS      (Trajectory)
!    *PMFUDE_RATE5* UPDRAFT DETRAINMENT RATE                    (Trajectory)

!    *PMFU*         MASSFLUX IN UPDRAFTS                         KG/(M2*S)
!    *PMFUB*        MASSFLUX IN UPDRAFTS AT CLOUD BASE           KG/(M2*S)
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS         J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS           KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS             KG/(M2*S)
!    *PLUDE*        DETRAINED LIQUID WATER                       KG/(M2*S)
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS       KG/(M2*S)
!    *PMFUDE_RATE*  UPDRAFT DETRAINMENT RATE                     KG/(M2*S)

!          EXTERNALS
!          ---------

!          REFERENCE
!          ---------

!          MODIFICATIONS
!          -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P.Lopez       01-Oct-2005 Changed entrainment/detrainment
!        P.Lopez       19-Feb-2007 Added LREGCV switch

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG,     RCPD
USE YOECUMF2 , ONLY : ENTRPEN2, ENTRSCV2
USE YOMCUMFS , ONLY : LREGCV

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSPHY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQENH5(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENQ5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH5(KLON,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQPRCV5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUOH5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWUBASE5(KLON) 
LOGICAL           ,INTENT(INOUT) :: LDCUM(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KTYPE(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFUB5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUS5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUQ5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUL5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLUDE5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMFUP5(KLON,KLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCBOT(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCTOP(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSTUP(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQENH(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUDE_RATE5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQPRCV(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUOH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWUBASE(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUB(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLUDE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDMFUP(KLON,KLEV) 

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUDE_RATE(KLON,KLEV) 
!!     LOCAL SCALAR ARRAYS
REAL(KIND=JPRB) ::  ZWU2H(KLON,KLEV),     ZWU2H5(KLON,KLEV) 
REAL(KIND=JPRB) ::  ZDET5(KLON,KLEV),     ZEPS5(KLON,KLEV) 
REAL(KIND=JPRB) ::  ZBUOF5(KLON,KLEV),    ZDZ5(KLON,KLEV) 
REAL(KIND=JPRB) ::  ZFACT1(KLON,KLEV),    ZFACT2(KLON,KLEV) 
REAL(KIND=JPRB) ::  ZFACT3(KLON,KLEV),    ZFACT4(KLON,KLEV) 
REAL(KIND=JPRB) ::  ZENT5(KLON,KLEV),     ZMFU15(KLON,KLEV)
REAL(KIND=JPRB) ::  ZDEL5(KLON,KLEV),     ZEPSORG5(KLON,KLEV)
REAL(KIND=JPRB) ::  ZZORG5(KLON,KLEV),    ZFACT5(KLON,KLEV)
REAL(KIND=JPRB) ::  ZPMID5(KLON)

INTEGER(KIND=JPIM) :: JK, JL, IKB, IKS
INTEGER(KIND=JPIM) :: I_KCBOT1(KLON), I_KTYPE1(KLON)

LOGICAL ::  LL_LDCUM1(KLON), LL_LTEST1(KLON,KLEV), LL_LTEST2(KLON,KLEV)

REAL(KIND=JPRB) :: ZDMIX5
REAL(KIND=JPRB) :: ZEPS, ZENT, ZDET, ZBUOF, ZAW, ZBW, ZDZ
REAL(KIND=JPRB) :: ZDEL, ZEPSORG, ZRG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUASCN2AD',0,ZHOOK_HANDLE)

!*    1.           SPECIFY PARAMETERS
!                  ------------------

ZAW=0.5_JPRB/(1.0_JPRB+0.5_JPRB)
ZBW=1.0_JPRB+(3._JPRB/8._JPRB)*0.506_JPRB/0.2_JPRB
ZRG=1.0_JPRB/RG

!----------------------------------------------------------------------

!     2.           SET DEFAULT VALUES
!                  ------------------

DO JL=KIDIA,KFDIA
  IF(.NOT.LDCUM(JL)) THEN
    KCBOT(JL)=-1
    KCTOP(JL)=-1
    KTYPE(JL)=0
    KSTUP(JL)=-1
  ELSE
    ZPMID5(JL)=0.5_JPRB*(PAPH5(JL,KCTOP(JL))+PAPH5(JL,KCBOT(JL)))
  ENDIF
ENDDO

! initialize various quantities

LL_LTEST1(:,:)=.FALSE.
LL_LTEST2(:,:)=.FALSE.

I_KCBOT1(:)=KCBOT(:)
I_KTYPE1(:)=KTYPE(:)
LL_LDCUM1(:)=LDCUM(:)

PMFU5(:,:)=0.0_JPRB
PMFUS5(:,:)=0.0_JPRB
PMFUQ5(:,:)=0.0_JPRB
PMFUL5(:,:)=0.0_JPRB
PLUDE5(:,:)=0.0_JPRB
PDMFUP5(:,:)=0.0_JPRB
ZWU2H5(:,:)=0.0_JPRB
ZMFU15(:,:)=0.0_JPRB
PMFUDE_RATE5(:,:)=0.0_JPRB

!----------------------------------------------------------------------

!     3.0          INITIALIZE VALUES AT cloud base LEVEL
!                  -------------------------------------

DO JL=KIDIA,KFDIA
  KCTOP(JL)=KCBOT(JL)
  IF (LDCUM(JL)) THEN
    IKB=KCBOT(JL)
    ZWU2H5(JL,IKB)=PWUBASE5(JL)**2
    PMFU5(JL,IKB)=PMFUB5(JL)
    PMFUS5(JL,IKB)=(RCPD*PTU5(JL,IKB)+PGEOH5(JL,IKB))*PMFU5(JL,IKB)
    PMFUQ5(JL,IKB)=PQU5(JL,IKB)*PMFU5(JL,IKB)
    PMFUL5(JL,IKB)=PLU5(JL,IKB)*PMFU5(JL,IKB)
    PDMFUP5(JL,IKB)=PQPRCV5(JL,IKB)*PMFU5(JL,IKB)
  ENDIF
ENDDO

!----------------------------------------------------------------------

!     4.0          COMPUTE MASS-FLUX PROFILE
!                  -------------------------

DO JK=KLEV-1,3,-1
  DO JL=KIDIA,KFDIA
    LL_LTEST1(JL,JK)=(LDCUM(JL) .AND. JK < KCBOT(JL) .AND.&
     & PMFU5(JL,JK+1) > 0.0_JPRB .AND. ZWU2H5(JL,JK+1) > 0.0_JPRB)  

    IF (LL_LTEST1(JL,JK)) THEN

      IKS=KSTUP(JL)

      ZDZ5(JL,JK) = (PGEOH5(JL,JK) - PGEOH5(JL,JK+1))*ZRG

      ZEPSORG5(JL,JK) = 0.0_JPRB
           
      IF (KTYPE(JL) == 2) THEN
        ZEPS5(JL,JK) = ENTRSCV2       
      ELSE      
        ZEPS5(JL,JK) = ENTRPEN2
        IF (PAP5(JL,JK) > ZPMID5(JL) .AND. PQENH5(JL,JK+1) > 1.E-05_JPRB) THEN
          ZFACT5(JL,JK)=1.0_JPRB/(PQENH5(JL,JK+1)*ZDZ5(JL,JK)*0.1_JPRB)
          ZZORG5(JL,JK)=PTENQ5(JL,JK)*PTSPHY*ZFACT5(JL,JK)
          IF (ZZORG5(JL,JK) > 0.0_JPRB) ZEPSORG5(JL,JK) = ZZORG5(JL,JK)
        ENDIF
      ENDIF

      LL_LTEST2(JL,JK)=(PAPH5(JL,KCBOT(JL))-PAP5(JL,JK) < 1.5E+04_JPRB)
      IF (LL_LTEST2(JL,JK)) ZEPS5(JL,JK)=ZEPS5(JL,JK)*2.5_JPRB
      
      ZEPS5(JL,JK) = ZEPS5(JL,JK) + ZEPSORG5(JL,JK)     
      ZDEL5(JL,JK) = ZEPS5(JL,JK)

      IF (PAP5(JL,JK) <= ZPMID5(JL)) ZEPS5(JL,JK) = 0.0_JPRB

      ZENT5(JL,JK) = ZDZ5(JL,JK)*ZEPS5(JL,JK)
      ZDET5(JL,JK) = ZDZ5(JL,JK)*ZDEL5(JL,JK)

! Buoyancy on full levels

      ZBUOF5(JL,JK) = (PBUOH5(JL,JK) + PBUOH5(JL,JK+1))*0.5_JPRB

! Solve kinetic energy equation

      ZWU2H5(JL,JK) = (ZWU2H5(JL,JK+1)*(1.0_JPRB-ZBW*ZENT5(JL,JK))&
       & + 2.0_JPRB*ZAW*ZBUOF5(JL,JK)*ZDZ5(JL,JK)) &
       & /(1.0_JPRB+ZBW*ZENT5(JL,JK))  

! Entrainment and detrainment according to variation of kinetic energy
! on the vertical.

      ZFACT1(JL,JK)=(1.0_JPRB+(ZENT5(JL,JK)-ZDET5(JL,JK))*0.5_JPRB)
      ZFACT2(JL,JK)=(1.0_JPRB-(ZENT5(JL,JK)-ZDET5(JL,JK))*0.5_JPRB)
      ZFACT3(JL,JK)=(1.0_JPRB-ZDET5(JL,JK)*0.5_JPRB)
      ZFACT4(JL,JK)=(1.0_JPRB+ZDET5(JL,JK)*0.5_JPRB)

      IF (ZWU2H5(JL,JK) >= ZWU2H5(JL,JK+1)) THEN
        PMFU5(JL,JK)=PMFU5(JL,JK+1)*ZFACT1(JL,JK)/ZFACT2(JL,JK)
        PLUDE5(JL,JK)=0.3_JPRB*ZDET5(JL,JK)*PLU5(JL,JK+1)*PMFU5(JL,JK+1)
        PMFUDE_RATE5(JL,JK)=PMFU5(JL,JK+1)*ZFACT3(JL,JK)/ZFACT4(JL,JK)
      ELSE
        IF (ZWU2H5(JL,JK) > 0.0_JPRB) THEN
          PMFU5(JL,JK)=PMFU5(JL,JK+1)*ZFACT1(JL,JK)/ZFACT2(JL,JK)
          PLUDE5(JL,JK)=0.3_JPRB*ZDET5(JL,JK)*PLU5(JL,JK+1)*PMFU5(JL,JK+1)
          PMFUDE_RATE5(JL,JK)=PMFU5(JL,JK+1)*ZFACT3(JL,JK)/ZFACT4(JL,JK)
        ENDIF
      ENDIF
 
      ZMFU15(JL,JK)=PMFU5(JL,JK)

      IF (PMFU5(JL,JK) <= 0.0_JPRB .OR. ZWU2H5(JL,JK) <= 0.0_JPRB &
        & .OR. ZBUOF5(JL,JK) == 0.0_JPRB) THEN
        KCTOP(JL)=JK+1
        PMFU5(JL,JK)=0.0_JPRB
        PLUDE5(JL,JK)=0.3_JPRB*ZDET5(JL,JK)*PLU5(JL,JK+1)*PMFU5(JL,JK+1)
        PMFUDE_RATE5(JL,JK)=PMFU5(JL,JK+1)
      ENDIF

      PMFUS5(JL,JK)=(RCPD*PTU5(JL,JK)+PGEOH5(JL,JK))*PMFU5(JL,JK)
      PMFUQ5(JL,JK)=PQU5(JL,JK)*PMFU5(JL,JK)
      PMFUL5(JL,JK)=PLU5(JL,JK)*PMFU5(JL,JK)
      PDMFUP5(JL,JK)=PQPRCV5(JL,JK)*PMFU5(JL,JK)
    ENDIF
  ENDDO
ENDDO

! Disregard single layer convective clouds
! to avoid problem in CAPE closure.
DO JL=KIDIA,KFDIA
  IF (LDCUM(JL) .AND. KCTOP(JL) == KCBOT(JL)) THEN
    LDCUM(JL)=.FALSE.
    KCTOP(JL)=-2
    KCBOT(JL)=-2
    KTYPE(JL)=0
  ENDIF
ENDDO
!     -----------------------------------------------------------
!     -----------------------------------------------------------

!     *****               ADJOINT CALCULATIONS             ******

!     -----------------------------------------------------------
!     -----------------------------------------------------------

!*         0.     INITIALIZATIONS
!                 ---------------

ZWU2H(:,:)=0.0_JPRB

!----------------------------------------------------------------------

!     4.0          COMPUTE MASS-FLUX PROFILE
!                  -------------------------

DO JK=3,KLEV-1
  DO JL=KIDIA,KFDIA
    IF (LL_LTEST1(JL,JK)) THEN

      ZENT=0.0_JPRB
      ZDET=0.0_JPRB
      ZDEL=0.0_JPRB
      ZEPSORG=0.0_JPRB
      ZEPS=0.0_JPRB
      ZDZ=0.0_JPRB
      ZBUOF=0.0_JPRB

      IKS=KSTUP(JL)

      PMFU(JL,JK)  =PMFU(JL,JK)  +PDMFUP(JL,JK)*PQPRCV5(JL,JK)
      PQPRCV(JL,JK)=PQPRCV(JL,JK)+PDMFUP(JL,JK)*PMFU5(JL,JK)
      PDMFUP(JL,JK)=0.0_JPRB

      PMFU(JL,JK)=PMFU(JL,JK)+PMFUL(JL,JK)*PLU5(JL,JK)
      PLU(JL,JK) =PLU(JL,JK) +PMFUL(JL,JK)*PMFU5(JL,JK)
      PMFUL(JL,JK)=0.0_JPRB

      PMFU(JL,JK)=PMFU(JL,JK)+PMFUQ(JL,JK)*PQU5(JL,JK)
      PQU(JL,JK) =PQU(JL,JK) +PMFUQ(JL,JK)*PMFU5(JL,JK) 
      PMFUQ(JL,JK)=0.0_JPRB

      PTU(JL,JK)  =PTU(JL,JK)  +PMFUS(JL,JK)*RCPD*PMFU5(JL,JK)
      PGEOH(JL,JK)=PGEOH(JL,JK)+PMFUS(JL,JK)*PMFU5(JL,JK)
      PMFU(JL,JK) =PMFU(JL,JK) +PMFUS(JL,JK) &
       & *(RCPD*PTU5(JL,JK)+PGEOH5(JL,JK))  
      PMFUS(JL,JK)=0.0_JPRB

      IF (ZMFU15(JL,JK) <= 0.0_JPRB .OR. ZWU2H5(JL,JK) <= 0.0_JPRB &
        & .OR. ZBUOF5(JL,JK) == 0.0_JPRB) THEN
        PMFU(JL,JK+1)=PMFU(JL,JK+1)+PMFUDE_RATE(JL,JK)
        PMFUDE_RATE(JL,JK)=0.0_JPRB

        PMFU(JL,JK+1)=PMFU(JL,JK+1)+0.3_JPRB*PLUDE(JL,JK) &
     &           *ZDET5(JL,JK) *PLU5 (JL,JK+1)
        PLU(JL,JK+1) =PLU(JL,JK+1) +0.3_JPRB*PLUDE(JL,JK) &
     &           *ZDET5(JL,JK) *PMFU5(JL,JK+1)
        ZDET         =ZDET         +0.3_JPRB*PLUDE(JL,JK) &
     &           *PLU5(JL,JK+1)*PMFU5(JL,JK+1)
        PLUDE(JL,JK)=0.0_JPRB
        PMFU(JL,JK)=0.0_JPRB
      ENDIF

! Entrainment and detrainment according to variation of kinetic energy
! on the vertical.

      IF (ZWU2H5(JL,JK) >= ZWU2H5(JL,JK+1)) THEN
        PMFU(JL,JK+1)=PMFU(JL,JK+1)+PMFUDE_RATE(JL,JK) &
         & *ZFACT3(JL,JK)/ZFACT4(JL,JK)  
        ZDET=ZDET-PMFUDE_RATE(JL,JK)*PMFU5(JL,JK+1)/(ZFACT4(JL,JK)**2)
        PMFUDE_RATE(JL,JK)=0.0_JPRB

        PMFU(JL,JK+1)=PMFU(JL,JK+1)+0.3_JPRB*PLUDE(JL,JK) &
         &           *ZDET5(JL,JK)*PLU5(JL,JK+1)  
        PLU (JL,JK+1)=PLU (JL,JK+1)+0.3_JPRB*PLUDE(JL,JK) &
         &           *ZDET5(JL,JK)*PMFU5(JL,JK+1)  
        ZDET         =ZDET         +0.3_JPRB*PLUDE(JL,JK) &
         &           *PLU5(JL,JK+1)*PMFU5(JL,JK+1)  
        PLUDE(JL,JK)=0.0_JPRB
 
        PMFU(JL,JK+1)=PMFU(JL,JK+1)+PMFU(JL,JK) &
         & *ZFACT1(JL,JK)/ZFACT2(JL,JK)  
        ZENT=ZENT+PMFU(JL,JK)*PMFU5(JL,JK+1)/(ZFACT2(JL,JK)**2)
        ZDET=ZDET-PMFU(JL,JK)*PMFU5(JL,JK+1)/(ZFACT2(JL,JK)**2)
        PMFU(JL,JK)=0.0_JPRB

      ELSE
        IF (ZWU2H5(JL,JK) > 0.0_JPRB) THEN
          PMFU(JL,JK+1)=PMFU(JL,JK+1)+PMFUDE_RATE(JL,JK) &
           & *ZFACT3(JL,JK)/ZFACT4(JL,JK)  
          ZDET=ZDET-PMFUDE_RATE(JL,JK)*PMFU5(JL,JK+1)/(ZFACT4(JL,JK)**2)
          PMFUDE_RATE(JL,JK)=0.0_JPRB

          PMFU(JL,JK+1)=PMFU(JL,JK+1)+0.3_JPRB*PLUDE(JL,JK) &
           &           *ZDET5(JL,JK)*PLU5(JL,JK+1)  
          PLU (JL,JK+1)=PLU (JL,JK+1)+0.3_JPRB*PLUDE(JL,JK) &
           &           *ZDET5(JL,JK)*PMFU5(JL,JK+1)  
          ZDET         =ZDET         +0.3_JPRB*PLUDE(JL,JK) &
           &           *PLU5(JL,JK+1)*PMFU5(JL,JK+1)
          PLUDE(JL,JK)=0.0_JPRB

          PMFU(JL,JK+1)=PMFU(JL,JK+1)+PMFU(JL,JK)*ZFACT1(JL,JK)/ZFACT2(JL,JK)  
          ZENT=ZENT+PMFU(JL,JK)*PMFU5(JL,JK+1)/(ZFACT2(JL,JK)**2)
          ZDET=ZDET-PMFU(JL,JK)*PMFU5(JL,JK+1)/(ZFACT2(JL,JK)**2)
          PMFU(JL,JK)=0.0_JPRB
        ENDIF
      ENDIF

! Solve kinetic energy equation

      ZDMIX5=1.0_JPRB/(1.0_JPRB+ZBW*ZENT5(JL,JK))

      ZWU2H(JL,JK+1)=ZWU2H(JL,JK+1)+ZWU2H(JL,JK) &
       & *(1.0_JPRB-ZBW*ZENT5(JL,JK))*ZDMIX5   
      ZENT=ZENT-ZWU2H(JL,JK)*ZBW &
       & *(ZWU2H5(JL,JK+1)+ZWU2H5(JL,JK))*ZDMIX5  
      ZBUOF=ZBUOF+ZWU2H(JL,JK)*2.0_JPRB*ZAW*ZDZ5(JL,JK)*ZDMIX5 
      ZDZ=ZDZ+ZWU2H(JL,JK)*2.0_JPRB*ZAW*ZBUOF5(JL,JK)*ZDMIX5
      ZWU2H(JL,JK)=0.0_JPRB

! Buoyancy on full levels

      PBUOH(JL,JK  )=PBUOH(JL,JK  )+ZBUOF*0.5_JPRB
      PBUOH(JL,JK+1)=PBUOH(JL,JK+1)+ZBUOF*0.5_JPRB
      ZBUOF=0.0_JPRB

      ZDEL=ZDEL+ZDET*ZDZ5(JL,JK)
      ZDZ=ZDZ+ZDET*ZDEL5(JL,JK)
      ZDET=0.0_JPRB

      ZEPS=ZEPS+ZENT*ZDZ5(JL,JK)
      ZDZ=ZDZ+ZENT*ZEPS5(JL,JK)
      ZENT=0.0_JPRB

      IF (PAP5(JL,JK) <= ZPMID5(JL)) ZEPS=0.0_JPRB

      ZEPS=ZEPS+ZDEL
      ZDEL=0.0_JPRB

      ZEPSORG=ZEPSORG+ZEPS

      IF (LL_LTEST2(JL,JK)) ZEPS =ZEPS *2.5_JPRB

      IF (I_KTYPE1(JL) == 2) THEN
        ZEPS  = 0.0_JPRB        
      ELSE 
        IF (PAP5(JL,JK) > ZPMID5(JL) .AND. PQENH5(JL,JK+1) > 1.E-05_JPRB) THEN
          IF (ZZORG5(JL,JK) > 0.0_JPRB) THEN
            IF (LREGCV) ZEPSORG  = ZEPSORG * 0.1_JPRB

            PTENQ(JL,JK)   = PTENQ(JL,JK)   + ZEPSORG*ZFACT5(JL,JK)*PTSPHY
            PQENH(JL,JK+1) = PQENH(JL,JK+1) - ZEPSORG*ZDZ5(JL,JK) &
               & * 0.1_JPRB*PTENQ5(JL,JK)*(ZFACT5(JL,JK)**2.0_JPRB)*PTSPHY
            ZDZ            = ZDZ            - ZEPSORG*PQENH5(JL,JK+1) &
               & * 0.1_JPRB*PTENQ5(JL,JK)*(ZFACT5(JL,JK)**2.0_JPRB)*PTSPHY
            ZEPSORG = 0.0_JPRB
          ENDIF        
        ENDIF
        ZEPS  = 0.0_JPRB
      ENDIF

      ZEPSORG  = 0.0_JPRB

      PGEOH(JL,JK  )=PGEOH(JL,JK  )+ZDZ*ZRG
      PGEOH(JL,JK+1)=PGEOH(JL,JK+1)-ZDZ*ZRG
      ZDZ=0.0_JPRB
        
    ENDIF
  ENDDO
ENDDO

!----------------------------------------------------------------------

!     3.0          INITIALIZE VALUES AT cloud base LEVEL
!                  -------------------------------------

DO JL=KIDIA,KFDIA
  IF (LL_LDCUM1(JL)) THEN
    IKB=I_KCBOT1(JL)
   
    PQPRCV(JL,IKB)=PQPRCV(JL,IKB)+PDMFUP(JL,IKB)*PMFU5(JL,IKB) 
    PMFU(JL,IKB)  =PMFU(JL,IKB)  +PDMFUP(JL,IKB)*PQPRCV5(JL,IKB)
    PDMFUP(JL,IKB)=0.0_JPRB

    PLU(JL,IKB)=PLU(JL,IKB)+PMFUL(JL,IKB)*PMFU5(JL,IKB)
    PMFU(JL,IKB)=PMFU(JL,IKB)+PMFUL(JL,IKB)*PLU5(JL,IKB)
    PMFUL(JL,IKB)=0.0_JPRB

    PQU(JL,IKB)=PQU(JL,IKB)+PMFUQ(JL,IKB)*PMFU5(JL,IKB)
    PMFU(JL,IKB)=PMFU(JL,IKB)+PMFUQ(JL,IKB)*PQU5(JL,IKB)
    PMFUQ(JL,IKB)=0.0_JPRB

    PTU(JL,IKB)=PTU(JL,IKB)+PMFUS(JL,IKB)*RCPD*PMFU5(JL,IKB)
    PGEOH(JL,IKB)=PGEOH(JL,IKB)+PMFUS(JL,IKB)*PMFU5(JL,IKB)
    PMFU(JL,IKB)=PMFU(JL,IKB)+PMFUS(JL,IKB) &
     & *(RCPD*PTU5(JL,IKB)+PGEOH5(JL,IKB))  
    PMFUS(JL,IKB)=0.0_JPRB

    PMFUB(JL)=PMFUB(JL)+PMFU(JL,IKB)
    PMFU(JL,IKB)=0.0_JPRB

    PWUBASE(JL)=PWUBASE(JL)+ZWU2H(JL,IKB)*2.0_JPRB*PWUBASE5(JL)
    ZWU2H(JL,IKB)=0.0_JPRB

  ENDIF
ENDDO  

!----------------------------------------------------------------------

! initialize various quantities

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PMFUDE_RATE(JL,JK)=0.0_JPRB
    ZWU2H(JL,JK)=0.0_JPRB
    PDMFUP(JL,JK)=0.0_JPRB
    PLUDE(JL,JK)=0.0_JPRB
    PMFUL(JL,JK)=0.0_JPRB
    PMFUQ(JL,JK)=0.0_JPRB
    PMFUS(JL,JK)=0.0_JPRB
    PMFU(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('CUASCN2AD',1,ZHOOK_HANDLE)
END SUBROUTINE CUASCN2AD
