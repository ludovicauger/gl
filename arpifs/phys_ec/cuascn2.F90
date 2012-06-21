SUBROUTINE CUASCN2 &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PGEO,     PGEOH,    PQPRCV,&
 & pbuoh,    pwubase,  LDCUM,    KTYPE,&
 & PTU,      PQU,      PLU,&
 & PMFU,     PMFUB,&
 & PMFUS,    PMFUQ,    PMFUL,    PLUDE,    PDMFUP,&
 & KCBOT,    KCTOP,    KSTUP )  

!          THIS ROUTINE DOES THE CALCULATIONS OF THE MASS-FLUX PROFILE
!          FOR THE SIMPLIFIED CUMULUS PARAMETERIZATION

!          P.LOPEZ           E.C.M.W.F.     Jan 2001

!          PURPOSE.
!          --------
!          TO PRODUCE MASS-FLUX PROFILE FOR SIMPLIFIED 
!          CONVECTIVE PARAMETRIZATION

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUMASTRN2*.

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

!    INPUT PARAMETERS (REAL):

!    *PGEO*         GEOPOTENTIAL                                 M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PQPRCV*       CONVECTIVE PRECIPITATION CONTENT             KG/KG
!    *PBUOH*        BUOYANCY ON HALF-LEVELS                      M/S2
!    *PTU*          TEMPERATURE IN UPDRAFTS                        K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                   KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS             KG/KG

!    INPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    UPDATED PARAMETERS (INTEGER):

!    *KCTOP*        CLOUD TOP LEVEL

!    OUTPUT PARAMETERS (REAL):

!    *PMFU*         MASSFLUX IN UPDRAFTS                         KG/(M2*S)
!    *PMFUB*        MASSFLUX IN UPDRAFTS AT CLOUD BASE           KG/(M2*S)
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS         J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS           KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS             KG/(M2*S)
!    *PLUDE*        DETRAINED LIQUID WATER                       KG/(M2*S)
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS       KG/(M2*S)

!          EXTERNALS
!          ---------

!          REFERENCE
!          ---------

!          MODIFICATIONS
!          -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG,     RCPD
USE YOMCUMFS , ONLY : RDETRS, RENTRS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQPRCV(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUOH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWUBASE(KLON) 
LOGICAL           ,INTENT(INOUT) :: LDCUM(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KTYPE(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUB(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLUDE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMFUP(KLON,KLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCBOT(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCTOP(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSTUP(KLON) 
!     LOCAL SCALAR ARRAYS
REAL(KIND=JPRB) ::  ZWU2H(KLON,KLEV) 

INTEGER(KIND=JPIM) :: JK, JL, IKB, IKS

REAL(KIND=JPRB) :: ZEPS, ZENT, ZDET, ZBUOF, ZC2, ZAW, ZBW, ZDZ, ZEXP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

!*    1.           SPECIFY PARAMETERS
!                  ------------------

IF (LHOOK) CALL DR_HOOK('CUASCN2',0,ZHOOK_HANDLE)
ZC2=RENTRS
ZAW=2.0_JPRB/3._JPRB
ZBW=1.0_JPRB

!----------------------------------------------------------------------

!     2.           SET DEFAULT VALUES
!                  ------------------

DO JL=KIDIA,KFDIA
  IF(.NOT.LDCUM(JL)) THEN
    KCBOT(JL)=-1
    PMFUB(JL)=0.0_JPRB
    KTYPE(JL)=0
    KSTUP(JL)=-1
  ENDIF
ENDDO

! initialize various quantities

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PMFU(JL,JK)=0.0_JPRB
    PMFUS(JL,JK)=0.0_JPRB
    PMFUQ(JL,JK)=0.0_JPRB
    PMFUL(JL,JK)=0.0_JPRB
    PLUDE(JL,JK)=0.0_JPRB
    PDMFUP(JL,JK)=0.0_JPRB
    ZWU2H(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

!----------------------------------------------------------------------

!     3.0          INITIALIZE VALUES AT cloud base LEVEL
!                  -------------------------------------

DO JL=KIDIA,KFDIA
  KCTOP(JL)=KCBOT(JL)
  IF (LDCUM(JL)) THEN
    IKB=KCBOT(JL)
    ZWU2H(JL,IKB)=PWUBASE(JL)**2
    PMFU(JL,IKB)=PMFUB(JL)
    PMFUS(JL,IKB)=(RCPD*PTU(JL,IKB)+PGEOH(JL,IKB))*PMFU(JL,IKB)
    PMFUQ(JL,IKB)=PQU(JL,IKB)*PMFU(JL,IKB)
    PMFUL(JL,IKB)=PLU(JL,IKB)*PMFU(JL,IKB)
    PDMFUP(JL,IKB)=PQPRCV(JL,IKB)*PMFU(JL,IKB)
  ENDIF
ENDDO

!----------------------------------------------------------------------

!     4.0          COMPUTE MASS-FLUX PROFILE
!                  -------------------------

DO JK=KLEV-1,3,-1
  DO JL=KIDIA,KFDIA
    IF (LDCUM(JL) .AND. JK < KCBOT(JL) .AND.&
       & PMFU(JL,JK+1) > 0.0_JPRB .AND. ZWU2H(JL,JK+1) > 0.0_JPRB) THEN  

      IKS=KSTUP(JL)

      ZDZ  = (PGEOH(JL,JK) - PGEOH(JL,JK+1))/RG
      ZEPS = ZC2*RG/(PGEO(JL,JK)-PGEOH(JL,IKS))+1.E-05_JPRB
      ZENT = ZDZ*ZEPS

! Buoyancy on full levels

      ZBUOF = (PBUOH(JL,JK) + PBUOH(JL,JK+1))*0.5_JPRB

! Solve kinetic energy equation

      ZWU2H(JL,JK) = (ZWU2H(JL,JK+1)*(1.0_JPRB-ZBW*ZENT)&
       & + 2.0_JPRB*ZAW*ZBUOF*ZDZ)/(1.0_JPRB+ZBW*ZENT)  

! Entrainment and detrainment according to variation of kinetic energy
! on the vertical.

      ZEXP=RDETRS*EXP(-(PGEO(JL,JK)-PGEOH(JL,IKS))/(RG*2000._JPRB))
      ZDET=(1.0_JPRB-ZEXP)*ZENT

      IF (ZWU2H(JL,JK) >= ZWU2H(JL,JK+1)) THEN
        PMFU(JL,JK) = PMFU(JL,JK+1)*(1.0_JPRB+(ZENT-ZDET)*0.5_JPRB)&
         & / (1.0_JPRB-(ZENT-ZDET)*0.5_JPRB)  
        PLUDE(JL,JK) = ZDET*PLU(JL,JK+1)*PMFU(JL,JK+1)
      ELSE
        IF (ZWU2H(JL,JK) > 0.0_JPRB) THEN
          IF (ZBUOF < 0.0_JPRB) THEN
            ZDET = ZDET + 2.E-04_JPRB*ZDZ
          ENDIF
          PMFU(JL,JK) = PMFU(JL,JK+1)*(1.0_JPRB+(ZENT-ZDET)*0.5_JPRB)&
           & / (1.0_JPRB-(ZENT-ZDET)*0.5_JPRB)  
          PLUDE(JL,JK) = ZDET*PLU(JL,JK+1)*PMFU(JL,JK+1)
        ENDIF
      ENDIF
 
      IF (PMFU(JL,JK) <= 0.0_JPRB .OR. ZWU2H(JL,JK) <= 0.0_JPRB) THEN
        KCTOP(JL)=JK+1
        PMFU(JL,JK)=0.0_JPRB
        PLUDE(JL,JK) = PLU(JL,JK+1)*PMFU(JL,JK+1)
      ENDIF

      PMFUS(JL,JK)=(RCPD*PTU(JL,JK)+PGEOH(JL,JK))*PMFU(JL,JK)
      PMFUQ(JL,JK)=PQU(JL,JK)*PMFU(JL,JK)
      PMFUL(JL,JK)=PLU(JL,JK)*PMFU(JL,JK)
      PDMFUP(JL,JK)=PQPRCV(JL,JK)*PMFU(JL,JK)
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

IF (LHOOK) CALL DR_HOOK('CUASCN2',1,ZHOOK_HANDLE)
END SUBROUTINE CUASCN2
