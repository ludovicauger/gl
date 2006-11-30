SUBROUTINE CUBASMCNAD &
 & (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KK,&
 & PTEN5,    PQEN5,    PQSEN5,   PUEN5,    PVEN5,&
 & PVERVEL5, PGEO5,    PGEOH5,   LDCUM,    KTYPE,    KLAB,&
 & KCBOT,    PMFU5,    PMFUB5,   PENTR5,   PLRAIN5,&
 & PTU5,     PQU5,     PLU5,     PUU5,     PVU5,&
 & PMFUS5,   PMFUQ5,   PMFUL5,   PDMFUP5,  PMFUU5,   PMFUV5,&
 & PTEN,     PQEN,     PQSEN,    PUEN,     PVEN,&
 & PVERVEL,  PGEO,     PGEOH,  &
 & PMFU,     PMFUB,    PENTR,    PLRAIN,&
 & PTU,      PQU,      PLU,      PUU,      PVU,&
 & PMFUS,    PMFUQ,    PMFUL,    PDMFUP,   PMFUU,    PMFUV)  

!          J.F. MAHFOUF      E.C.M.W.F.    16/01/97

!          Adapted from

!          M.TIEDTKE         E.C.M.W.F.     12/89

!          PURPOSE.
!          --------
!          THIS ROUTINE CALCULATES CLOUD BASE VALUES
!          FOR MIDLEVEL CONVECTION
!          (Adjoint)           

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUASCNAD*.
!          INPUT ARE ENVIRONMENTAL VALUES T,Q ETC
!          IT RETURNS CLOUDBASE VALUES FOR MIDLEVEL CONVECTION

!          METHOD.
!          --------
!          M. TIEDTKE (1989)

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KK*           ACTUAL LEVEL

!    INPUT PARAMETERS (REAL):

!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)    (Trajectory) 
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1) (Trajectory)
!    *PQSEN5*       ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)  (Trajectory)
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)     (Trajectory)
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)     (Trajectory)
!    *PVERVEL5*     VERTICAL VELOCITY                            (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                 (Trajectory)
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                  (Trajectory)
!    *PLRAIN5*      RAIN WATER CONTENT IN UPDRAFTS               (Trajectory)

!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)   KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PVERVEL*      VERTICAL VELOCITY                             PA/S
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PLRAIN*       RAIN WATER CONTENT IN UPDRAFTS                KG/KG

!    INPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    UPDATED PARAMETERS (INTEGER):

!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KLAB*         FLAG KLAB=1 FOR SUBCLOUD LEVELS
!                        KLAB=2 FOR CLOUD LEVELS
!    *KCBOT*        CLOUD BASE LEVEL

!    OUTPUT PARAMETERS (REAL):

!    *PMFU5*        MASSFLUX IN UPDRAFTS                    (Trajectory)
!    *PMFUB5*       MASSFLUX IN UPDRAFTS AT CLOUD BASE      (Trajectory)
!    *PENTR5*       FRACTIONAL MASS ENTRAINMENT RATE        (Trajectory)
!    *PTU5*         TEMPERATURE IN UPDRAFTS                 (Trajectory)
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS              (Trajectory)
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS        (Trajectory)
!    *PUU5*         U-VELOCITY IN UPDRAFTS                  (Trajectory)
!    *PVU5*         V-VELOCITY IN UPDRAFTS                  (Trajectory)
!    *PMFUS5*       FLUX OF DRY STATIC ENERGY IN UPDRAFTS   (Trajectory)
!    *PMFUQ5*       FLUX OF SPEC. HUMIDITY IN UPDRAFTS      (Trajectory)
!    *PMFUL5*       FLUX OF LIQUID WATER IN UPDRAFTS        (Trajectory)
!    *PDMFUP5*      FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS  (Trajectory)
!    *PMFUU5*       FLUX OF U-MOMENTUM IN UPDRAFTS          (Trajectory)
!    *PMFUV5*       FLUX OF V-MOMENTUM IN UPDRAFTS          (Trajectory)

!    *PMFU*         MASSFLUX IN UPDRAFTS                          KG/(M2*S)
!    *PMFUB*        MASSFLUX IN UPDRAFTS AT CLOUD BASE            KG/(M2*S)
!    *PENTR*        FRACTIONAL MASS ENTRAINMENT RATE               1/M
!    *PTU*          TEMPERATURE IN UPDRAFTS                         K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                    KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS              KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                         M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                         M/S
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS          J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS            KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS              KG/(M2*S)
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS        KG/(M2*S)
!    *PMFUU*        FLUX OF U-MOMENTUM IN UPDRAFTS          (M/S)*KG/(M2*S)
!    *PMFUV*        FLUX OF V-MOMENTUM IN UPDRAFTS          (M/S)*KG/(M2*S)

!          EXTERNALS
!          ---------
!          NONE

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RCPD
USE YOECUMF  , ONLY : ENTRMID  ,RMFCMAX  ,RMFCMIN  ,LMFMID   ,LMFDUDV

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KK 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVERVEL5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH5(KLON,KLEV+1) 
LOGICAL           ,INTENT(IN)    :: LDCUM(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KTYPE(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLAB(KLON,KLEV) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCBOT(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFUB5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PENTR5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLRAIN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUS5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUQ5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUL5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMFUP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUU5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUV5(KLON) 
REAL(KIND=JPRB)                  :: PTEN(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQEN(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQSEN(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUEN(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVEN(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVERVEL(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGEO(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGEOH(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFUB(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PENTR(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLRAIN(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFUS(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFUQ(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFUL(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDMFUP(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFUU(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFUV(KLON) ! Argument NOT used
INTEGER(KIND=JPIM) :: JL

REAL(KIND=JPRB) :: ZZZMB5
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

!*    1.           CALCULATE ENTRAINMENT AND DETRAINMENT RATES
!                  -------------------------------------------

!DIR$ IVDEP
!OCL NOVREC
IF (LHOOK) CALL DR_HOOK('CUBASMCNAD',0,ZHOOK_HANDLE)
DO JL=KIDIA,KFDIA
  IF(LMFMID.AND.PGEO5(JL,KK) > 5000.0_JPRB.AND.PGEO5(JL,KK)<1.E5_JPRB) THEN
    IF(.NOT.LDCUM(JL).AND.KLAB(JL,KK+1) == 0.0_JPRB &
       & .AND.PQEN5(JL,KK) > 0.80_JPRB*PQSEN5(JL,KK)) THEN  
      PTU5(JL,KK+1)=(RCPD*PTEN5(JL,KK)+PGEO5(JL,KK)-PGEOH5(JL,KK+1))/RCPD
      PQU5(JL,KK+1)=PQEN5(JL,KK)
      PLU5(JL,KK+1)=0.0_JPRB
!jfm            ZZZMB5=MAX(RMFCMIN,-PVERVEL5(JL,KK)/RG)
!jfm            ZZZMB5=MIN(ZZZMB5,RMFCMAX)
      IF (RMFCMIN > (-PVERVEL5(JL,KK)/RG)) THEN
        ZZZMB5=RMFCMIN
      ELSE
        ZZZMB5=-PVERVEL5(JL,KK)/RG
      ENDIF
      IF (ZZZMB5 > RMFCMAX) THEN
        ZZZMB5=RMFCMAX
      ENDIF
      PMFUB5(JL)=ZZZMB5
      PMFU5(JL,KK+1)=PMFUB5(JL)
      PMFUS5(JL,KK+1)=PMFUB5(JL)*(RCPD*PTU5(JL,KK+1)+PGEOH5(JL,KK+1))
      PMFUQ5(JL,KK+1)=PMFUB5(JL)*PQU5(JL,KK+1)
      PMFUL5(JL,KK+1)=0.0_JPRB
      PDMFUP5(JL,KK+1)=0.0_JPRB
      PLRAIN5(JL,KK+1)=0.0_JPRB
      KCBOT(JL)=KK
      KLAB(JL,KK+1)=1
      KTYPE(JL)=3
      PENTR5(JL)=ENTRMID
      IF(LMFDUDV) THEN
        PUU5(JL,KK+1)=PUEN5(JL,KK)
        PVU5(JL,KK+1)=PVEN5(JL,KK)
        PMFUU5(JL)=PMFUB5(JL)*PUU5(JL,KK+1)
        PMFUV5(JL)=PMFUB5(JL)*PVU5(JL,KK+1)
      ENDIF
    ENDIF
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('CUBASMCNAD',1,ZHOOK_HANDLE)
END SUBROUTINE CUBASMCNAD
