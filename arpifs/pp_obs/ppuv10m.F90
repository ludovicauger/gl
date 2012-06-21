SUBROUTINE PPUV10M(&
 & KPROMA,KIDIA,KFDIA,KFLEV,PINTH,&
 & PUB,PVB,PAPHI,&
 & PRI,PBN,PBM,&
 & PU10M,PV10M)  

!**** *PPUV10M* - POST-PROCESSED 10 METRES WIND

!     PURPOSE
!     -------
!          COMPUTE FROM THE MODEL VALUES AT THE OBSERVATION
!          POINT THE TWO HORIZONTAL COMPONENTS OF THE WIND
!          AT 10 METRES

!**   INTERFACE
!     ---------
!       *CALL* *PPUV10M(
!     C                 KPROMA,KIDIA,KFDIA,KFLEV,PINTH,
!     I                 PUB,PVB,PAPHI,
!     I                 PRI,PBN,ZBM,
!     O                 PU10M,PV10M)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KIDIA                     - INDEX OF START POINT              (INPUT-C)
!        KFDIA                     - INDEX OF END   POINT              (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        PINTH(KPROMA)             - INTERPOLATION HEIGHT              (INPUT)
!        PUB(KPROMA)               - MODEL VALUE OF THE U-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                             (INPUT)
!        PVB(KPROMA)               - MODEL VALUE OF THE V-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                             (INPUT)
!        PAPHI(KPROMA)             - POST-PROCESSED GEOPOTENTIAL
!                                    FIELD                             (INPUT)
!        PRI(KPROMA)               - RICHARSON NUMBER                  (OUTPUT)
!        PBN(KPROMA)               - NEUTRAL COEFFICIENT               (OUTPUT)
!        PBM(KPROMA)               - MOMENTUM COEFFICIENT              (OUTPUT)
!        PU10M(KPROMA)             - POST-PROCESSED U-COMPONENT      (OUTPUT)TPUT)
!        PV10M(KPROMA)             - POST-PROCESSED V-COMPONENT      (OUTPUT)TPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        CARLA CARDINALI *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL    : 92-05-22
!        L. Isaksen  : 96-02-20 NFLEV --> NFLEVG
!        M.HAMRUD    : 98-10-26 Security if lowest model level below 10m
!        D.VASILJEVIC: 99-02-08 Interpolation level passed as argument
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KFLEV ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINTH(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUB(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVB(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBN(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PU10M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PV10M(KPROMA) 
INTEGER(KIND=JPIM) :: JL

REAL(KIND=JPRB) :: ZCBN, ZCBS, ZCBU, ZRAT, ZRED
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------

!     ZHUV=10.*RG

!*         2.      WIND INTERPOLATION.
!                  -------------------
IF (LHOOK) CALL DR_HOOK('PPUV10M',0,ZHOOK_HANDLE)
DO JL=KIDIA,KFDIA
  IF (PINTH(JL) < PAPHI(JL)) THEN
    ZRAT=PINTH(JL)/PAPHI(JL)
    ZCBN=LOG(1.0_JPRB+(EXP(PBN(JL))-1.0_JPRB)*ZRAT)
    ZCBS=-(PBN(JL)-PBM(JL))*ZRAT
    ZCBU=-LOG(1.0_JPRB+(EXP(PBN(JL)-PBM(JL))-1.0_JPRB)*ZRAT)
    IF(PRI(JL) >= 0.0_JPRB) THEN
      ZRED=(ZCBN+ZCBS)/PBM(JL)
    ELSE
      ZRED=(ZCBN+ZCBU)/PBM(JL)
    ENDIF
    PU10M(JL)=ZRED*PUB(JL)
    PV10M(JL)=ZRED*PVB(JL)
  ELSE
    PU10M(JL)=PUB(JL)
    PV10M(JL)=PVB(JL)
  ENDIF
ENDDO

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PPUV10M',1,ZHOOK_HANDLE)
END SUBROUTINE PPUV10M
