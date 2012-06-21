SUBROUTINE CUCCDIA &
  &(  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
  &,  KSTEP,    KCBOT,    KCTOP &
  &,  LDCUM,    PQU,      PLU,      PMFU,     PRAIN &
  &,  PARPRC,   KTOPC,    KBASEC                   )


!**** *CUCCDIA*- UPDATES PRECIPITAION, CLOUD BASE AND CLOUD TOP
!                FOR DIAGNOSTIC SCHEME FOR CONVECTIVE CLOUDS

!          M.TIEDTKE         E.C.M.W.F.    12/89

!**   INTERFACE.
!     ----------

!          *CUCCDIA* IS CALLED FROM *CUCALL*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KSTEP*        CURRENT TIME STEP INDEX
!    *KCBOT*        CLOUD BASE LEVEL
!    *KCTOP*        CLOUD TOP LEVEL

!     INPUT PARAMETERS (LOGICAL)

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS

!     INPUT PARAMETERS (REAL)

!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                    KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS              KG/KG
!    *PMFU*         MASSFLUX UPDRAFTS                             KG/(M2*S)

!    UPDATED PARAMETERS (REAL):

!    *PARPRC*       ACCUMULATED PRECIPITATION AMMOUNT             KG/(M2*S)
!                   FOR RADIATION CALCULATION
!    *KTOPC*        CONVECTIVE CLOUD TOP LEVEL FOR RADIATION
!    *KBASEC*       CONVECTIVE CLOUD BASE LEVEL FOR RADIATION

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOEPHY   , ONLY : LECUMF   ,LERADI
USE YOERAD   , ONLY : NRADFR
USE YOEPHLI  , ONLY : LPHYLIN


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KSTEP
INTEGER_M :: KTDIA



!     ------------------------------------------------------------------


REAL_B ::     PQU(KLON,KLEV),         PLU(KLON,KLEV),&
         &PMFU(KLON,KLEV),        PRAIN(KLON)   
INTEGER_M ::  KCBOT(KLON),            KCTOP(KLON)
LOGICAL  LDCUM(KLON)

REAL_B ::     PARPRC(KLON)
INTEGER_M ::  KTOPC(KLON),            KBASEC(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IKB, IKT, JL

!     LOCAL REAL SCALARS
REAL_B :: ZDMFQ, ZNORMR





!---------------------------------------------------------------------

!*    1.0          STORE CLOUD PARAMETERS FOR RADIATION CALCULATION
!                  -----------------------------------------------



!********************************
IF (.NOT.LPHYLIN.AND.NRADFR /= 1) THEN
!********************************      
  IF(LECUMF.AND.LERADI.AND.MOD(KSTEP+1,NRADFR) /= 0) THEN
    ZNORMR=_ONE_/REAL(MAX(NRADFR-1,1),JPRB)
!DIR$ IVDEP
!OCL NOVREC
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        KBASEC(JL)=MAX(KBASEC(JL),KCBOT(JL))
        KTOPC(JL) =MIN(KTOPC(JL) ,KCTOP(JL))
        IF(KTOPC(JL) == 1) KTOPC(JL)=KCTOP(JL)
        IKB=KCBOT(JL)
        IKT=KCTOP(JL)
        ZDMFQ=PMFU(JL,IKB)*MAX(PQU(JL,IKB)+PLU(JL,IKB)-PQU(JL,&
         &IKT),&
         &PQU(JL,IKB)*0.05_JPRB)
        PARPRC(JL)=PARPRC(JL)+MAX(ZDMFQ,PRAIN(JL))*ZNORMR
      ENDIF
    ENDDO
  ENDIF
!********************************
ELSE
!********************************      
  IF(LECUMF) THEN
!DIR$ IVDEP
!OCL NOVREC
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        KBASEC(JL)=KCBOT(JL)
        KTOPC(JL) =KCTOP(JL)
        IF(KTOPC(JL) == 1) KTOPC(JL)=KCTOP(JL)
        IKB=KCBOT(JL)
        IKT=KCTOP(JL)
        ZDMFQ=PMFU(JL,IKB)*MAX(PQU(JL,IKB)+PLU(JL,IKB)-PQU(JL,&
         &IKT),&
         &PQU(JL,IKB)*0.05_JPRB)
        PARPRC(JL)=MAX(ZDMFQ,PRAIN(JL))
      ENDIF
    ENDDO
  ENDIF
!********************************        
ENDIF
!********************************      

RETURN
END SUBROUTINE CUCCDIA
