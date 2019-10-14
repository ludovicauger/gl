SUBROUTINE CAIFC1(YDODB)
!--------------------------------------------------------------------
!   CAIFC1 : Initialisation de NCMIFC1(1) a partir de NCMOMF
!   ------   

!  auteur        : Ph. Caille    12/96

!  modifications :
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   D.Puech     03/2019  Cleaning and new odb calls
!--------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

IMPLICIT NONE

CLASS(DBASE),        INTENT(INOUT) :: YDODB   ! Observation database object
TYPE(IFS_DBASE_VIEW)      :: ROBODY
TYPE(LL)              :: WHERE_CONDS
INTEGER(KIND=JPIM) :: IDX_HIRES_AT_UPDATE_1

INTEGER(KIND=JPIM) :: JBODY, IRETB

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------

! utilite ???   MOBDD1(NCD1NUP) = 0

IF (LHOOK) CALL DR_HOOK('CAIFC1',0,ZHOOK_HANDLE)
IRETB = YDODB%SELECT('caifc1',  ROBODY,  PARAMS_LL=WHERE_CONDS)

IDX_HIRES_AT_UPDATE_1 = ROBODY%GET_COLUMN_INDEX("hires@update_1")
DO JBODY = 1,IRETB
  ROBODY%DATA(JBODY,IDX_HIRES_AT_UPDATE_1) = ROBODY%BODY%FG_DEPAR(JBODY)
ENDDO

IRETB = YDODB%PUT(ROBODY)

!--------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CAIFC1',1,ZHOOK_HANDLE)

END SUBROUTINE CAIFC1
