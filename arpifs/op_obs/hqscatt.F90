SUBROUTINE HQSCATT(ROBODY, & 
                 & KDLEN,KLEN,KDBDY,KMXBDY,KCMBDY,KOBSTYPE,KVNMRQ)

!**** *HQSCATT* - Choose scat wind nearest the High Resolution background

!     E. ANDERSSON            ECMWF          01/25/00

!     PURPOSE
!     -------

!     Choose scat wind nearest the High Resolution background

!**   INTERFACE
!     ---------
!     *CALL* *HQSCATT(KDLEN,KLEN,KDBDY,KCMBDY,KOBSTYPE,KVNMRQ)
!     WHERE KDLEN   = First dimension, observations
!           KLEN    = Actual number of observations
!           KDBDY   = Second dimension, data
!           KCMBDY  = Number of data in each report
!           KOBSTYPE= Observation type
!           KVNMRQ  = Variable number 

!        HQSCATT is called from HOP/TL/AD

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  25/01/00 : Original
!     C. Payan 15/12/11 : KVNMRQ(,) set to -KVNMRQ(,) for the furthest scatt wind solutions
!       It is no absorbing as zero, for flagging only scatt wind bodies in HJO routine, base 37t1_bf.04 
!              03/01/12 : ZDIST is now normalized by the specified obs errors because we look for
!       the solution with the biggest confidence (indeed equal to the nearest solution if 
!       error(u)=error(v)), base 37t1_bf.04 and 38_main
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE YOMCOCTP , ONLY : NSCATT
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMVAR   , ONLY : NUPTRA

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: ROBODY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCMBDY(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVNMRQ(KDLEN,KDBDY) 
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICLOSEST
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZDIST_CLOSEST
INTEGER(KIND=JPIM) :: JOBS,IBODY,JBDY
INTEGER(KIND=JPIM) :: IDX_HIRES_AT_UPDATE
REAL(KIND=JPRB) :: ZDEPBU,ZDEPBV,ZDIST
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=16) :: CL_HIRES_AT_UPDATE

#include "fcobs.func.h"


!     ------------------------------------------------------------------
!*    1.       Departures from HR background are used to pick one pair of 
!              scat winds
!              ----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('HQSCATT',0,ZHOOK_HANDLE)
IF(KOBSTYPE /= NSCATT .AND. LHOOK) CALL DR_HOOK('HQSCATT',1,ZHOOK_HANDLE)
IF(KOBSTYPE /= NSCATT) RETURN

ZDIST_CLOSEST(:)=HUGE(ZDIST)
ICLOSEST(:)=0

WRITE(CL_HIRES_AT_UPDATE,'(A,I1)') 'hires@update_',NUPTRA+1
IDX_HIRES_AT_UPDATE = ROBODY%GET_COLUMN_INDEX(TRIM(CL_HIRES_AT_UPDATE))

DO JBDY=1,KMXBDY,2
  DO JOBS = 1,KLEN
    IF(JBDY > KCMBDY(JOBS)) CYCLE
    IF(KCMBDY(JOBS) < 4) CYCLE

    IBODY = ROBODY%REPORT_START_ROW(JOBS)+JBDY-1
    ZDEPBU = ROBODY%DATA(IBODY  ,IDX_HIRES_AT_UPDATE) / ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY)
    ZDEPBV = ROBODY%DATA(IBODY+1,IDX_HIRES_AT_UPDATE) / ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY+1)
    ZDIST  = ZDEPBU**2 + ZDEPBV**2

    IF(ZDIST < ZDIST_CLOSEST(JOBS)) THEN
      ZDIST_CLOSEST(JOBS)=ZDIST
      ICLOSEST(JOBS)=JBDY
    ENDIF

  ENDDO
ENDDO

DO JBDY=1,KMXBDY,2
  DO JOBS = 1,KLEN
    IF(JBDY /= ICLOSEST(JOBS)) KVNMRQ(JOBS,JBDY:JBDY+1)=-KVNMRQ(JOBS,JBDY:JBDY+1)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('HQSCATT',1,ZHOOK_HANDLE)


END SUBROUTINE HQSCATT
