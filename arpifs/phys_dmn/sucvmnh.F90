SUBROUTINE SUCVMNH(KULOUT)

! Purpose:
! --------
! Setup of KFB convection

! Interface:
! ----------
! KULOUT: logical unit for the output

! Externals:
! ----------
! None

! Method:
! -------

! Reference:
! ----------

! Author:
! ------
! 04-02-05 G. Hello

! Modifications:
! --------------
! End Modifications
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!----------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMARPHY  , ONLY : LKFBD, LKFBS
USE YOMCVMNH, ONLY : LDEEP, LSHALLOW, LDIAGCONV, LSETTADJ, &
 & OTADJD, OTADJS, NSETENS, NIICE,&
 & LREFRESH_ALL, LDOWN  
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! 1. Set default values
! ---------------------

IF (LHOOK) CALL DR_HOOK('SUCVMNH',0,ZHOOK_HANDLE)
LDEEP=LKFBD
LSHALLOW=LKFBS
LDIAGCONV=.TRUE.
LSETTADJ=.FALSE.
LREFRESH_ALL=.TRUE.
LDOWN=.TRUE.

OTADJD=3600._JPRB
OTADJS=1800._JPRB

NSETENS=0.0_JPRB
NIICE=1.0_JPRB

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMCVMNH '')')

WRITE(UNIT=KULOUT,FMT='('' LDEEP= '',L5 &
 & ,'' LSHALLOW= '',L5 &
 & ,'' LDIAGCONV= '',L5 &
 & ,'' LSETTADJ= '',L5 &
 & ,'' LREFRESH_ALL= '',L5 &
 & ,'' LDOWN= '',L5 &
 & )')&
 & LDEEP,LSHALLOW,LDIAGCONV,LSETTADJ,LREFRESH_ALL,LDOWN  

WRITE(UNIT=KULOUT,FMT='('' NSETENS= '',I2 &
 & ,'' NIICE= '',I2 &
 & )')&
 & NSETENS,NIICE  

WRITE(UNIT=KULOUT,FMT='('' OTADJD= '',F5.0 &
 & ,'' OTADJS= '',F5.0 &
 & )')&
 & OTADJD,OTADJS  
IF (LHOOK) CALL DR_HOOK('SUCVMNH',1,ZHOOK_HANDLE)

END SUBROUTINE SUCVMNH
