SUBROUTINE SIGPOST(KTIME,LDECFPOSEVENT,KSTEP)

!**** *SIGPOST*  - Post events to signal completion of I/Os

!     Purpose.
!     --------
!       Post  events to signal completion of I/Os

!**   Interface.
!     ----------
!        *CALL* *SIGPOST

!        Explicit arguments :
!        --------------------
!        KTIME : time of the model (in s.)
!        LDECFPOSEVENT : signal Fullpos event (currently MF style)
!        KSTEP : time step

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      R. El Khatib *Meteo-France
!      Original : 02-Apr-2015 from CNT4.

! Modifications
! -------------
!      R. El Khatib 10-Dec-2015 KSTEP in argument (OOPS)
! End Modifications
!      ----------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LSMSSIG  , CMETER
USE YOMMP0   , ONLY : MYPROC

!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KTIME
LOGICAL, INTENT(IN) :: LDECFPOSEVENT
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL :: KSTEP

CHARACTER (LEN = 40) ::  CLSETEV
CHARACTER (LEN = 256) ::  CLSMSNAME,CLECFNAME

CHARACTER (LEN = 7), PARAMETER :: CL_CPENV='SMSNAME'
CHARACTER (LEN = 8), PARAMETER :: CL_CPENV_ECF='ECF_NAME'

INTEGER(KIND=JPIM) :: ICPLEN,ICPLEN_ECF, IPPTR, ISTAT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "fpwrncf.intfb.h"

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SIGPOST',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

!*       3.15   Signal SMS event for completion of post_processing

IF(LSMSSIG) THEN
  CALL GSTATS(1940,0)
  IF(MYPROC == 1) THEN
    IPPTR=INT(REAL(KTIME,JPRB)/3600._JPRB)
    WRITE(CLSETEV,' (A20,'' step '',I5,''&'') ') CMETER,IPPTR
    CLSMSNAME="                                             "
    CLECFNAME="                                             "
    CALL GET_ENVIRONMENT_VARIABLE(NAME=CL_CPENV, VALUE=CLSMSNAME, LENGTH=ICPLEN, STATUS=ISTAT)
    IF (ISTAT /= 0) THEN
      CLSMSNAME='NOSMS'
      ICPLEN=5
    ENDIF
    CALL GET_ENVIRONMENT_VARIABLE(NAME=CL_CPENV_ECF, VALUE=CLECFNAME, LENGTH=ICPLEN_ECF, STATUS=ISTAT)
    IF (ISTAT /= 0) THEN
      CLECFNAME='NOECF'
      ICPLEN=5
    ENDIF
    IF ((ICPLEN > 0.AND.CLSMSNAME(1:5) /= 'NOSMS') .OR.  &
       &(ICPLEN_ECF > 0.AND.CLECFNAME(1:5) /= 'NOECF')    ) THEN
      CALL SYSTEM(CLSETEV)
      WRITE(UNIT=NULOUT,FMT='(A20,I5,'' posted '')') CMETER,IPPTR
    ELSE
      WRITE(UNIT=NULOUT,&
       & FMT='(A20,I5,&
       & '' not posted  because neither SMSNAME nor ECF_NAME  is defined. LEN='',&
       & I3,A16,A16)') CMETER,IPPTR, ICPLEN, CLSMSNAME, CLECFNAME  
    ENDIF
  ENDIF
  CALL GSTATS(1940,1)
ENDIF

IF (.NOT.LDECFPOSEVENT) THEN
  IF (PRESENT(KSTEP)) THEN
    CALL FPWRNCF(KSTEP)
  ELSE
    CALL FPWRNCF
  ENDIF
ENDIF

!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SIGPOST',1,ZHOOK_HANDLE)
END SUBROUTINE SIGPOST
