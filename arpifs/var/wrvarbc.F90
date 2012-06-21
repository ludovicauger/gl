SUBROUTINE wrvarbc(cdfname,ydvarbc,kngroup,knparam)
!-----------------------------------------------------------------------
!   WRVARBC - Write file with variational bias parameter information
!
!   Purpose.
!   --------
!   Cycling of variational bias parameter information
!
!   Interface.
!   ----------
!   CALL wrvarbc(cdfname,ydvarbc,kngroup,knparam)
!
!   Input arguments:
!      cdfname   - file name
!      ydvarbc   - observation bias parameter data structure
!      kngroup   - number of parameter groups
!      knparam   - number of bias parameters
!
!   Implicit output:
!      predxcnt  - predictor sample counts
!      predmean  - predictor means
!      predxcov  - predictor covariances
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomvarbc, ONLY : TYPE_VARBC, predxcnt, predmean, predxcov
USE yomlun  , ONLY : nulout, nultmp
USE yommp   , ONLY : myproc

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: kngroup 
CHARACTER(*)      ,INTENT(IN) :: cdfname 
TYPE(TYPE_VARBC)  ,INTENT(IN) :: ydvarbc(kngroup) 
INTEGER(KIND=JPIM),INTENT(IN) :: knparam 

INTEGER(KIND=JPIM) :: ioproc, ios, jg
REAL(KIND=JPRB)    :: zhook_handle

#include "abor1.intfb.h"

IF (lhook) CALL dr_hook('WRVARBC',0,zhook_handle)
WRITE(nulout,'(/,a)') &
 & 'WRVARBC: Writing bias information to file '//trim(cdfname)  

!  Write the table to file
!  -----------------------
ioproc = 1
IF (myproc==ioproc) THEN

  OPEN(nultmp,file=trim(cdfname),form='unformatted',status='replace',iostat=ios)
  IF (ios/=0) CALL ABOR1('WRVARBC: Cannot open file '//trim(cdfname))

  WRITE(nultmp) kngroup, knparam
  DO jg = 1, kngroup
    WRITE(nultmp) ydvarbc(jg)%bufrid, &
                & ydvarbc(jg)%sensor, &
                & ydvarbc(jg)%channl, &
                & ydvarbc(jg)%nparam, &
                & ydvarbc(jg)%ncount  
    WRITE(nultmp) ydvarbc(jg)%predcs, &
                & ydvarbc(jg)%params, &
                & ydvarbc(jg)%param0, &
                & ydvarbc(jg)%param5
  ENDDO

! Predictor statistics

  WRITE(nultmp) predxcnt, predmean, predxcov

  CLOSE(nultmp)

ENDIF

WRITE(nulout,'(a,i4,a,i5,a)') &
 & 'WRVARBC: Wrote ', kngroup, ' groups with ', knparam, ' parameters'  
WRITE(nulout,'(a)') &
 & 'WRVARBC: Wrote predictor statistics'  

IF (lhook) CALL dr_hook('WRVARBC',1,zhook_handle)

END SUBROUTINE wrvarbc
