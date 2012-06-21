SUBROUTINE rdvarbc(cdfname,ydvarbc,kngroup,knparam,kmxngroup)
!-----------------------------------------------------------------------
!   RDVARBC - Read file with variational bias parameter information
!
!   Purpose.
!   --------
!   Cycling of variational bias parameter information 
!
!   Interface.
!   ----------
!   CALL rdvarbc(cdfname,ydvarbc,kngroup,knparam,kmxngroup)
!
!   Input arguments:
!      cdfname   - file name
!      kmxngroup - maximum number of parameter groups
!
!   Output arguments:
!      ydvarbc   - variational bias parameter data table
!      kngroup   - number of parameter groups
!      knparam   - number of bias parameters
!
!   Implicit input:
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
USE yomct0  , ONLY : nproc
USE mpl_module

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: kmxngroup 
CHARACTER(*)      ,INTENT(IN)    :: cdfname 
TYPE(TYPE_VARBC)  ,INTENT(INOUT) :: ydvarbc(kmxngroup) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: kngroup 
INTEGER(KIND=JPIM),INTENT(OUT)   :: knparam 

INTEGER(KIND=JPIM) :: ios, jg, inpred
LOGICAL            :: llexist
REAL(KIND=JPRB)    :: zhook_handle

#include "abor1.intfb.h"

IF (lhook) CALL dr_hook('RDVARBC',0,zhook_handle)

WRITE(nulout,'(/,a)') &
 & 'RDVARBC: Reading bias information from file '//trim(cdfname)  

INQUIRE(file=trim(cdfname),exist=llexist)

IF (.NOT. llexist) THEN

  WRITE(nulout,'(a)') 'RDVARBC: No such file '//trim(cdfname)
  kngroup = 0
  knparam = 0

ELSE ! Read on all processors

  OPEN(nultmp,file=trim(cdfname),form='unformatted',status='old',iostat=ios)
  IF (ios/=0) CALL ABOR1('RDVARBC: Cannot open file '//trim(cdfname))

  READ(nultmp) kngroup, knparam
  IF (kngroup>kmxngroup) CALL ABOR1('RDVARBC: Insufficient allocation')
  DO jg = 1, kngroup
    READ(nultmp) ydvarbc(jg)%bufrid, &
               & ydvarbc(jg)%sensor, &
               & ydvarbc(jg)%channl, &
               & ydvarbc(jg)%nparam, &
               & ydvarbc(jg)%ncount  
    inpred = ydvarbc(jg)%nparam
    ALLOCATE(ydvarbc(jg)%predcs(inpred))
    ALLOCATE(ydvarbc(jg)%params(inpred))
    ALLOCATE(ydvarbc(jg)%param0(inpred))
    ALLOCATE(ydvarbc(jg)%param5(inpred))
    READ(nultmp) ydvarbc(jg)%predcs, &
               & ydvarbc(jg)%params, &
               & ydvarbc(jg)%param0, &
               & ydvarbc(jg)%param5
  ENDDO

! Predictor statistics

  READ(nultmp) predxcnt, predmean, predxcov

  CLOSE(nultmp)

  IF (nproc>1) CALL MPL_BARRIER(CDSTRING='RDVARBC')

ENDIF

WRITE(nulout,'(a,i5,a,i5,a)') &
 & 'RDVARBC: Read ', kngroup, ' groups with ', knparam, ' parameters'  
WRITE(nulout,'(a)') &
 & 'RDVARBC: Read predictor statistics'  

IF (lhook) CALL dr_hook('RDVARBC',1,zhook_handle)

END SUBROUTINE rdvarbc
