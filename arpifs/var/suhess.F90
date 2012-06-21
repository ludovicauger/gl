SUBROUTINE SUHESS (KMUPD,PDIAG,PYBAR,PSBAR,KTBMIN,&
                 & KLM,KILM,PSIZE,LDWARM)

!***  *SUHESS* initialize the Hessian estimate for warm M1QN3 restart/
!      N1CG1 preconditioning (for Multi-incremental).

!**   Purpose.
!     --------
!        Reread the M1QN3/N1CG1 work arrays saved in a previous minimization
!        by SAVMINI. M1QN3/N1CG1 will use the estimate of the Hessian
!        as a preconditioner. See also SAVMINI, MUPDTS and YSTBL.

!**   Interface.    CALL SUHESS(...)
!     ----------

!     Explicit arguments :
!     --------------------
!        In : KMUPD = number of updates
!        Out : PDIAG, PYBAR, PSBAR : work arrays to build an approximation
!                                    of the  hessian
!        Out : KTBMIN(5), KLM(KILM) : integer arrays for the preconditioner

!     Method. See M1QN3 documentation (J.C Gilbert and C. Lemarechal, INRIA)
!     -------

!     Author.
!     -------
!        M. Torki (based on SUHESS)

!     Modifications.
!     --------------
!        Original : 99-04-16
!        M Fisher : 2001-03-14 - Combined SUHESS and SUHMINC
!        Y.Tremolet:  02-08-06 - Use control_vectors.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMLUN   , ONLY : NULERR   ,NULOUT
USE YOMIOMI  , ONLY : CFVATRA  
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN, NINTLEN
USE YOMVAR   , ONLY : LN1CG1
USE YOMTAG, ONLY: MTAGGETV
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS
USE MPL_MODULE

IMPLICIT NONE

!     DUMMY LOGICAL SCALARS
LOGICAL LDWARM

INTEGER_M, INTENT(IN) :: KMUPD
INTEGER_M, INTENT(OUT) :: KTBMIN(5), KLM(KMUPD+3), KILM
REAL_B   , INTENT(OUT) :: PSIZE
INTEGER_M ::  JUPD, IVADIM2, ivadim
TYPE(control_vector), INTENT(INOUT) :: PYBAR(KMUPD)
TYPE(control_vector), INTENT(INOUT) :: PSBAR(KMUPD)
TYPE(control_vector), INTENT(INOUT) :: PDIAG
TYPE(control_vector) :: ZYBAR2(KMUPD)
TYPE(control_vector) :: ZSBAR2(KMUPD)
TYPE(control_vector) :: ZDIAG2
REAL_B,ALLOCATABLE ::  ZBUF2(:), ZTBMIN(:)
REAL_B :: ZSIZEFCTR

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIMR, IOMASTER, IRET, IVATR, J
INTEGER_M :: IBUF(3), itlmax, itlerr, idimi
!     LOCAL LOGICAL SCALARS

IF(LDWARM) THEN

!     ------------------------------------------------------------------

!*       3.  GET THE REFERENCE TABLE AND DIAG HESSIAN (no MIO).
!        ------------------------------------------------------

!*       3.1   OPEN FILE
!              ---------
  IOMASTER = MIN(1,NPROC)

  IF(MYPROC == IOMASTER) THEN
    IRET = 0
    CALL PBOPEN(IVATR,CFVATRA,'R',IRET)
    IF(IRET /= 0) THEN
      WRITE(NULERR,'('' >> Sub SUHESS:PBOPEN FAILED on '',A)') CFVATRA
      WRITE(NULERR,'(''              IRET='',I10)') IRET
      CALL ABOR1('SUHESS: PBOPEN FAILED')
    ENDIF

    IDIMI=3*NINTLEN
    CALL PBREAD2(IVATR,IBUF,IDIMI,IRET)
    CALL PBREAD2_CHECK_RETURNCODE
  ENDIF

  CALL MPL_BROADCAST(IBUF,mtaggetv+1,KROOT=IOMASTER,CDSTRING='SUHESS:')
  ivadim=IBUF(1)
  itlmax=IBUF(2)
  itlerr=IBUF(3)

!*       3.2   READ Hessian information
!              ------------------------
  IF (LN1CG1) THEN
    IDIMR=(KMUPD+6)*NREALEN
    ALLOCATE(ZTBMIN(KMUPD+6))
  ELSE
    IDIMR=5*NREALEN
    ALLOCATE(ZTBMIN(5))
  ENDIF

  IF(MYPROC == IOMASTER) THEN
    CALL PBREAD2(IVATR,ZTBMIN,IDIMR,IRET)
    CALL PBREAD2_CHECK_RETURNCODE
  ENDIF
  CALL MPL_BROADCAST(ZTBMIN,mtaggetv,KROOT=IOMASTER,CDSTRING='SUHESS:')

  IF (LN1CG1) THEN
    KILM = NINT(ZTBMIN(1))
    KLM(:)=NINT(ZTBMIN(2:KILM+1))
    IVADIM2=NINT(ZTBMIN(KILM+2))
    PSIZE=ZTBMIN(KILM+3)
  ELSE
    KTBMIN(:)=NINT(ZTBMIN)
    IVADIM2=KTBMIN(1)
    KTBMIN(1)=PDIAG%NSIZEG
  ENDIF
  DEALLOCATE(ZTBMIN)

  DO JUPD=1,KMUPD
    CALL ALLOCATE_CTLVEC(ZYBAR2(JUPD),KSMAX=itlmax,KSERR=itlerr)
    CALL ALLOCATE_CTLVEC(ZSBAR2(JUPD),KSMAX=itlmax,KSERR=itlerr)
  ENDDO
  IF (.NOT.LN1CG1) THEN
    CALL ALLOCATE_CTLVEC(ZDIAG2,KSMAX=itlmax,KSERR=itlerr)
  ENDIF

  IF(MYPROC == IOMASTER) THEN
    ALLOCATE(ZBUF2(IVADIM2))
    IDIMR=IVADIM2*NREALEN
    IF (.NOT.LN1CG1) THEN
      CALL PBREAD2(IVATR,ZBUF2,IDIMR,IRET)
      CALL PBREAD2_CHECK_RETURNCODE
      CALL SCATTER_CTLVEC(ZDIAG2,IOMASTER,ZBUF2)
    ENDIF
    DO J=1,KMUPD
      CALL PBREAD2(IVATR,ZBUF2,IDIMR,IRET)
      CALL PBREAD2_CHECK_RETURNCODE
      CALL SCATTER_CTLVEC(ZYBAR2(J),IOMASTER,ZBUF2)
      CALL PBREAD2(IVATR,ZBUF2,IDIMR,IRET)
      CALL PBREAD2_CHECK_RETURNCODE
      CALL SCATTER_CTLVEC(ZSBAR2(J),IOMASTER,ZBUF2)
    ENDDO
  ELSE
    ALLOCATE(ZBUF2(1))
    IF (.NOT.LN1CG1) THEN
      CALL SCATTER_CTLVEC(ZDIAG2,IOMASTER,ZBUF2)
    ENDIF
    DO J=1,KMUPD
      CALL SCATTER_CTLVEC(ZYBAR2(J),IOMASTER,ZBUF2)
      CALL SCATTER_CTLVEC(ZSBAR2(J),IOMASTER,ZBUF2)
    ENDDO
  ENDIF
  DEALLOCATE(ZBUF2)

!*       3.3  COMPUTE THE PRECONDITIONING FACTOR
!             ----------------------------------
  IF (.NOT.LN1CG1) THEN
    ZSIZEFCTR=DOT_PRODUCT(ZYBAR2(KMUPD),ZSBAR2(KMUPD))
    ZSIZEFCTR=ZSIZEFCTR/DOT_PRODUCT(ZYBAR2(KMUPD),ZYBAR2(KMUPD))
    WRITE(NULOUT,*)'PRECONDITIONING FACTOR :ZSIZEFCTR =', ZSIZEFCTR
  ENDIF

!*       3.4   CLOSE FILE
!              ----------
  IF(MYPROC == IOMASTER) THEN
    IRET = 0
    CALL PBCLOSE(IVATR,IRET)
    IF(IRET /= 0) THEN
      WRITE(NULERR,'('' >> Sub SUHESS: PBCLOSE FAILED on '',A20)') CFVATRA
      WRITE(NULERR,'(''              IRET='',I10)') IRET
      CALL ABOR1('SUHESS: PBCLOSE FAILED')
    ENDIF
  ENDIF

!      -----------------------------------------------------------------
!        4. APPLY PSEUDO-INVERSE OF TRUNCATION
!        -------------------------------------

!       4.1  TO (Y,S) PAIRS
!            --------------
  DO JUPD=1,KMUPD
    PSBAR(JUPD) = ZSBAR2(JUPD)
    PYBAR(JUPD) = ZYBAR2(JUPD)
  ENDDO

  DO JUPD=1,KMUPD
    CALL DEALLOCATE_CTLVEC(ZSBAR2(JUPD))
    CALL DEALLOCATE_CTLVEC(ZYBAR2(JUPD))
  ENDDO

!        4.2  TO DIAG
!             -------
  IF (.NOT.LN1CG1) THEN
    PDIAG = ZDIAG2
    WHERE (PDIAG%data==_ZERO_)
      PDIAG%data = ZSIZEFCTR
    ENDWHERE
    CALL DEALLOCATE_CTLVEC(ZDIAG2)
  ENDIF
ENDIF

RETURN
CONTAINS
SUBROUTINE PBREAD2_CHECK_RETURNCODE
IF(IRET < 0) THEN
  WRITE(NULERR,'('' >> Sub SUHESS: PBREAD2 FAILED on '',A20)') CFVATRA
  WRITE(NULERR,'(''              IRET='',I10)') IRET
  CALL ABOR1('SUHESS: PBREAD2 FAILED')
ELSEIF(IRET /= IDIMR) THEN
  WRITE(NULERR,'('' >> Sub SUHESS: PBREAD2 inconsistent on '',A20)') CFVATRA
  WRITE(NULERR,'('' nb of bytes read in='',I10)') IRET
  WRITE(NULERR,'('' nb of bytes asked ='',I10)') IDIMR
  WRITE(NULERR,'('' dimension of vectors ='',I10)') IVADIM2
  CALL ABOR1('SUHESS: PBREAD2 FAILED')
ENDIF
END SUBROUTINE  PBREAD2_CHECK_RETURNCODE
END SUBROUTINE SUHESS
