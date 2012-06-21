SUBROUTINE SAVHESS(KTBMIN,PDIAG,PYBAR,PSBAR,KMUPD,&
  &KILM,KKLM,PSIZE)

!***  *SAVHESS* save minimisation algorithm information.

!**   Purpose.
!     --------
!     this routine saves files for a possible new reuse of the hessian
!     for a subsequent minimisation.

!**   Interface.
!     *CALL* *SAVHESS (...)* from CVA1

!        Explicit arguments :
!        --------------------
!        KTBMIN : integer reference table for working array
!        PDIAG  : diagonal preconditioner
!        PYBAR  : 'y' vectors of BFGS matrix
!        PSBAR  : 's' vectors of BFGS matrix
!        KMUPD  : number of BFGS vector pairs
!        KILM(KKLM) : integer array for N1CG1
!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation : The modules M1QN2,N1QN2,M1QN3,N1QN3
!                            version 1.1.b (February 1989)
!                            J.C Gilbert and C. Lemarechal

!     Externals.
!     ----------
!      none

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-04
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 96-02-20 L.Isaksen   Adapted for Message Passing
!        Modified : 96-10-11 F.Rabier    Do not use MIO if not on Cray
!        Modified : 98-01-10 M.Hamrud    Minimisation parallelized
!        Modified 97-05    by R. Randriamampianina 3DVAR ALADIN
!        Modified : 99-08-02 M.Fisher    Separate SAVMINI and SAVHESS
!        Modified : 99-04-16 M. Torki    Save informations from N1CG1
!        Modified : 99-11-09 C. Fischer  Clean out calls to (E)CAIN
!        Modified : 00-08-09 Y.Tremolet  Cleaning
!        Modified : 02-08-06 Y.Tremolet  Use control_vectors.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMVAR   , ONLY : LN1CG1
USE YOMLUN   , ONLY : NULOUT   ,NULUSR3, NULERR
USE YOMIOMI  , ONLY : CFVATRA
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN, NINTLEN
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KMUPD

INTEGER_M :: KTBMIN(5),KKLM,KILM(KKLM)
TYPE(control_vector), INTENT(IN) :: PYBAR(KMUPD)
TYPE(control_vector), INTENT(IN) :: PSBAR(KMUPD)
TYPE(control_vector), INTENT(IN) :: PDIAG
REAL_B,ALLOCATABLE ::  ZBUF2(:)
REAL_B,ALLOCATABLE ::  ZTBMIN(:)
REAL_B :: PSIZE

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIMR, IERR, ILEN, IOMASTER, IVATR, J, ISIZE
INTEGER_M :: IDIMI, IBUF(3)

!     ------------------------------------------------------------------

!*    1.  WRITE THE DIAGONAL OF THE HESSIAN (Dk) AND TBMIN.
!     -----------------------------------------------------

IOMASTER=MIN(1,NPROC)

IF(MYPROC == IOMASTER) THEN
  IERR=0
  ISIZE=PYBAR(1)%nsizeg
  CALL GSTATS(1722,0)
  CALL PBOPEN(IVATR,CFVATRA,'W',IERR)
  CALL GSTATS(1722,1)
  IF(IERR /= 0) THEN
    WRITE(NULOUT,'('' >> Sub SAVHESS:PBOPEN FAILED on '',A)') CFVATRA
    WRITE(NULOUT,'(''              IERR='',I10)') IERR
    CALL ABOR1('SAVHESS: PBOPEN FAILED')
  ENDIF

  IBUF(1)=PYBAR(1)%nsizeg
  IBUF(2)=PYBAR(1)%nsmax
  IBUF(3)=PYBAR(1)%nserr
  IDIMI=3*NINTLEN
  CALL GSTATS(1723,0)
  CALL PBWRITE(IVATR,IBUF,IDIMI,IERR)
  CALL GSTATS(1723,1)
  IF(IERR < 0) THEN
    WRITE(NULERR,'('' >> Sub SAVHESS:PBWRITE FAILED on '',A20)') CFVATRA
    WRITE(NULERR,'(''              IERR='',I10)') IERR
    CALL ABOR1('SAVHESS: PBWRITE 1 FAILED')
  ENDIF

  IF (LN1CG1) THEN
    ALLOCATE(ZTBMIN(KKLM+3))
    ZTBMIN(1)=KKLM
    ZTBMIN(2:KKLM+1)=KILM(:)
    ZTBMIN(KKLM+2)=ISIZE
    ZTBMIN(KKLM+3)=PSIZE
    ILEN=(KKLM+3)*NREALEN
  ELSE
    ALLOCATE(ZTBMIN(5))
    ZTBMIN(:)=KTBMIN(:)
    ILEN=5*NREALEN
  ENDIF
  CALL GSTATS(1723,0)
  CALL PBWRITE(IVATR,ZTBMIN,ILEN,IERR)
  CALL GSTATS(1723,1)
  DEALLOCATE(ZTBMIN)
  IF(IERR < 0) THEN
    WRITE(NULOUT,'('' >> Sub SAVHESS:PBWRITE FAILED on '',A20)') CFVATRA
    WRITE(NULOUT,'(''              IERR='',I10)') IERR
    CALL ABOR1('SAVHESS: PBWRITE FAILED')
  ENDIF
  ALLOCATE(ZBUF2(ISIZE))
  IDIMR=ISIZE*NREALEN
  IF (.NOT.LN1CG1) THEN
    CALL GATHER_CTLVEC(PDIAG,IOMASTER,ZBUF2)
    CALL GSTATS(1723,0)
    CALL PBWRITE(IVATR,ZBUF2,IDIMR,IERR)
    CALL GSTATS(1723,1)
    IF(IERR < 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVHESS:PBWRITE FAILED on '',A20)') CFVATRA
      WRITE(NULOUT,'(''              IERR='',I10)') IERR
      CALL ABOR1('SAVHESS: PBWRITE FAILED')
    ENDIF
  ENDIF
  DO J=1,KMUPD
    CALL GATHER_CTLVEC(PYBAR(J),IOMASTER,ZBUF2)
    CALL GSTATS(1723,0)
    CALL PBWRITE(IVATR,ZBUF2,IDIMR,IERR)
    CALL GSTATS(1723,1)
    IF(IERR < 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVHESS:PBWRITE FAILED on '',A20)') CFVATRA
      WRITE(NULOUT,'(''              IERR='',I10)') IERR
      CALL ABOR1('SAVHESS: PBWRITE FAILED')
    ENDIF
    CALL GATHER_CTLVEC(PSBAR(J),IOMASTER,ZBUF2)
    CALL GSTATS(1723,0)
    CALL PBWRITE(IVATR,ZBUF2,IDIMR,IERR)
    CALL GSTATS(1723,1)
    IF(IERR < 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVHESS:PBWRITE FAILED on '',A20)') CFVATRA
      WRITE(NULOUT,'(''              IERR='',I10)') IERR
      CALL ABOR1('SAVHESS: PBWRITE FAILED')
    ENDIF
  ENDDO
  IERR=0
  CALL GSTATS(1757,0)
  CALL PBCLOSE(IVATR,IERR)
  CALL GSTATS(1757,1)
  IF(IERR /= 0) THEN
    WRITE(NULOUT,'('' >> Sub SAVHESS:PBCLOSE FAILED on '',A20)') CFVATRA
    WRITE(NULOUT,'(''              IERR='',I10)') IERR
    CALL ABOR1('SAVHESS: PBCLOSE FAILED')
  ENDIF
ELSE
  ALLOCATE(ZBUF2(1))
  IF (.NOT.LN1CG1) THEN
    CALL GATHER_CTLVEC(PDIAG,IOMASTER,ZBUF2)
  ENDIF
  DO J=1,KMUPD
    CALL GATHER_CTLVEC(PYBAR(J),IOMASTER,ZBUF2)
    CALL GATHER_CTLVEC(PSBAR(J),IOMASTER,ZBUF2)
  ENDDO
ENDIF

DEALLOCATE(ZBUF2)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SAVHESS
