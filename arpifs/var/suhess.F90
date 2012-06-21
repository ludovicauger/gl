SUBROUTINE SUHESS(KMUPD,KVADIM,PDIAG,PYBAR,PSBAR,KTBMIN,&
  &KILM,KKLM,PSIZE,LDMEMO,LDWARM)

!***  *SUHESS* initialize the Hessian estimate for warm M1QN3 restart.

!**   Purpose.
!     --------
!        Reread the M1QN3 work arrays saved in a previous minimization
!        by SAVMINI. M1QN3 will use the diagonal estimate of the Hessian
!        as a preconditioner. See also SAVMINI, MUPDTS and YSTBL.

!**   Interface.    CALL SUHESS(...)
!     ----------

!     Explicit arguments :
!     --------------------
!        In : KMUPD = number of updates
!        In : KVADIM = dimension of control variable
!        Out : PDIAG, PYBAR, PSBAR  : work arrays to build an approximation
!                                    of the  hessian
!        Out : KTBMIN(5), KILM(KKLM) : integer arrays for the preconditioner

!     Method. See M1QN3 documentation (J.C Gilbert and C. Lemarechal, INRIA)
!     -------

!     Author.
!     -------
!        F. Bouttier *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-12-22
!        F.Rabier : 96-10-15 - Read tbmin in suhess
!        M.Hamrud : 98-01-10 - Minimisation parallelized
!        M. Torki : 99-04-20 - Restore N1CG1 hessian
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,LCRAYPVP
USE YOMLUN   , ONLY : NULUSR3  ,NULERR
USE YOMIOMI  , ONLY : CFVATRA  ,NFVATRA  ,NBLIODK
USE YOMIOS   , ONLY : LTRACEIO
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG  ,NCOMBFLEN
USE YOMMSC   , ONLY : NREALEN  ,NINTLEN
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGGETV
USE YOMVAR   , ONLY : LN1CG1
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MIODONE



!     DUMMY LOGICAL SCALARS
LOGICAL LDMEMO
LOGICAL LDWARM

!     DUMMY REAL SCALARS
REAL_B :: PSIZE



INTEGER_M, INTENT(IN) :: KMUPD,KVADIM
INTEGER_M, INTENT(OUT) :: KTBMIN(5), KILM(KMUPD+3), KKLM
TYPE (DISTRIBUTED_VECTOR), INTENT(OUT) :: PYBAR(KMUPD)
TYPE (DISTRIBUTED_VECTOR), INTENT(OUT) :: PSBAR(KMUPD)
TYPE (DISTRIBUTED_VECTOR), INTENT(OUT) :: PDIAG
REAL_B :: ZBUF(NBLIODK)
REAL_B,ALLOCATABLE ::  ZBUF2(:), ZTBMIN(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IBUFS, IDIMR, IDUMMY, IMAXRECS, IOMASTER,&
             &IREC, IRET, IUSERS, IVATR, J

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINDEX

!     ------------------------------------------------------------------

!*        1.  OPEN MIO-WORK FILE.
!         ----------------------------

!         Open MIO file

IF(.NOT.LDMEMO) THEN
  IMAXRECS=KMUPD+1
  IUSERS=1
  LLINDEX=.TRUE.
  CALL MIOOPEN(CFVATRA,NFVATRA,'RAW',IMAXRECS,IUSERS,LTRACEIO,LLINDEX)
ENDIF

IF(LDWARM) THEN
  IF(LCRAYPVP) THEN
!     ------------------------------------------------------------------

!*       2.  GET THE MIO-REFERENCE TABLE AND DIAG HESSIAN.
!        -------------------------------------------------


    REWIND(NULUSR3)
    READ (NULUSR3) KTBMIN

    IMAXRECS=KMUPD+1
    IREC=KMUPD+1
    IBUFS=1
    CALL MIOBUFR(NFVATRA,IBUFS,ZBUF,ZBUF,NBLIODK)
    CALL MIOSREC(NFVATRA,-1,0,IMAXRECS,0,0)
    IBUF=0
    CALL MIOREAD(NFVATRA,IREC,NBLIODK,IBUF,'WAIT')
!     Transfer into work array
    PDIAG%LOCAL(:)=ZBUF(1:KVADIM)
    IDUMMY=MIODONE(NFVATRA,IREC)
  ELSE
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


!*       3.2   READ Hessian information
!              ------------------------

      IF (LN1CG1) THEN
        IDIMR=(KMUPD+6)*NREALEN
        ALLOCATE(ZTBMIN(KMUPD+6))
      ELSE
        IDIMR=5*NREALEN
        ALLOCATE(ZTBMIN(5))
      ENDIF
      CALL PBREAD2(IVATR,ZTBMIN,IDIMR,IRET)
      CALL PBREAD2_CHECK_RETURNCODE
      CALL SCATTER_VECTOR(ZTBMIN,PVEC=ZTBMIN)
      ALLOCATE(ZBUF2(KVADIM))
      IDIMR=KVADIM*NREALEN
      IF (.NOT.LN1CG1) THEN
        CALL PBREAD2(IVATR,ZBUF2,IDIMR,IRET)
        CALL PBREAD2_CHECK_RETURNCODE
        CALL SCATTER_VECTOR(PDIAG,PVEC=ZBUF2)
      ENDIF
      DO J=1,KMUPD
        CALL PBREAD2(IVATR,ZBUF2,IDIMR,IRET)
        CALL PBREAD2_CHECK_RETURNCODE
        CALL SCATTER_VECTOR(PYBAR(J),PVEC=ZBUF2)
        CALL PBREAD2(IVATR,ZBUF2,IDIMR,IRET)
        CALL PBREAD2_CHECK_RETURNCODE
        CALL SCATTER_VECTOR(PSBAR(J),PVEC=ZBUF2)
      ENDDO
      DEALLOCATE(ZBUF2)
    ELSE
      IF (LN1CG1) THEN
        ALLOCATE(ZTBMIN(KMUPD+6))
      ELSE
        ALLOCATE(ZTBMIN(5))
      ENDIF
      CALL SCATTER_VECTOR(ZTBMIN)
      IF (.NOT.LN1CG1) THEN
        CALL SCATTER_VECTOR(PDIAG)
      ENDIF
      DO J=1,KMUPD
        CALL SCATTER_VECTOR(PYBAR(J))
        CALL SCATTER_VECTOR(PSBAR(J))
      ENDDO
    ENDIF

    IF (.NOT.LN1CG1) THEN
      KTBMIN(:)=NINT(ZTBMIN)
    ELSE
      KKLM = NINT(ZTBMIN(1))
      KILM(:) = NINT(ZTBMIN(2:KKLM+1))
      PSIZE = ZTBMIN(KKLM+3)
    ENDIF
    DEALLOCATE(ZTBMIN)

!*       3.4   CLOSE FILE
!              ---------
    IF(MYPROC == IOMASTER) THEN
      IRET = 0
      CALL PBCLOSE(IVATR,IRET)
      IF(IRET /= 0) THEN
        WRITE(NULERR,'('' >> Sub SUHESS:PBCLOSE FAILED on '',A20)') CFVATRA
        WRITE(NULERR,'(''              IRET='',I10)') IRET
        CALL ABOR1('SUHESS: PBCLOSE FAILED')
      ENDIF
    ENDIF

  ENDIF
ENDIF

RETURN
CONTAINS
SUBROUTINE PBREAD2_CHECK_RETURNCODE
IF(IRET < 0) THEN
  WRITE(NULERR,'('' >> Sub SUHESS:PBREAD2 FAILED on '',A20)') CFVATRA
  WRITE(NULERR,'(''              IRET='',I10)') IRET
  CALL ABOR1('SUHESS: PBREAD2 FAILED')
ELSEIF(IRET /= IDIMR) THEN
  WRITE(NULERR,'('' >> Sub SUHESS:PBREAD2 inconsistent on '',A20)') CFVATRA
  WRITE(NULERR,'('' nb of bytes read in='',I10)') IRET
  WRITE(NULERR,'('' nb of bytes asked ='',I10)') IDIMR
  CALL ABOR1('SUHESS: PBREAD2 FAILED')
ENDIF
END SUBROUTINE  PBREAD2_CHECK_RETURNCODE
END SUBROUTINE SUHESS
