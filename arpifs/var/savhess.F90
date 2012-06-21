SUBROUTINE SAVHESS (KTBMIN,PDIAG,PYBAR,PSBAR,KDPROB,KMUPD,&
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
!        KDPROB : dimension of the control variable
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
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NFLEVL   ,NFPASS   ,NPROMA   ,&
            &NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,NPROC    ,LCRAYPVP
USE YOMCT1   , ONLY : NTRAJE
USE YOMDPHY  , ONLY : NGPP     ,NVPD
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
USE YOMVAR   , ONLY : NUPTRA   ,LTRREF   ,LN1CG1
USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
USE YOMIOMI  , ONLY : CFVATRA  ,NMUPD
USE YOMVWRK  , ONLY : CFVWRK   ,NPCKFTR  ,NEXPBTR
USE YOMIOS   , ONLY : LTRACEIO ,NIOTRFN
USE YOMSC2   , ONLY : NSLBR
USE YOMVRTL  , ONLY : L131TL
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN,NINTLEN
USE YOMJG    , ONLY : LSUBFG
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MIOGETFB



!     DUMMY INTEGER SCALARS
INTEGER_M :: KDPROB
INTEGER_M :: KMUPD


INTEGER_M :: KTBMIN(5),KKLM,KILM(KKLM)
TYPE (DISTRIBUTED_VECTOR), INTENT(IN) :: PYBAR(KMUPD)
TYPE (DISTRIBUTED_VECTOR), INTENT(IN) :: PSBAR(KMUPD)
TYPE (DISTRIBUTED_VECTOR), INTENT(IN) :: PDIAG
REAL_B,ALLOCATABLE ::  ZBUF2(:)
REAL_B,ALLOCATABLE ::  ZBUF3(:)
REAL_B,ALLOCATABLE ::  ZTBMIN(:)
REAL_B :: PSIZE

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IBUFS, IDIMR, IERR, ILEN, IMAXRECS, &
             &IOMASTER, IREC, IRET, IUSERS, IVATR, J

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINDEX


INTERFACE
#include "emptb.h"
#include "fillb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       0.1   DEFINE LENGTH OF BUFFER AND FILE NAME.
!              ---------------------------------------

IF(LCRAYPVP) THEN
!     ------------------------------------------------------------------

!*    1.  SAVE THE REFERENCE TABLE (MINIMISATION).
!     -------------------------------------------

  REWIND(NULUSR3)
  WRITE (NULUSR3) KTBMIN


!     --------------------------------------------------------------------


ELSE

!*    9.  WRITE THE DIAGONAL OF THE HESSIAN (Dk) AND TBMIN.
!     -----------------------------------------------------

  IOMASTER=MIN(1,NPROC)

  IF(MYPROC == IOMASTER) THEN
    IRET=0
    CALL PBOPEN(IVATR,CFVATRA,'W',IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVHESS:PBOPEN FAILED on '',A)') CFVATRA
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('SAVHESS: PBOPEN FAILED')
    ENDIF
    IF (LN1CG1) THEN
      ALLOCATE(ZTBMIN(KKLM+3))
      ZTBMIN(1)=KKLM
      ZTBMIN(2:KKLM+1)=KILM(:)
      ZTBMIN(KKLM+2)=KDPROB
      ZTBMIN(KKLM+3)=PSIZE
      ILEN=(KKLM+3)*NREALEN
    ELSE
      ALLOCATE(ZTBMIN(5))
      ZTBMIN(:)=KTBMIN(:)
      ILEN=5*NREALEN
    ENDIF
    CALL PBWRITE(IVATR,ZTBMIN,ILEN,IERR)
    DEALLOCATE(ZTBMIN)
    IF(IERR < 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVHESS:PBWRITE FAILED on '',A20)') CFVATRA
      WRITE(NULOUT,'(''              IERR='',I10)') IERR
      CALL ABOR1('SAVHESS: PBWRITE FAILED')
    ENDIF
    ALLOCATE(ZBUF2(KDPROB))
    IDIMR=KDPROB*NREALEN
    IF (.NOT.LN1CG1) THEN
      CALL GATHER_VECTOR(PDIAG,PVEC=ZBUF2)
      CALL PBWRITE(IVATR,ZBUF2,IDIMR,IERR)
      IF(IERR < 0) THEN
        WRITE(NULOUT,'('' >> Sub SAVHESS:PBWRITE FAILED on '',A20)') CFVATRA
        WRITE(NULOUT,'(''              IERR='',I10)') IERR
        CALL ABOR1('SAVHESS: PBWRITE FAILED')
      ENDIF
    ENDIF
    DO J=1,KMUPD
      CALL GATHER_VECTOR(PYBAR(J),PVEC=ZBUF2)
      CALL PBWRITE(IVATR,ZBUF2,IDIMR,IERR)
      IF(IERR < 0) THEN
        WRITE(NULOUT,'('' >> Sub SAVHESS:PBWRITE FAILED on '',A20)') CFVATRA
        WRITE(NULOUT,'(''              IERR='',I10)') IERR
        CALL ABOR1('SAVHESS: PBWRITE FAILED')
      ENDIF
      CALL GATHER_VECTOR(PSBAR(J),PVEC=ZBUF2)
      CALL PBWRITE(IVATR,ZBUF2,IDIMR,IERR)
      IF(IERR < 0) THEN
        WRITE(NULOUT,'('' >> Sub SAVHESS:PBWRITE FAILED on '',A20)') CFVATRA
        WRITE(NULOUT,'(''              IERR='',I10)') IERR
        CALL ABOR1('SAVHESS: PBWRITE FAILED')
      ENDIF
    ENDDO
    IRET=0
    CALL PBCLOSE(IVATR,IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVHESS:PBCLOSE FAILED on '',A20)') CFVATRA
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('SAVHESS: PBCLOSE FAILED')
    ENDIF
  ELSE
    IF (.NOT.LN1CG1) THEN
      CALL GATHER_VECTOR(PDIAG)
      DO J=1,KMUPD
        CALL GATHER_VECTOR(PYBAR(J))
        CALL GATHER_VECTOR(PSBAR(J))
      ENDDO
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SAVHESS
