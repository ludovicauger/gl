SUBROUTINE YSTBL (LDSTORE,PYBAR,PSBAR,KDPROB,KUPD)

!***  *YSTBL* store/restore pairs of vectors to update the hessian.

!**   Purpose.
!     --------
!     This subroutine should store (if store = .true.) or restore
!     (if ldstore = .false.) a pair (pybar,psbar) at or from position
!     kup in memory. Be sure to have 1 <= kupd <= nmupd, where
!     nmupd is the number of updates specified by subroutine mupdts.

!     The subroutine is used only when the (y,s) pairs are not
!     stored in core memory in the arrays pybar(.,.) and psbar(.,.).
!     In this case, the subroutine has to be written by the user.

!**   Interface.
!     *CALL* *YSTBL(LDSTORE,PYBAR,PSBAR,KDPROB,KUPD)* from M1QN3

!        Explicit arguments :
!        --------------------
!        LDSTORE  : store/restore switch
!        PYBAR  : array containing the actual gradient increment.
!        PSBAR  : array containing the actual variable increment.
!        KDPROB : dimension of the problem
!        KUPD   : actual position in the auxillary memory.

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
!        Jean-Noel Thepaut  and Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-02-26
!----

!         arguments


#include "tsmbkind.h"

USE YOMIOMI  , ONLY : NFVATRA  ,NBLIOMI  ,NMUPD


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MIODONE
INTEGER_M, EXTERNAL :: MIOGETFB



!     DUMMY INTEGER SCALARS
INTEGER_M :: KDPROB
INTEGER_M :: KUPD

!     DUMMY LOGICAL SCALARS
LOGICAL LDSTORE


REAL_B :: PYBAR(KDPROB),PSBAR(KDPROB)

REAL_B :: ZBUF(NBLIOMI)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IBUFS, ICOUNT, IMAXRECS, IREC, J


!     --------------------------------------------------

!*    1.  PREPARE IO BUFFERS.
!     -----------------------


IREC     = KUPD
IMAXRECS = NMUPD+1
IBUFS    = 1

!     --------------------------------------------------

!*    2.  ACTUAL STORE/RESTORE OF THE PAIR OF VECTORS.
!     ------------------------------------------------


IF (LDSTORE) THEN

  DO J=1,KDPROB
    ZBUF(J)        = PYBAR(J)
    ZBUF(J+KDPROB) = PSBAR(J)
  ENDDO
  CALL MIOBUFR(NFVATRA,IBUFS,ZBUF,ZBUF,NBLIOMI)
  CALL MIOSREC(NFVATRA,-1,0,IMAXRECS,0,0)
  IBUF = MIOGETFB(NFVATRA,IREC)
  IBUF = 0
  CALL MIOWRITE(NFVATRA,IREC,NBLIOMI,IBUF,'WAIT')
ELSE
  CALL MIOBUFR(NFVATRA,IBUFS,ZBUF,ZBUF,NBLIOMI)
  CALL MIOSREC(NFVATRA,-1,0,IMAXRECS,0,0)
  IBUF = 0
  CALL MIOREAD(NFVATRA,IREC,NBLIOMI,IBUF,'WAIT')
  DO J=1,KDPROB
    PYBAR(J) = ZBUF(J)
    PSBAR(J) = ZBUF(J+KDPROB)
  ENDDO
  ICOUNT = MIODONE(NFVATRA,IREC)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE YSTBL
