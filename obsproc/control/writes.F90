SUBROUTINE WRITES(KUNIT,PA,KLEN)

!**** SUBROUTINE WRITES - WRITE RECORD TO SEQUENTIAL FILE

!        JAN HASELER     ECMWF     21/7/92

!     PURPOSE
!     -------

!        WRITE A RECORD TO A SEQUENTIAL FILE

!**   INTERFACE
!     ---------

!        CALL WRITES(KUNIT,PA,KLEN)

!     WHERE KUNIT         = I/O DEVICE NUMBER
!           PA            = ADDRESS OF WRITE
!           KLEN          = RECORD LENGTH

!     METHOD
!     ------

!        AN ASYNCHRONOUS WRITE IS ISSUED FOR THE NEXT RECORD OF UNIT
!     KUNIT.

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KLEN
INTEGER(KIND=JPIM) :: KUNIT

REAL(KIND=JPRB) ::PA(KLEN)

!-----------------------------------------------------------------------

!*       1.       WRITE A RECORD
!                 --------------

WRITE(NOUT,'(''0ERROR IN SUBROUTINE WRITES'')')
WRITE(NOUT,'('' BUFFER IN/OUT OPTION IS TAKEN AWAY'')')
CALL ABOR1('SUBROUTINE WRITES')

!*          1.1   WRITE IT
#ifdef CRAY
BUFFER OUT(KUNIT,1) (PA(1),PA(KLEN))
#endif

RETURN
END SUBROUTINE WRITES
