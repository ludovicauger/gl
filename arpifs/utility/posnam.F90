SUBROUTINE POSNAM(KULNAM,CDNAML)

!**** *POSNAM* - position namelist file for reading

!     Purpose.
!     --------
!     To position namelist file at correct place for reading
!     namelist CDNAML. Replaces use of Cray specific ability
!     to skip to the correct namelist.

!**   Interface.
!     ----------
!        *CALL* *POSNAM*(..)

!        Explicit arguments :     KULNAM - file unit number (input)
!        --------------------     CDNAML - namelist name    (input)


!        Implicit arguments :     None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   None
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-06-22
!     --------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE
INTEGER_M, INTENT(IN)       :: KULNAM
CHARACTER*(*), INTENT(IN) :: CDNAML


! === END OF INTERFACE BLOCK ===
CHARACTER*40 CLINE
CHARACTER*1 CLTEST

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, IND1


!*       1.    POSITION FILE
!              -------------
CLINE='                                        '
REWIND(KULNAM)
ILEN=LEN(CDNAML)
102 CONTINUE
READ(KULNAM,'(A)') CLINE
IND1=INDEX(CLINE(1:10),'&')
IF(IND1 == 0) GO TO 102
IND1=INDEX(CLINE,'&'//CDNAML)
IF(IND1 == 0) GO TO 102
CLTEST=CLINE(IND1+ILEN+1:IND1+ILEN+1)
IF((LGE(CLTEST,'0').AND.LLE(CLTEST,'9')).OR.&
   &(LGE(CLTEST,'A').AND.LLE(CLTEST,'Z'))) GO TO 102
BACKSPACE(KULNAM)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE POSNAM



