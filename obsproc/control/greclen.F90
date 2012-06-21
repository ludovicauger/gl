SUBROUTINE GRECLEN(KUNIT,KRECLEN)

!**** SUBROUTINE GRECLEN - GET REC. LEN.

!        D. VASILJEVIC     ECMWF    14/02/1992

!**   PURPOSE
!     -------

!        REC. LEN.

!**   INTERFACE
!     ---------

!        CALL GRECLEN(KUNIT,KRECLEN)
!     WHERE:
!           KUNIT    = UNIT NO.
!           KRECLEN  = RECORD LENGTH (ON OUTPUT)

!        GRECLEN IS CALLED BY

!**   METHOD
!     ------

!        LENGTH FUNCTION IS USED.

!**   EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------

!*

!        1.       RECORD LENGTH
!                 -------------

#ifdef CRAY

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KRECLEN
INTEGER_M :: KUNIT

KRECLEN = LENGTH(KUNIT)
#endif
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE GRECLEN



