SUBROUTINE SEARCHB(KIDEX,CDCHAR)

!**** *SEARCHB - searches first blank index in a character string.

!     Purpose.
!     --------
!     searches first blank index.

!**   Interface.
!     ----------
!        *CALL* *SEARCHB(KIDEX,CDCHAR)

!        Explicit arguments :     KIDEX  - INDEX OF FIRST BLANK
!        --------------------
!                                 CDCHAR - CHARACTER STRING

!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!         INDEX     (see fortran functions)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS



!     Author.
!     -------
!        J.N THEPAUT

!     Modifications.
!     --------------
!        Original : 92-07-14
!     ------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KIDEX

CHARACTER*128 CDCHAR
!     -----------------------------------------------------------------

!*    1. compute index.
!     -----------------

KIDEX=INDEX(CDCHAR,' ')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SEARCHB



