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

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KRECLEN
INTEGER(KIND=JPIM) :: KUNIT

KRECLEN = LENGTH(KUNIT)
#endif
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE GRECLEN



