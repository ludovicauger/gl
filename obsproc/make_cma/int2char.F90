SUBROUTINE INT2CHAR(CDSTRING,KSTRING,KSTART,KEND,KNO)

!**** SUBROUTINE INT2CHAR - STORE INTEGER INTO CHARACTER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE INTEGER INTO CHARACTER

!**   INTERFACE
!     ---------

!        CALL INT2CHAR(CDSTRING,KSTRING,KSTART,KEND,KNO)
!     WHERE:
!            CDSTRING= CH. STRING
!            KSTRING = IMTEGER STORE
!            KSTART  = START CH. POS.
!            KEND    = END CH. POS.
!            KNO     = NO. OF CH.

!        INT2CHAR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        INTERNAL WRITE


!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KEND
INTEGER(KIND=JPIM) :: KNO
INTEGER(KIND=JPIM) :: KSTART

CHARACTER*(*)CDSTRING

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KSTRING(      KNO)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: ISTO, JSTO

!*
!-----------------------------------------------------------------------

!        0.             PRESET
!                       ------


!*
!-----------------------------------------------------------------------

!        1.             INTEGER TO CHARACTER STORE
!                       --------------------------


!*          1.1         STORE IT (INTERNAL READ)

DO JSTO = KSTART,KEND
  ISTO = (JSTO - KSTART) + 1
  WRITE(CDSTRING(JSTO:JSTO),'(A1)') KSTRING(ISTO)
ENDDO
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE INT2CHAR



