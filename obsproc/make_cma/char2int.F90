SUBROUTINE CHAR2INT(CDSTRING,KSTRING,KSTART,KEND,KNO)

!**** SUBROUTINE CHAR2INT - STORE CHARACTER INTO INTEGER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CHARACTER INTO INTEGER

!**   INTERFACE
!     ---------

!        CALL CHAR2INT(CDSTRING,KSTRING,KSTART,KEND,KNO)
!     WHERE:
!            CDSTRING= CH. STRING
!            KSTRING = IMTEGER STORE
!            KSTART  = START CH. POS.
!            KEND    = END CH. POS.
!            KNO     = NO. OF CH.

!        CHAR2INT IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        INTERNAL READ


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

!        1.             CHARACTER TO INTEGER STORE
!                       --------------------------


!*          1.1         STORE IT (INTERNAL READ)

DO JSTO = KSTART,KEND
  ISTO = (JSTO - KSTART) + 1
  READ(CDSTRING(JSTO:JSTO),'(A1)') KSTRING(ISTO)
ENDDO
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE CHAR2INT



