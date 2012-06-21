SUBROUTINE IOREQI(KIORQTYP,KFILETYP,CDNAME,KUNIT,CDUNIT,&
                  &KBUFER,KBUFLIN,KBUFLOUT,KUNITS)

!**** SUBROUTINE IOREQI - HAT ROUTINE FOR IO (INTEGER)

!        D. VASILJEVIC     ECMWF    14/02/1992

!**   PURPOSE
!     -------

!        IO HAT ROUTINE

!**   INTERFACE
!     ---------

!        CALL IOREQI(KIORQTYP,KFILETYP,CDNAME,KUNIT,CDUNIT,
!                    KBUFER,KBUFLIN,KBUFLOUT,KUNITS)
!     WHERE:
!           KIORQTYP = READ/WRITE/OPEN/CLOSE/REWIND
!           KFILETYP = FILE TYPE
!           CDNAME   = BUFR/NON-BUFR
!           KUNIT    = UNIT NO.
!           CDUNIT   = UNIT NAME
!           KBUFER   = ADDRESS OF READ
!           KBUFLIN  = RECORD LENGTH (ON INPUT)
!           KBUFLOUT = RECORD LENGTH (ON OUTPUT)
!           KUNITS   = UNIT STATUS

!        IOREQI IS CALLED BY:

!**   METHOD
!     ------

!        APPROPIRIATE IO ACTION IS TAKEN.

!**   EXTERNALS
!     ---------


!        ENDRUN - ABORT
!        IOOPEN - OPEN
!        IOCLOSE- CLOSE
!        IOREAD - READ
!        IOWRITE- WRITE
!        IREWIND- REWIND

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


!     USE YOMCIOD  , ONLY : CLUNIT
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMIOD   , ONLY : NOUT     ,NIORQTYP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBUFLIN
INTEGER(KIND=JPIM) :: KBUFLOUT
INTEGER(KIND=JPIM) :: KFILETYP
INTEGER(KIND=JPIM) :: KIORQTYP
INTEGER(KIND=JPIM) :: KUNIT
INTEGER(KIND=JPIM) :: KUNITS

CHARACTER*14 CLUNIT
CHARACTER*(*)CDNAME,CDUNIT

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KBUFER(KBUFLIN)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: ILENIN, ILENOUT, IUNIT, IUNITS

!*
!-----------------------------------------------------------------------


!        1.       I/O REQUEST PREPARATION
!                 -----------------------

IUNIT   = KUNIT
CLUNIT  = CDUNIT
IUNITS  = KUNITS

ILENIN  = KBUFLIN
ILENOUT = KBUFLOUT
!*
!-----------------------------------------------------------------------

!        2.       OPEN FILE
!                 ---------

IF(KIORQTYP == NIORQTYP( 1).OR.&
   &KIORQTYP == NIORQTYP( 2).OR.&
   &KIORQTYP == NIORQTYP( 3).OR.&
   &KIORQTYP == NIORQTYP( 4).OR.&
   &KIORQTYP == NIORQTYP( 5).OR.&
   &KIORQTYP == NIORQTYP( 6)    )        THEN

!*          2.1   OPEN

  CALL IOOPEN(KIORQTYP,KFILETYP,IUNIT,CLUNIT)
!*
!-----------------------------------------------------------------------

!        3.       READ FILE
!                 ---------

ELSEIF(KIORQTYP == NIORQTYP(11))       THEN

!*          3.1   READ IN

  CALL IOREADI(KFILETYP,CDNAME,IUNIT,CLUNIT,KBUFER,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        4.       WRITE OUT FILE
!                 --------------

ELSEIF(KIORQTYP == NIORQTYP(21))       THEN

!*          4.1   WRITE OUT

  CALL IOWRITEI(KFILETYP,IUNIT,CLUNIT,KBUFER,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        5.       CLOSE FILE
!                 ----------

ELSEIF(KIORQTYP == NIORQTYP(31))       THEN

!*          5.1   CLOSE

  CALL IOCLOSE(KFILETYP,IUNIT,CLUNIT)
!*
!-----------------------------------------------------------------------

!        6.       REWIND FILE
!                 -----------

ELSEIF(KIORQTYP == NIORQTYP(41))       THEN

!*          6.1   REWIND

  CALL IOREWIND(KFILETYP,IUNIT,CLUNIT)
!*
!-----------------------------------------------------------------------

!        7.       UNKNOWN IO REQUEST
!                 ------------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOREQI'')')
  WRITE(NOUT,'('' UNKNOWN IO REQUEST: '',I10)') KIORQTYP
  CALL ABOR1('SUBROUTINE IOREQI')
ENDIF
!*
!-----------------------------------------------------------------------

!        8.       RESET INPUT ARGUMENTS
!                 ---------------------

KUNIT    = IUNIT
CDUNIT   = CLUNIT
KUNITS   = IUNITS

KBUFLOUT = ILENOUT
!*
!-----------------------------------------------------------------------

!        9.       RETURN
!                 ------

RETURN
END SUBROUTINE IOREQI
