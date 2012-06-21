SUBROUTINE FINOOCMF(CDRUN,KSLOT)

!**** SUBROUTINE FINOOCMF - FINISH PROCESSING OUTPUT OLD CMA FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FINISH PROCESSING OUTPUT OLD CMA FILE

!**   INTERFACE
!     ---------

!        CALL FINOOCMF(CDRUN,KSLOT)
!     WHERE:
!           CDRUN  = RUN TYPE
!           KSLOT  = 6HR TIME SLOT INDEX

!        FINOOCMF IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS CLOSED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCIOD  , ONLY : COCMAIO
USE YOMIOD   , ONLY : NOUT     ,NOCMAIO  ,NIORQTYP ,NFILETYP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSLOT

CHARACTER*14 CLUNIT
CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

REAL_B ::ZREC(1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFILETYP, ILENIN, ILENOUT, IORQTYP, IUNIT, IUNITS

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILEN

!*
!-----------------------------------------------------------------------

!        1.             FINISH PROCESSING OUTPUT OLD CMA FILE
!                       -------------------------------------

WRITE(NOUT,'(''0SUBROUTINE FINOOCMF'')')
WRITE(NOUT,'('' FINISH OFF OUTPUT OLD CMA FILE PROCESSING'')')

!*          1.1         CLOSE THE UNIT

IUNIT    = NOCMAIO(KSLOT)
CLUNIT   = COCMAIO(KSLOT)
ILENIN   = 1
ILENOUT  = ILENIN
IUNITS   = 0
IORQTYP  = NIORQTYP(31)
CLFILEN  = 'ORDINARY'
IFILETYP = NFILETYP( 2)
CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE FINOOCMF
