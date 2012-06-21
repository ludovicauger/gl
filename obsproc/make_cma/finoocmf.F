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


      USE YOMCIOD  , ONLY : COCMAIO
      USE YOMIOD   , ONLY : NOUT     ,NOCMAIO  ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      REAL
     & ZREC(1)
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
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE FINOOCMF
