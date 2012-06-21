      SUBROUTINE READNL(CDNAMLIS)

!**** SUBROUTINE READNL - READ NAMELIST

!        D. VASILJEVIC  ECMWF     22/2/94

!     PURPOSE
!     -------

!        READ NAMELIST IN

!**   INTERFACE
!     ---------

!        CALL READNL(CDNAMLIS)
!     WHERE:
!           CDNAMLIS = NAMELIST NAME

!        READNL IS CALLED FROM

!     METHOD
!     ------

!        REQUESTED NAMELIST IS READ IN.

!     EXTERNALS
!     ---------

!        IOREQ  - IO REQUEST

!-----------------------------------------------------------------------


      USE YOMCIOD  , ONLY : CNAMLIS
      USE YOMIOD   , ONLY : NOUT     ,NAMLIS   ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDNAMLIS

!-----------------------------------------------------------------------

      REAL
     & ZREC(1)

!-----------------------------------------------------------------------

!        1.        READ IN NAMELIST
!                  ----------------


!*          1.0    PRESET

      ILENIN   = 1
      ILENOUT  = ILENIN
      IUNIT    = NAMLIS
      CLUNIT   = CNAMLIS
      IUNITS   = 0
      CLFILEN  = 'NAMELIST'
      IFILETYP = NFILETYP( 1)

!*          1.1    REWIND

      IORQTYP  = NIORQTYP(41)
      CLFILEN  = 'NAMELIST'
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IUNITS)

!*          1.2    READ IN

      IORQTYP  = NIORQTYP(11)
      CLFILEN  = CDNAMLIS
      call posnam3(NOUT,IUNIT, CLFILEN)
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE READNL
