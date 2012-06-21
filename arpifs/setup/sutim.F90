SUBROUTINE SUTIM(KULOUT)

!**** *SUTIM * - Initialize the common containing real time

!     Purpose.
!     --------
!        Initialisation of the common YOMTIM

!**   Interface.
!     ----------
!        *CALL* *SUTIM(KULOUT)*

!        Explicit arguments :
!        --------------------

!           KULOUT : logical unit for the output

!        Implicit arguments :
!        --------------------
!           common YOMTIM

!     Method.
!     -------
!        Use of the facilities of the CRAY timing functions

!     Externals.
!     ----------
!        USER_CLOCK,DATE_AND_TIME

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT


!     LOCAL INTEGER SCALARS
INTEGER_M :: J



INTERFACE
#include "user_clock.h"
END INTERFACE

INTEGER_M :: IVALUES(8)
CHARACTER*10 CLDAT(3)

!     ------------------------------------------------------------------

!*       1. INITIALIZE CLOCKS.
!           ------------------


CALL USER_CLOCK(PELAPSED_TIME=RTIMEF,PVECTOR_CP=RVSTART,PTOTAL_CP=RSTART)

CALL DATE_AND_TIME(CLDAT(1),CLDAT(2),CLDAT(3),IVALUES)

WRITE(UNIT=KULOUT,FMT='('' ***   Real world time    ***'')')
WRITE(UNIT=KULOUT,&
 &FMT='('' Date : '',I4.4,''-'',I2.2,''-'',I2.2,'' Time : ''&
      &,I2.2,'':'',I2.2,'':'',I2.2)')&
      &(IVALUES(J),J=1,3),(IVALUES(J),J=5,7)
WRITE(KULOUT,'(1X,F17.10,'' s since start of run'')')RSTART
WRITE(KULOUT,'(1X,F17.10,'' s from last call  '')')RTIMEF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUTIM
