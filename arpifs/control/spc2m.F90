SUBROUTINE SPC2M(CDCONF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NUMP
USE YOMLAP   , ONLY : MYMS

#ifdef DOC

!**** *SPC2M* - Multi tasking interface to SPC2

!     Purpose.
!     --------
!        Multi tasking interface (also calls SPC2 single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *SPC2M(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!                            NONE.
!     Method.
!     -------

!     Externals.   SPC2 - Spectral space computations - 2-D case
!     ----------   Called by SPCH.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified by K. YESSAD (JAN 1994): multitasking on zonal wave number.
!        MPP Group: 95-10-01 Support for Distributed Memory version
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

! * DUMMY:
CHARACTER*1,INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JM, IM

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

DO JM=1,NUMP
  IM=MYMS(JM)
  CALL SPC2(CDCONF,IM)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPC2M
