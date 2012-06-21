SUBROUTINE SPC2MAD(CDCONF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NUMP
USE YOMLAP   , ONLY : MYMS

#ifdef DOC

!**** *SPC2MAD* - Multi tasking interface to SPC2AD

!     Purpose.
!     --------
!        Multi tasking interface (also calls SPC2AD single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *SPC2MAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!                            NONE.
!     Method.
!     -------

!     Externals.   SPC2AD - Adjoint of spectral space computations - 2-D case
!     ----------   Called by SPCHAD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified by K. YESSAD (MAR 1994): multitasking on zonal wave number.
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
  CALL SPC2AD(CDCONF,IM)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPC2MAD
