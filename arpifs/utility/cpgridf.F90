SUBROUTINE CPGRIDF(PBIN,PBOUT)

!**** *CPGRIDF*  - copy grid point fields

!     Purpose.
!     --------
!        To copy a grid point buffer/workfile on another buffer/workfile. 

!**   Interface.
!     ----------
!        *CALL* *CPGRIDF

!        Explicit arguments :      
!        --------------------

!             PBIN    : Buffer to copy from
!             PBOUT   : Buffer to copy to 

!        Implicit arguments :      
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original   : 95-07-20
!        L. Isaksen : 96-05-05  Adapted for Message Passing
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of code under LRPOLE.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer


IMPLICIT NONE

TYPE(gridpoint_buffer),INTENT(IN)  :: PBIN
TYPE(gridpoint_buffer),INTENT(OUT) :: PBOUT

!     ------------------------------------------------------------------

IF (PBIN%IFIELDS /= PBOUT%IFIELDS) THEN
  WRITE (NULOUT,*) 'CPGRIDF: PBIN%IFIELDS /= PBOUT%IFIELDS : ',&
                  & PBIN%IFIELDS,PBOUT%IFIELDS
  CALL ABOR1 ('CPGRIDF HAS PBIN%IFIELDS /= PBOUT%IFIELDS')
ENDIF

PBOUT%GPBUF(:) = PBIN%GPBUF(:)
PBOUT%LFILLED  = .TRUE.

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPGRIDF
