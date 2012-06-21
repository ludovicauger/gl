SUBROUTINE RDRINC

!**** *RDRINC*  - reads in the increments x-xb

!     Purpose.
!     --------
!     reads in  the increments

!**   Interface.
!     ----------
!        *CALL* *RDRINC

!        Explicit arguments :      none
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------
!       none (yet). 

!     Author.
!     -------
!        J.N. Thepaut  from RDTRA *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-07-28
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!                   96-08-01 M.Fisher    Make I/O optional
!                   99-07-15 M.Hamrud    Remove LIORINC=true
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOMRINC  , ONLY : SPA3I    ,SPA2I


IMPLICIT NONE

!     ------------------------------------------------------------------


!*       1.    COPY INCREMENT
!              --------------

SPA3(:,:,:) = SPA3I(:,:,:)
SPA2(:,:)   = SPA2I(:,:)
DEALLOCATE (SPA3I,SPA2I)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RDRINC
