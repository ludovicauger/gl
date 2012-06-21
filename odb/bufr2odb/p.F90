 function p(z)
#include "tsmbkind.h"
!
!
!**** *p*
!
!
!     Purpose.
!     --------
!
!           Calculate pressure for given height
!
!
!**   Interface.
!     ----------
!
!
!     Method.
!     -------
!
!
!
!
!
!     Externals.
!     ----------
!
!
!
!     Reference.
!     ----------
!
!
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*       2002/10/15
!
!
!     Modifications.
!     --------------
!
!          NONE.
!---------------------------------------------------------------------------

      implicit none


      REAL_B, parameter :: a=5.252368255329_JPRB
      REAL_B, parameter :: b=44330.769230769_JPRB
      REAL_B, parameter :: c=0.000157583169442_JPRB

      REAL_B, parameter :: ptro=226.547172_JPRB
      REAL_B, parameter :: po=1013.25_JPRB

      REAL_B :: p, z, y

!     z in mbars

      if(z > 11000.0_JPRB) then
         y = -c*(z-11000.0_JPRB)
         p = ptro*exp(y)
      else

         y = _ONE_-z/b
         p = po*(y**a)
      end if

end function p
