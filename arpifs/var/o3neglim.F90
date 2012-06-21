subroutine o3neglim (po3,k1dim1,k1dim2,k2dim1,k2dim2,k1ist,k1end,k2ist,k2end)

! *O3NEGLIM* - limits ozone mixing ratio to positive values

!**   Interface.
!     ----------

!        call o3neglim (po3,k1dim,k2dim,k1ist,k1end,k2ist,k2end)

!        Explicit arguments :
!        --------------------

!           po3    = ozone field
!           k1dim1 = lower bound of first dimension of po3
!           k1dim2 = upper bound of first dimension of po3
!           k2dim1 = lower bound of second dimension of po3
!           k2dim2 = upper bound of second dimension of po3
!           k1ist  = first column to be limited
!           k1end  = last column to be limited
!           k2ist  = first row to be limited
!           k2end  = last row to be limited

!     Method.
!     -------

!        po3 is replaced by:
!               0.5*(log(2.*cosh(a*(po3-b)))/a + po3 + b)
!        where:
!               a = O3NLCURV
!               b = O3NLMINO3

!     Externals.
!     ----------
!        none

!     Reference.
!     --------------
!        none

!     Modifications.
!     --------------
!        00-08-21 A. Peuch - Original (from qneglim).
!     ------------------------------------------------------------------

!--- globals


#include "tsmbkind.h"

USE YOMRINC  , ONLY : O3NLMINO3  ,O3NLCURV


!--- arguments


IMPLICIT NONE
INTEGER_M, INTENT(IN)    :: k1dim1,k1dim2,k2dim1,k2dim2,&
                          &k1ist,k1end,k2ist,k2end
REAL_B,    INTENT(INOUT) :: po3(k1dim1:k1dim2,k2dim1:k2dim2)

!--- locals

INTEGER_M :: j1,j2
REAL_B ::    zo3,zabs

!     LOCAL REAL SCALARS
REAL_B :: zlog2cosh


do j2=k2ist,k2end
  do j1=k1ist,k1end
    zo3 = O3NLCURV*(po3(j1,j2)-O3NLMINO3)

    if      (zo3 >  17._JPRB) then
      po3(j1,j2) = po3(j1,j2)
    else if (zo3 < -17._JPRB) then
      po3(j1,j2) = O3NLMINO3
    else
      zabs = abs(zo3)
      zlog2cosh = zabs + log(_ONE_ + exp(-zabs-zabs))
      po3(j1,j2) = _HALF_*(zlog2cosh/O3NLCURV+po3(j1,j2)+O3NLMINO3)
    endif
  enddo
enddo

return
end
