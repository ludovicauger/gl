subroutine o3neglimtl (po3,po35,k1dim1,k1dim2,k2dim1,k2dim2,&
                    &k1ist,k1end,k2ist,k2end)

! *O3NEGLIM* - limits ozone mixing ratio - tangent linear

!**   Interface.
!     ----------

!        call o3neglimtl (po3,po35,k1dim,k2dim,k1ist,k1end,k2ist,k2end)

!        Explicit arguments :
!        --------------------

!           po3    = ozone field departures or gradient
!           po35   = ozone field reference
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
!               0.5*(tanh(a*(po35-b))) + 1.)*po3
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
!        00-08-21 A. Peuch - Original (from qneglimtl).
!     ------------------------------------------------------------------

!--- globals


#include "tsmbkind.h"

USE YOMRINC  , ONLY : O3NLMINO3  ,O3NLCURV


!--- arguments


IMPLICIT NONE
INTEGER_M, INTENT(IN)    :: k1dim1,k1dim2,k2dim1,k2dim2,&
                          &k1ist,k1end,k2ist,k2end
REAL_B,    INTENT(INOUT) :: po3(k1dim1:k1dim2,k2dim1:k2dim2),&
                          &po35(k1dim1:k1dim2,k2dim1:k2dim2)

!--- locals

INTEGER_M :: j1,j2
REAL_B ::    zo35,zabs5,zsign5

do j2=k2ist,k2end
  do j1=k1ist,k1end
    zo35 = O3NLCURV*(po35(j1,j2)-O3NLMINO3)

    if      (zo35 >  17._JPRB) then
      po3(j1,j2) = po3(j1,j2)
    else if (zo35 < -17._JPRB) then
      po3(j1,j2) = _ZERO_
    else
      po3(j1,j2) = _HALF_*( tanh(zo35) + _ONE_ )*po3(j1,j2)
    endif
  enddo
enddo

return
end
