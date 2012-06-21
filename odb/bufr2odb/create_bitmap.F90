 subroutine create_bitmap(sidx,no_elements,no_subsets,kelem, bitmap)
#include "tsmbkind.h"
!
!
!**** *create_bitmap*
!
!
!     Purpose.
!     --------
!
! 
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
!          M. Dragosavac    *ECMWF*       
!
!
!     Modifications.
!     --------------
!
!          NONE.
!---------------------------------------------------------------------------

      implicit none


 INTEGER_M, intent(inout)   :: sidx
 INTEGER_M, intent(inout)   :: no_elements
 INTEGER_M, intent(inout)   :: no_subsets
 INTEGER_M, intent(inout)   :: kelem
 REAL_B , dimension(:) , intent(inout):: bitmap

 INTEGER_M   :: i,j,ij,jj
 
 
 do j=1,no_subsets
   jj=(j-1)*kelem
  do i=sidx,sidx+no_elements-1
   ij=i+jj
   bitmap(ij)=_ZERO_
  end do
 end do

end subroutine create_bitmap
