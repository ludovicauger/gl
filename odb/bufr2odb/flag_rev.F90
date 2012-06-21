       function flag_rev(kbit,kflag)
#include "tsmbkind.h"
!
!
!**** *flag_rev*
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

 INTEGER_M   :: kbit
 INTEGER_M   :: kflag
 INTEGER_M   :: flag_rev
 INTEGER_M , dimension(32) :: temp, tempa
 INTEGER_M   :: i,j,ibt

 temp=0
 ibt=32-kbit
 call gbytes(kflag,temp,ibt,1,0,kbit)

 tempa=0
 j=0
 do i=kbit,1,-1
   j=j+1
   tempa(j)=temp(i)
 end do


 ibt=32-kbit
 call sbytes(flag_rev,tempa,ibt,1,0,kbit)

 return

 end function flag_rev
