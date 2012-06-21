       function b2o_f008001(pressure, flag)
#include "tsmbkind.h"
!
!
!**** *b2o_f008001*
!
!
!     Purpose.
!     --------
!
!        Converts bufr flag table 008001 to analysis flag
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

 INTEGER_M        :: b2o_f008001
 REAL_B           :: pressure
 INTEGER_M        :: flag, ival

 REAL_B , parameter :: rvind=1.7E38_JPRB
 REAL_B , parameter :: eps  =1.0E-6_JPRB

 INTEGER_M        :: b_surface, b_sign_t, b_sign_w, b_trop, b_maxw
 INTEGER_M        :: b_std

 b_surface=0
 b_sign_t =0
 b_sign_w =0
 b_trop   =0
 b_maxw   =0
 b_std    =0

 call gbyte(flag,b_surface,25,1)
 call gbyte(flag,b_std    ,26,1)
 call gbyte(flag,b_trop   ,27,1)
 call gbyte(flag,b_maxw   ,28,1)
 call gbyte(flag,b_sign_t ,29,1)
 call gbyte(flag,b_sign_w ,30,1)

 ival=0
 call sbyte(ival,b_sign_t ,23,1)
 call sbyte(ival,b_sign_w ,24,1)
 call sbyte(ival,b_surface,25,1)
 if(abs(pressure - rvind) > eps) then
    if(pressure >= 10000.0_JPRB ) then
       if(b_std == 1 ) then
          call sbyte(ival,b_std    ,26,1)
       else
          b_std=1
          call sbyte(ival,b_std    ,27,1)
       end if
    else
       if(b_std == 1 ) then
          call sbyte(ival,b_std    ,28,1)
       else
          b_std=1
          call sbyte(ival,b_std    ,29,1)
       end if
    end if
 end if

 call sbyte(ival,b_trop   ,30,1)
 call sbyte(ival,b_maxw   ,31,1)


 b2o_f008001=ival

 return
end function b2o_f008001
