function b2o_f008042(pressure, flag)
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *b2o_f008001*


!     Purpose.
!     --------

!        Converts bufr flag table 008042 to analysis flag level


!**   Interface.
!     ----------


!     Method.
!     -------





!     Externals.
!     ----------



!     Reference.
!     ----------



!     Author.
!     -------

!          M. Dragosavac    *ECMWF*      26/05/2009 


!     Modifications.
!     --------------

!          NONE.
!---------------------------------------------------------------------------

implicit none

INTEGER(KIND=JPIM)        :: b2o_f008042
REAL(KIND=JPRB)           :: pressure
INTEGER(KIND=JPIM)        :: flag, ival

REAL(KIND=JPRB) , parameter :: rvind=1.7E38_JPRB
REAL(KIND=JPRB) , parameter :: eps  =1.0E-6_JPRB

INTEGER(KIND=JPIM)        :: b_surface, b_sign_t, b_sign_w, b_trop, b_maxw
INTEGER(KIND=JPIM)        :: b_std
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('B2O_F008042',0,ZHOOK_HANDLE)
b_surface=0
b_sign_t =0
b_sign_w =0
b_trop   =0
b_maxw   =0
b_std    =0

call gbyte(flag,b_surface,14,1)
call gbyte(flag,b_std    ,15,1)
call gbyte(flag,b_trop   ,16,1)
call gbyte(flag,b_maxw   ,17,1)
call gbyte(flag,b_sign_t ,18,1)
call gbyte(flag,b_sign_w ,19,1)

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
    ENDIF
  else
    if(b_std == 1 ) then
      call sbyte(ival,b_std    ,28,1)
    else
      b_std=1
      call sbyte(ival,b_std    ,29,1)
    ENDIF
  ENDIF
ENDIF

call sbyte(ival,b_trop   ,30,1)
call sbyte(ival,b_maxw   ,31,1)


b2o_f008042=ival

IF (LHOOK) CALL DR_HOOK('B2O_F008042',1,ZHOOK_HANDLE)
end function b2o_f008042
