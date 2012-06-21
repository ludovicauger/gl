function flag_rev(kbit,kflag)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *flag_rev*


!     Purpose.
!     --------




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

!          M. Dragosavac    *ECMWF*       


!     Modifications.
!     --------------

!          NONE.
!---------------------------------------------------------------------------

implicit none

INTEGER(KIND=JPIM)   :: kbit
INTEGER(KIND=JPIM)   :: kflag
INTEGER(KIND=JPIM)   :: flag_rev
INTEGER(KIND=JPIM) , dimension(32) :: temp, tempa
INTEGER(KIND=JPIM)   :: i,j,ibt
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('FLAG_REV',0,ZHOOK_HANDLE)
temp=0
ibt=32-kbit
call gbytes(kflag,temp,ibt,1,0,kbit)

tempa=0
j=0
do i=kbit,1,-1
  j=j+1
  tempa(j)=temp(i)
ENDDO


ibt=32-kbit
call sbytes(flag_rev,tempa,ibt,1,0,kbit)

return
IF (LHOOK) CALL DR_HOOK('FLAG_REV',1,ZHOOK_HANDLE)

end function flag_rev
