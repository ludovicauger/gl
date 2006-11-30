SUBROUTINE append_num(cdout, cdin, knum)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none
character(len=*), intent(out) :: cdout
character(len=*), intent(in) :: cdin
INTEGER(KIND=JPIM), intent(in) :: knum
character(len=20) ::  ch
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('APPEND_NUM',0,ZHOOK_HANDLE)
write(ch,*) abs(knum)
if (knum >= 0) then
  cdout = trim(cdin)//trim(adjustl(ch))
else ! turn '-' sign into '_' (underscore)
  cdout = trim(cdin)//'_'//trim(adjustl(ch))
endif
IF (LHOOK) CALL DR_HOOK('APPEND_NUM',1,ZHOOK_HANDLE)
END SUBROUTINE append_num
