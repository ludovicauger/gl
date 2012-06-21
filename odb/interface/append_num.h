SUBROUTINE append_num(cdout, cdin, knum)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(out) :: cdout
character(len=*), intent(in) :: cdin
INTEGER(KIND=JPIM), intent(in) :: knum
END SUBROUTINE append_num
