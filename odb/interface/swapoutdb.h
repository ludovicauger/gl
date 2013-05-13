INTERFACE
SUBROUTINE swapoutdb(cdname, kpoolno, LLsave)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM), intent(in) :: kpoolno
character(len=*), intent(inout) :: cdname
logical, intent(in) :: LLsave
END SUBROUTINE swapoutdb
END INTERFACE
