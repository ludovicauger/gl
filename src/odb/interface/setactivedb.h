INTERFACE
SUBROUTINE setactivedb(cdname, LDall)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(in) :: cdname
logical, intent(in), OPTIONAL :: LDall
END SUBROUTINE setactivedb
END INTERFACE
