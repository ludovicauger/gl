INTERFACE
SUBROUTINE xchangedatadb(cdwhat, cdtable, cdview, &
                         cdname_in, cdname_out, &
                         khandle_in, khandle_out, &
                         kall, ktype, kpools, kpoolids, kpes)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM), intent(in) :: khandle_in, khandle_out, kall, ktype, kpools, kpes
INTEGER(KIND=JPIM), intent(in) :: kpoolids(kpools)
character(len=*), intent(in) :: cdwhat, cdtable, cdview, cdname_in, cdname_out
END SUBROUTINE xchangedatadb
END INTERFACE
