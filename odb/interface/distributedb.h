INTERFACE
SUBROUTINE distributedb(cdname_in, kall, kpes, knmxupd, &
                        kidx, kobstype, kcodetype, ksensor, kwindow_offset, poolno_list)
USE PARKIND1  ,ONLY : JPIM
implicit none
character(len=*), intent(in)                    :: cdname_in
INTEGER(KIND=JPIM), intent(in)                  :: kall, kpes, knmxupd, kidx
integer(kind=JPIM), dimension(:), intent(in)    :: kobstype, kcodetype, ksensor, kwindow_offset
integer(kind=JPIM), dimension(:), intent(inout) :: poolno_list
END SUBROUTINE distributedb
END INTERFACE
