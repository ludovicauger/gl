subroutine b2o_gbyte(source, dest, skip, width)
    implicit none
    integer(kind=4), intent(in) :: source
    integer(kind=4), intent(out) :: dest
    integer(kind=4), intent(in) :: skip
    integer(kind=4), intent(in) :: width
    integer(kind=4) :: offset, select_mask
    offset = 32 - skip - width
    select_mask = ishft(ishft(not(0), width-32), offset)
    dest = ishft(and(source, select_mask), -offset)
end subroutine
