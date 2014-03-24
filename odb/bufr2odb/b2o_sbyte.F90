subroutine b2o_sbyte(dest, source, skip, width)
    implicit none
    integer(kind=4), intent(inout) :: dest
    integer(kind=4), intent(in) :: source
    integer(kind=4), intent(in) :: skip
    integer(kind=4), intent(in) :: width
    integer(kind=4) :: offset, erase_mask
    offset = 32 - skip - width
    erase_mask = not(ishft(ishft(not(0), width-32), offset))
    dest = or(and(dest, erase_mask), ishft(source, offset))
end subroutine
