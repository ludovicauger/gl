subroutine parse_arg(io, param, j, numargs, errflg, rc)
implicit none
character(len=*), intent(inout) :: param
integer, intent(inout) :: j, errflg
integer, intent(in)    :: io, numargs
integer, intent(out)   :: rc
rc = 0
if (len_trim(param) > 2) then
  param = param(3:)
else
  if (j < numargs) then
    j = j + 1
    call getarg(j, param)
  else
    write(io,*)'parse_arg: Unrecognized argument "'//trim(param)//'"'
    errflg = errflg + 1
    rc = errflg
  endif
endif
end subroutine parse_arg
