subroutine countlist(cline,inb)

! precount the number of items to expect in a list-directed input
! from a string (ref=Fortran 90 ANSI specs, parag. 10.10)
!  * separators= commas or space or slashes
!  * quotes or double quotes must delimit strings with spaces in them
!  * empty values or repeats (*) are not recognized
!---------------------------------------------------------
implicit none
character(len=*), intent(in) :: cline   ! input string to parse
integer, intent(out) :: inb   ! output number of fields to expect
logical instring,indelim      ! true if we are inside a string, in a delimiter
character(len=1) :: cbuf     ! character
integer idx

!      print*,'#DBUG# input string=',cline,'####'
inb=0
instring=.false.
indelim=.true.
idx=0
scanloop : do
  idx=idx+1
  if (idx>len_trim(cline)) exit scanloop
  cbuf=cline(idx:idx)
!      print*,'#DBUG# cbuf=',cbuf,'##'
  if ((cbuf=='''').or.(cbuf=='"')) instring=.not.instring
  if (((cbuf==' ').or.(cbuf=='/').or.(cbuf==',')).and..not.(instring)) then
    ! this is a delimiter char. Is it a new delimiter group ? If not, advance:
    if (indelim) cycle scanloop
    ! otherwise, start a new delimiter group
!      print*,'#DBUG# start delim group'
    indelim=.true.
  else
    ! this is not a delimiter. Is it a new non-delim group ?  If not, advance:
    if (.not.indelim) cycle scanloop
    ! otherwise, acknowledge new list item.
    indelim=.false.
    inb=inb+1
!      print*,'#DBUG# start new list item, inb=',inb
  endif
enddo scanloop
return
end

 
