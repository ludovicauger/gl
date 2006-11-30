subroutine write_1d(&
  & kulgmt ,&! (I) - logical unit number for writing GMT file
  & cdpref ,&! (I) - prefix of GMT file
  & cdbase ,&! (I) - basename of GMT file
  & cdsuff ,&! (I) - suffix of GMT file
  & cdform ,&! (I) - format string
  & p1d    ,&! (I) - 1D array with field to be written
  & px     ,&! (I) - 1D array with x coordinates of points
  & kx      &! (I) - number of points in horizontal direction
&)

! -----
! PURPOSE:
!   Write 1D field into ascii file (use GMT format).
!
! ORIGINAL:
!   08-08-2002, J. Masek
!
! MODIFIED:
!   02-01-2006, J. Masek
!     All modules merged into mod_aux.
!
! -----

use mod_aux, only: nulout

implicit none

! -----
! functions
! -----

integer :: lnblnk

! -----
! subroutine argumnents
! -----

integer, intent(in) :: kulgmt, kx

real, intent(in) :: p1d(kx), px(kx)

character(len = *), intent(in) :: cdpref, cdbase, cdsuff, cdform

! -----
! local variables
! -----

integer :: iret
integer :: jx

character(len = 120) :: clfile

! =====

! join prefix, base and suffix into filename
clfile = cdpref(1:lnblnk(cdpref)) // cdbase(1:lnblnk(cdbase)) //  &
  &  cdsuff(1:lnblnk(cdsuff))

! open output file
open(kulgmt, file = clfile, iostat = iret)
if ( iret /= 0 ) then

  write(nulout, '(a)') 'write_1d: Error:'
  write(nulout, '(3a)')  &
    &  '  Cannot open file ', clfile(1:lnblnk(clfile)), '!'
  call exit(1)

endif

! loop through gridpoints
do jx = 1, kx

  ! write pair (x, value)
  write(kulgmt, cdform) px(jx), p1d(jx)

enddo

! close output file
close(kulgmt)

return
end subroutine write_1d

