subroutine loadcfg(nbitem)

!                        parse lines of config block using fixed format
!                        into input buffers and return them to caller
!             as arrays ival/cval in module bufrcodes

use globvar
use bufrcodes
implicit none

integer, intent(out) :: nbitem       ! number of lines actually read
integer idim,idim2,jj

! local variables
character (len=160), allocatable  :: cbuf(:)         ! string buffer
character (len=160)               :: cline           ! i/o buffer line

!  Check & Preallocate input buffers with an a priori value

if (allocated(cval)) deallocate(cval)
idim=100
allocate(cbuf(idim))

!  Scan file and store values, enlarging buffers as required

jj=0
scanblock: do
  read(iunit,fmt='(a160)',end=991) cline
  if ((cline=='').or.(cline(1:1)=='#')) cycle scanblock
  if (cline(1:3)=='END') exit scanblock
  jj=jj+1
  cbuf(jj)=cline
  if (jj==idim) then
    if (iverb>0) print*,'parseblock: increasing buffer size beyond ',idim
    if (idim>10000) call abor1('loadcfg error: the block is huge !')
    ! use argument arrays as temporary storage space
    allocate(cval(idim))
    cval(:)=cbuf(:)
    deallocate(cbuf)
    idim2=idim
    idim=idim*10
    allocate(cbuf(idim))
    cbuf(1:idim2)=cval(:)
    deallocate(cval)
  endif
enddo scanblock

!  Allocate output arrays and return them

if (iverb>0) print*,'loadblock: number of items found=',jj
allocate(cval(jj))
cval(:)=cbuf(1:jj)
deallocate(cbuf)
nbitem=jj

return
991 call abor1('loadcfg: error, reached EOF before block closure.')
end
 
