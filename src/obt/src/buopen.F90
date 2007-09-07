subroutine buopen(cfbfilename,ifbHandle)

!  Open a bufr file for reading.
!  Give it a filename and it returns a handle for bufr decoding software.
!  Also, preinitialize array size for BUFR product array.

use bufrvar, only : ibufrProdsize,ibufrProduct

implicit none
character (len=*), intent(in)  :: cfbfilename
integer,   intent(out) :: ifbHandle
integer iret           ! error code
character*3 cerr       ! string to hold error code

ibufrProdsize=50000
ibufrProdsize=100000
print*,'buopen:presetting bufr product size=',ibufrProdsize
if (allocated(ibufrProduct)) deallocate(ibufrProduct)
allocate(ibufrProduct(ibufrProdsize))

call pbopen(ifbHandle,cfbfilename,'r',iret)
write(cerr,'(a3)') iret
print*,'buopen:Done pbopen on bufr file: ',cfbFilename
if (iret==-1) call abor1('Error pbopen: could not open file')
if (iret==-2) call abor1('Error pbopen: open failed')
if (iret==-3) call abor1('Error pbopen: invalid open mode specified')
if (iret/=0)  call abor1('Error pbopen: abnormal error code='//cerr)
print*,' '

return
end
 
