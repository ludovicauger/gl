subroutine inicma(cfbfilename,kfbHandle)

!     Open CMA file and load obs array
!                                                    F.Bouttier CNRM Nov 2000

use globvar
use obsdata
implicit none

! Arguments
character (len=*), intent(in)  :: cfbfilename
integer, intent(out) :: kfbHandle

! Local variables
integer iret,inbytes,ilenddr,inbddr,ilennext,itotcmalen
real(kind=8) :: z8=1.       ! used to test length of real words
real(kind=8) :: zbuf(64)    ! buffer to read the beginning of DDR records
logical llexist

print*,'inicma: opening CMA file ',cfbfilename
inquire(file=cfbfilename,exist=llexist)
if (.not.llexist) call abor1('inicma: Error, CMA file does not exist')
call pbopen(iunit,cfbfilename,'r',iret)
if (iret/=0) call abor1('inicma: Error, could not open CMA file.')
! I/O on CMA requires 8 bytes reals
inquire(iolength=inbytes) z8
if (inbytes/=8) call abor1('inicma: Error, real kind=8 is not 8 bytes long?!?.')

!   1. Read array dimensions from DDRs

print*,'inicma: scanning DDRs:'
ilenddr=0
inbddr=0
do
  call pbread(iunit,zbuf,inbytes*size(zbuf),iret)
  if (iret<=-1) call abor1('inicma: Error, pbread failed on DDR')
  print*,' inicma: ',iret,' bytes have been read ok'
  inbddr=inbddr+1
  ilenddr=ilenddr+zbuf(1)  ! length of DDR record (ncd1ln)
  ilennext=zbuf(8)         ! length of next DDR   (ncd1nl)
  print*,'inicma: DDR no.',inbddr,' : length=',int(zbuf(1)), &
                                    ' nextlength=',ilennext
  if (inbddr==1) then
    ntotrep=zbuf(27)   ! predicted number of obs reports (ncd1to)
    itotcmalen=zbuf(51)  ! total length of CMA array (ncd1al)
  endif
  print*,'inicma:  calling pbseek,offset=',inbytes*ilenddr
  call pbseek(iunit,inbytes*ilenddr,0,iret)
  if (iret<0) call abor1('inicma: Error, pbseek failed')
  if (ilennext<=0) exit
enddo
print*,'inicma: predicted number of reports=',ntotrep
print*,'inicma: total length of CMA array=',itotcmalen,' words'
print*,'inicma: predicted CMA file length=', &
                          inbytes*(ilenddr+itotcmalen),' bytes'

!    2. Allocate and read CMA array

if(.not.lsavemem) nrobsdim=itotcmalen ! Process whole file in a single slurp.
print*,'inicma: allocating CMA obs array, length=',nrobsdim
allocate(robsar(nrobsdim))

if(.not.lsavemem)then
  print*,'inicma: loading CMA array...'
  call pbread(iunit,robsar,inbytes*nrobsdim,iret)
  if (iret<=-1) call abor1('inicma: Error, pbread failed on CMA')
  print*,'inicma:     ... ',iret,' bytes have been read ok.'
  kfbHandle=nindef
else
  kfbHandle=iunit
endif
print*,' '

return
end
