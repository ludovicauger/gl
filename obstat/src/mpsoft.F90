SUBROUTINE mpsoft

use msgpass
use statsoft
use globvar, only : zhuge

implicit none

integer j, jdim4
integer, allocatable :: ipop(:,:,:)

if (nproc == 1) return

!-- collect stat to root PE#1
!   Note: we don't have ODBMP_global for real*4 ;-(

do j=1,insdef
  if (size(sta(j)%stat)<=1) cycle 
  call comm_stat(size(sta(j)%stat,dim=1),&
                 size(sta(j)%stat,dim=2),&
                 size(sta(j)%stat,dim=3),&
                 size(sta(j)%stat,dim=4),&
                 size(sta(j)%stat,dim=5))
enddo

!-- collect pop to root PE#1
do j=1,insdef
  if (allocated(ipop)) deallocate(ipop)
  allocate ( ipop(size(sta(j)%pop,dim=1),size(sta(j)%pop,dim=2), &
     size(sta(j)%pop,dim=3)) )
  do jdim4=1,size(sta(j)%pop,dim=4)
    ipop(:,:,:)=sta(j)%pop(:,:,:,jdim4)
    call ODBMP_global('SUM', ipop, root=1)
    sta(j)%pop(:,:,:,jdim4)=ipop(:,:,:)
  enddo
enddo

CONTAINS

SUBROUTINE comm_stat(idim1,idim2,idim3,idim4,idim5)
implicit none
integer, intent(in) :: idim1,idim2,idim3,idim4,idim5
integer :: jdim4
real(8) :: array(idim1,idim2,idim3,idim4)
real(8) :: arrayavg(idim1,idim2,idim3)
real(8) :: arrayrms(idim1,idim2,idim3)
real(8) :: arraymin(idim1,idim2,idim3)
real(8) :: arraymax(idim1,idim2,idim3)
if (idim5/=4) then
  write(0,*) 'mpglobal: Assumes last dimension of 4 for stat array', &
   ' min, max, sum and sum-squared' ,idim4
  call abor1('mpglobal: Assumes last dimension of 4 for stat array')
endif

do jdim4=1,idim4
  arraymin(:,:,:)=sta(j)%stat(:,:,:,jdim4,idxmin)
  arraymax(:,:,:)=sta(j)%stat(:,:,:,jdim4,idxmax)
  arrayavg(:,:,:)=sta(j)%stat(:,:,:,jdim4,idxavg)
  arrayrms(:,:,:)=sta(j)%stat(:,:,:,jdim4,idxrms)
  call ODBMP_global('MIN', arraymin, root=1, LDREPROD=.true.)
  call ODBMP_global('MAX', arraymax, root=1, LDREPROD=.true.)
  call ODBMP_global('SUM', arrayavg, root=1, LDREPROD=.true.)
  call ODBMP_global('SUM', arrayrms, root=1, LDREPROD=.true.)
  if (myproc==1) then
    sta(j)%stat(:,:,:,jdim4,idxmin)=arraymin(:,:,:)
    sta(j)%stat(:,:,:,jdim4,idxmax)=arraymax(:,:,:)
    sta(j)%stat(:,:,:,jdim4,idxavg)=arrayavg(:,:,:)
    sta(j)%stat(:,:,:,jdim4,idxrms)=arrayrms(:,:,:)
  endif
enddo
END SUBROUTINE comm_stat

END SUBROUTINE mpsoft
