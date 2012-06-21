SUBROUTINE mpsoft

use msgpass
use statsoft
use globvar, only : zhuge

implicit none

integer j

if (nproc == 1) return

!-- collect stat to root PE#1
!   Note: we don't have ODBMP_global for real*4 ;-(

do j=1,insdef
  if (size(sta(j)%stat)<=1) cycle 
  call comm_stat(size(sta(j)%stat,dim=1),&
                 size(sta(j)%stat,dim=2),&
                 size(sta(j)%stat,dim=3))
enddo

!-- collect pop to root PE#1
do j=1,insdef
  call ODBMP_global('SUM', sta(j)%pop, root=1)
enddo

CONTAINS

SUBROUTINE comm_stat(idim1,idim2,idim3)
implicit none
integer, intent(in) :: idim1,idim2,idim3
real(8) :: array(idim1,idim2,idim3)
real(8) :: arrayavg(idim1,idim2,1)
real(8) :: arrayrms(idim1,idim2,1)
real(8) :: arraymin(idim1,idim2,1)
real(8) :: arraymax(idim1,idim2,1)
if (idim3/=4) then
  write(0,*) 'mpglobal: Assumes third dimension of 4 for stat array', &
   ' min, max, sum and sum-squared' ,idim3
  call abor1('mpglobal: Assumes third dimension of 4 for stat array')
endif
arraymin(:,:,1)=sta(j)%stat(:,:,idxmin)
arraymax(:,:,1)=sta(j)%stat(:,:,idxmax)
arrayavg(:,:,1)=sta(j)%stat(:,:,idxavg)
arrayrms(:,:,1)=sta(j)%stat(:,:,idxrms)
call ODBMP_global('MIN', arraymin, root=1, LDREPROD=.true.)
call ODBMP_global('MAX', arraymax, root=1, LDREPROD=.true.)
call ODBMP_global('SUM', arrayavg, root=1, LDREPROD=.true.)
call ODBMP_global('SUM', arrayrms, root=1, LDREPROD=.true.)
if (myproc==1) then
  sta(j)%stat(:,:,idxmin)=arraymin(:,:,1)
  sta(j)%stat(:,:,idxmax)=arraymax(:,:,1)
  sta(j)%stat(:,:,idxavg)=arrayavg(:,:,1)
  sta(j)%stat(:,:,idxrms)=arrayrms(:,:,1)
endif
END SUBROUTINE comm_stat

END SUBROUTINE mpsoft
