! subroutine to calculate Gaussian grid latitudes

! Input: ndgl  = number of Gaussian latitudes

! Output: zlatedge will contain the north/south edge of the Gaussian grid boxes
!         starting from the Northpole and finishing at the Southpole (size ndgl+1)
!         zlmu contains the Gaussian latitudes, i.e. the centre of the box 

!-------------------------------------------------------------------

subroutine sucalcgauw(idx,ndgl,zlatedge,zgauslat,nlatpts)

use statsoft
use globvar

implicit none

integer, intent(in) :: ndgl,idx
integer, intent(inout):: nlatpts(ndgl)
real, intent(inout)   :: zlatedge(ndgl+1),zgauslat(ndgl)

CHARACTER(LEN=256)  :: rgtable

double precision, allocatable ::  zlmu(:), zw(:)
real zfact,zpi,zbot
integer ii,iequator,ierr



zpi=2.*asin(1.)

if (ndgl<1 .or. mod(ndgl,2)==1) then
  write(6,*) 'calcgauw: ndgl must be an even positive number'
  call abort
endif

allocate (zlmu(ndgl), zw(ndgl))
call gauaw(zlmu,zw,ndgl)


zfact=180/zpi
! zlatedge will contain the north/south edge of the Gaussian grid boxes
! zlmu contains the Gaussian latitudes, i.e. the centre of the box
! Ordered from North to South as is default for IFS and GRIB files


zlatedge(1)=zpi/2.

do ii=1,ndgl/2
  zlatedge(ii+1)=asin( max(-1.,min(1.,sin(zlatedge(ii))-real(zw(ii))) ) )
enddo

iequator=ndgl/2+1
zlatedge(iequator)=0.0

do ii=iequator+1,ndgl+1
  zlatedge(ii)=-1*zlatedge(ndgl+1-ii+1)
enddo

do ii=1,ndgl+1
  zlatedge(ii)=zfact*zlatedge(ii)
enddo

WRITE(rgtable,'(A,i3.3)') 'rtablel_2',int(sta(idx)%resol)
OPEN(unit=iretable,file=rgtable,form='formatted',status='old',action='read',iostat=ierr )
if (ierr /= 0 ) then
  call abor1('sucalcgauw:abnormal i/o event when opening reduced gaussian definition file')
endif

do ii=1, ndgl
  zgauslat(ii)=zfact*asin(zlmu(ii))
enddo

do ii=1, ndgl
  read(iretable, *) nlatpts(ii)
enddo

close(unit=iretable)


deallocate(zlmu,zw)

end
