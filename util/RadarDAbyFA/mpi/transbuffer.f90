  subroutine t2buf2(arr1,l1,arr2,i1,i2,cdir)

  use mod_kons, only : jpim, jprb
  use mod_mpi, only : myproc

  implicit none

  integer(kind=jpim), intent(in) :: l1,i1,i2
  real(8), intent(inout) :: arr1(1:l1)
  real(kind=jprb), intent(inout) :: arr2(i1,i2)
  character(len=1), intent(in) :: cdir

  integer(kind=jpim) :: j,k

  k=i1*i2

  if ( l1 /= k ) then
  print*,'t2buf2: myproc ',myproc,' mode '//cdir//' t2buf2  l1 /= i1*i2 ',l1,i1*i2 
  call abort
  endif

  select case (cdir) 

  case('S')
   
  do k=1,i2
  do j=1,i1
  arr1((k-1)*i1+j)=arr2(j,k)
  enddo
  enddo

  case ('R')

  do k=1,i2
  do j=1,i1
  arr2(j,k)=arr1((k-1)*i1+j)
  enddo
  enddo

  end select

  end subroutine t2buf2 
!
!!
!
  subroutine t2buf3(arr1,l1,arr2,i1,i2,i3,cdir)

  use mod_kons, only : jpim, jprb
  use mod_mpi, only : myproc

  implicit none

  integer(kind=jpim), intent(in) :: l1,i1,i2,i3
  real(8)         :: arr1(l1)
  real(kind=jprb) :: arr2(i1,i2,i3)
  character(len=1), intent(in) :: cdir

  integer(kind=jpim) :: j,k,l

  k=i1*i2*i3

  if ( l1 /= k ) then
  print*,'t2buf3: myproc ',myproc,' mode '//cdir//' t2buf3  l1 /= i1*i2*i3 ',l1,i1*i2*i3,' i1 i2 i3 ',i1,i2,i3
  call abort
  endif

  select case (cdir)

  case('S')

  do l=1,i3
  do k=1,i2
  do j=1,i1
  arr1((l-1)*i2*i1+(k-1)*i1+j)=arr2(j,k,l)
  enddo
  enddo
  enddo

  case ('R')

  do l=1,i3
  do k=1,i2
  do j=1,i1
  arr2(j,k,l)=arr1((l-1)*i2*i1+(k-1)*i1+j)
  enddo
  enddo
  enddo

  end select

  end subroutine t2buf3
