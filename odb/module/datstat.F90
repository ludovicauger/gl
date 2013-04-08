!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
! Hans Hersbach, ECMWF July 2012
!
module datstat
  implicit none

  type dstat
    integer         :: nstat =  0
    integer         :: nused =  0
    integer,pointer :: nd(:) => NULL()
    real*8 ,pointer :: dm(:) => NULL()
    real*8 ,pointer :: ds(:) => NULL()
    real   ,pointer :: xm(:) => NULL()
    real   ,pointer :: xs(:) => NULL()
    real            :: xmod
  end type dstat

  contains

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  function minmean(d)
    real         :: minmean
    type (dstat) :: d
    minmean=minval(d%dm,mask=d%nd>0)
  end function minmean

  function maxmean(d)
    real         :: maxmean
    type (dstat) :: d
    maxmean=maxval(d%dm,mask=d%nd>0)
  end function maxmean

  function nobdstat(d)
    integer      :: nobdstat
    type (dstat) :: d
    nobdstat=sum(d%nd,mask=d%nd>0)
  end function nobdstat
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  
  subroutine dealloc_dstat(d)
    type (dstat) :: d

    d%nstat=0
    d%nused=0
    d%xmod =0.
 
    if (associated(d%nd)) deallocate(d%nd)
    if (associated(d%dm)) deallocate(d%dm)
    if (associated(d%ds)) deallocate(d%ds)
    if (associated(d%xm)) deallocate(d%xm)
    if (associated(d%xs)) deallocate(d%xs)
  end subroutine dealloc_dstat
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  subroutine alloc_dstat(d,nstat)
    type (dstat) :: d
    integer       :: nstat

    call dealloc_dstat(d)
    d%nstat=nstat
 
    allocate(d%nd(nstat)); d%nd(:)=0
    allocate(d%dm(nstat)); d%dm(:)=0.
    allocate(d%ds(nstat)); d%ds(:)=0.
    allocate(d%xm(nstat)); d%xm(:)=0.
    allocate(d%xs(nstat)); d%xs(:)=0.
  end subroutine alloc_dstat
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  subroutine set_dstat_modulus(d,xmod)
    type (dstat)  :: d
    real          :: xmod
    d%xmod=xmod
  end subroutine set_dstat_modulus
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  subroutine update_stat(d,x,i)
    type (dstat) :: d
    real         :: x
    integer      :: i
    real*8       :: y,nil

    if (i<1      ) call abort
    if (i>d%nstat) call abort
    d%nused=max(d%nused,i)

  !-New data point w.r.t. old average
    y=hmod(x-d%dm(i),d%xmod,0.5) 

  !-Update stats w.r.t. new average
    d%nd(i)= d%nd(i)+   1
    d%dm(i)= d%dm(i)+   y/d%nd(i) 
    d%ds(i)=(d%ds(i)+ y*y/d%nd(i))*(d%nd(i)-1.0)/d%nd(i)

  !-Post process
    nil=0.0
    d%xm(i) = hmod(d%dm(i),d%xmod,0.0)
    d%xs(i) = sqrt(max(nil,d%ds(i)))

  end subroutine update_stat
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  function hmod(x,xmod,xf)
    real*8 :: hmod,x,xm
    real   :: xmod,xf

    xm=xmod
    hmod=x ; if(xm>0.0) hmod=mod(x+ (10.+xf)*xm,xm)-xf*xm
  end function hmod
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

end module datstat
