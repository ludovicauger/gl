    subroutine differences(fld,dfdx,dfdy,dfdxdy,n,lspec)

    use mod_kons, only : jprb, RPI

    implicit none

    integer, intent(in)      :: n
    real(jprb), intent(inout)  :: fld(n,n)
    real(jprb), intent(out)    :: dfdx(n,n), dfdy(n,n), dfdxdy(n,n)
    logical,  intent(in)     :: lspec

    real(jprb)    :: kx,ky
    complex(jprb) :: ikx,iky

    complex(kind=jprb) :: spec(2,n,n)
    complex(kind=jprb) :: gpcmplx(n,n)
    integer          :: nx, ny, retcode

    integer :: i, j, iped

    nx=n
    ny=n

    if ( mod(n,2) /= 0 ) then
    write(*,*) 'differences: error mod(n,2) /= 0'
    stop
    endif

! bi-periodization

    do iped=(nx/2)+1,nx
    fld(iped,1:ny/2)=fld(nx-iped+1,1:ny/2)
    enddo

    do iped=(ny/2)+1,ny
    fld(1:nx,iped)=fld(1:nx,ny-iped+1)
    enddo

    dfdx=0.0_jprb
    dfdy=0.0_jprb
    dfdxdy=0.0_jprb

    IF ( lspec ) THEN 

    spec=cmplx(0.0)
    gpcmplx=cmplx(fld)

!    call yafftw(gpcmplx,spec(1,:,:),nx,ny,1)

    do i=1,nx
    kx=2.0E00*RPI*(i-1)/real(nx)
    ikx=cmplx(0.0,-1*sin(kx))
    spec(2,:,i)=ikx*spec(1,:,i)
    enddo

!    call yafftw(gpcmplx(:,:),spec(2,:,:),nx,ny,-1)
    dfdx(:,:)=real(gpcmplx(:,:),kind=jprb)

    do j=1,ny
    ky=2.0E00*RPI*(j-1)/real(ny)
    iky=cmplx(0.0,-1*sin(ky))
    spec(2,j,:)=iky*spec(1,j,:)
    enddo

!    call yafftw(gpcmplx(:,:),spec(2,:,:),nx,ny,-1)
    dfdy(:,:)=real(gpcmplx(:,:),kind=jprb)

    do i=1,nx
    kx=2.0E00*RPI*(i-1)/real(nx)
    do j=1,ny
    ky=2.0E00*RPI*(j-1)/real(ny)
    spec(2,j,i)=-1*sin(ky)*sin(kx)*spec(1,j,i)
    enddo
    enddo

!    call yafftw(gpcmplx(:,:),spec(2,:,:),nx,ny,-1)
    dfdxdy(:,:)=real(gpcmplx(:,:),kind=jprb)

    ELSE 

    do j=1,ny
    do i=2,nx-1
    dfdx(i,j)=0.5*(fld(i+1,j)-fld(i-1,j))
    enddo
    enddo

    do i=1,nx
    do j=2,ny-1
    dfdy(i,j)=0.5*(fld(i,j+1)-fld(i,j-1))
    enddo
    enddo

    do j=2,ny-1
    do i=2,nx-1
    dfdxdy(i,j)=( fld(i+1,j+1) + fld(i-1,j-1) &
                      - fld(i-1,j+1)          &
                      - fld(i+1,j-1) )*0.25
    enddo
    enddo

    ENDIF

    end subroutine differences
