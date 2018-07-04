    subroutine differences_gsl(fld,dfdx,dfdy,dfdxdy,n,m,lspec)

    use iso_c_binding, only : c_double_complex, c_int

    use mod_kons, only : jprb, RPI

    implicit none

    integer, intent(in)      :: n,m
    real(jprb), intent(inout)  :: fld(n,n)
    real(jprb), intent(out)    :: dfdx(m,m), dfdy(m,m), dfdxdy(m,m)
    logical,  intent(in)     :: lspec

    real(jprb)    :: kx,ky
    complex(jprb) :: ikx,iky

    complex(kind=c_double_complex) :: spec(2,n,n)
    complex(kind=c_double_complex) :: gpcmplx(n,n)
    integer(kind=c_int) :: nx, ny, retcode

    integer :: i, j, iped

    nx=int(n,kind=c_int)
    ny=int(n,kind=c_int)

    if ( mod(n,2) /= 0 ) then
    write(*,*) 'differences_gsl: error mod(n,2) /= 0 or n/2 /= m'
    CALL abort
    endif
!
!! bi-periodization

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

    spec=cmplx(0.0,kind=c_double_complex)
    gpcmplx=cmplx(fld,kind=c_double_complex)

    retcode=0
    CALL gslw2fft(gpcmplx,spec(1,:,:),nx,ny,1,retcode)
    if ( retcode < 0 ) then
    write(*,*) 'differences_gsl(1): retcode= ',retcode
    CALL abort
    endif

    do i=1,nx
    kx=2.0E00*RPI*(i-1)/real(nx)
    ikx=cmplx(0.0,-1*sin(kx))
!    spec(2,:,i)=ikx*spec(1,:,i)
    spec(2,i,:)=ikx*spec(1,i,:)
    enddo

    retcode=0
    CALL gslw2fft(gpcmplx(:,:),spec(2,:,:),nx,ny,-1,retcode)
    if ( retcode < 0 ) then
    write(*,*) 'differences_gsl(2): retcode= ',retcode
    CALL abort
    endif

    dfdx(1:m,1:m)=real(gpcmplx(1:m,1:m),kind=jprb)

    do j=1,ny
    ky=2.0E00*RPI*(j-1)/real(ny)
    iky=cmplx(0.0,-1*sin(ky))
!    spec(2,j,:)=iky*spec(1,j,:)
    spec(2,:,j)=iky*spec(1,:,j)
    enddo

    retcode=0
    CALL gslw2fft(gpcmplx(:,:),spec(2,:,:),nx,ny,-1,retcode)
    if ( retcode < 0 ) then
    write(*,*) 'differences_gsl(3): retcode= ',retcode
    CALL abort
    endif

    dfdy(1:m,1:m)=real(gpcmplx(1:m,1:m),kind=jprb)

    do i=1,nx
    kx=2.0E00*RPI*(i-1)/real(nx)
    do j=1,ny
    ky=2.0E00*RPI*(j-1)/real(ny)
!    spec(2,j,i)=-1*sin(ky)*sin(kx)*spec(1,j,i)
    spec(2,i,j)=-1*sin(ky)*sin(kx)*spec(1,i,j)
    enddo
    enddo

    retcode=0
    CALL gslw2fft(gpcmplx(:,:),spec(2,:,:),nx,ny,-1,retcode)
    if ( retcode < 0 ) then
    write(*,*) 'differences_gsl(3): retcode= ',retcode
    CALL abort
    endif

    dfdxdy(1:m,1:m)=real(gpcmplx(1:m,1:m),kind=jprb)

    ELSE 

    do j=1,m
    do i=2,m-1
    dfdx(i,j)=0.5*(fld(i+1,j)-fld(i-1,j))
    enddo
    enddo

    do i=1,m
    do j=2,m-1
    dfdy(i,j)=0.5*(fld(i,j+1)-fld(i,j-1))
    enddo
    enddo

    do j=2,m-1
    do i=2,m-1
    dfdxdy(i,j)=( fld(i+1,j+1) + fld(i-1,j-1) &
                      - fld(i-1,j+1)          &
                      - fld(i+1,j-1) )*0.25
    enddo
    enddo

    ENDIF

    end subroutine differences_gsl
