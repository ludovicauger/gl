      subroutine SolveALgnEq_gsl(ctype,it,k)

      use mod_kons
      use mod_luio, only : nout
      use mod_radar , only : idim, jdim, kmn, rdnam
      use mod_fldalgn
      use iso_c_binding, only : c_double_complex, c_int
      use mod_mpi, only : myproc
      use mod_nml, only : verboselev

      implicit none

      character(len=3),   intent(in) :: ctype
      integer, intent(in) :: it, k

      complex(kind=jprb) :: a,b,c,det,aux1,aux2

      complex(kind=c_double_complex) :: spec(2,2*idim,2*jdim)
      complex(kind=c_double_complex) :: gpcmplx(2*idim,2*jdim)
      integer(kind=c_int)            :: nx, ny, retcode

      real(kind=jprb) :: kr,kfi,ww1,ww2,q1mean,q2mean
      complex(kind=jprb) :: ikr,ikfi

      integer :: i,j,kk,ifld,nfld
      integer :: iok(2)

      nx=int(2*idim,kind=c_int)
      ny=int(2*jdim,kind=c_int)

      SELECT CASE (ctype)

      CASE ('DOW','REF')
      nfld=1

      CASE ('WND')
      nfld=2

      CASE DEFAULT
      write(*,*) 'SolveALgnEq_gsl: wrong case '//ctype//' iter=',it,' level=',k
      CALL abort

      END SELECT      
!
      iok=0
!
      DO ifld=1,nfld
!
!! Fx
!
      gpcmplx=cmplx(edata(:,:,iedata(ifld,1)),kind=c_double_complex)

      retcode=0
      CALL gslw2fft(gpcmplx,spec(1,:,:),nx,ny,1,retcode)
      if ( retcode < 0 ) then
      write(*,*) 'SolveALgnEq_gsl(1): retcode= ',retcode
      CALL abort
      endif

      spec(1,:,:)=cmplx(0.0D00,aimag(spec(1,:,:)))

!
!! Fy
!

      gpcmplx=cmplx(edata(:,:,iedata(ifld,2)),kind=c_double_complex)

      retcode=0
      CALL gslw2fft(gpcmplx,spec(2,:,:),nx,ny,1,retcode)
      if ( retcode < 0 ) then
      write(*,*) 'SolveALgnEq_gsl(2): retcode= ',retcode
      CALL abort
      endif

      spec(2,:,:)=cmplx(0.0D00,aimag(spec(2,:,:)))

!
!! invert the equation 
!
      ww1=1.0_jprb
      ww2=0.5_jprb

      do i=1,nx
      kr=2.0E00*RPI*(i-1)/real(nx)
  
       do j=1,ny
       kfi=2.0E00*RPI*(j-1)/real(ny)

       a=ww1*2*(cos(kr)+cos(kfi)-2.)+ww2*2*(cos(kr) -1.)
       b=-1*ww2*sin(kfi)*sin(kr)
       c=ww1*2*(cos(kr)+cos(kfi)-2.)+ww2*2*(cos(kfi)-1.)

       det=a*c - b*b

       if ( abs(det) <= tiny(ww1) ) then
!        write(*,*) 'SolveAlgnEq: singular at ',i,j,kr*180./3.1416,kfi*180./3.1416
       spec(1,i,j)=cmplx(0.,0.)
       spec(2,i,j)=cmplx(0.,0.)

       else 
       aux1=spec(1,i,j)*c - spec(2,i,j)*b
       aux2=spec(2,i,j)*a - spec(1,i,j)*b

       spec(1,i,j)=aux1/det
       spec(2,i,j)=aux2/det 
       endif

       enddo
      enddo
     
!! qx
!

      retcode=0
      CALL gslw2fft(gpcmplx(:,:),spec(1,:,:),nx,ny,-1,retcode)
      if ( retcode < 0 ) then
      write(*,*) 'SolveALgnEq_gsl(3): retcode= ',retcode
      CALL abort
      endif

      qdata(:,:,oedata(ifld,1))=real(gpcmplx(:,:),kind=jprb)

!! qy

      retcode=0
      CALL gslw2fft(gpcmplx(:,:),spec(2,:,:),nx,ny,-1,retcode)
      if ( retcode < 0 ) then
      write(*,*) 'SolveALgnEq_gsl(4): retcode= ',retcode
      CALL abort
      endif

      qdata(:,:,oedata(ifld,2))=real(gpcmplx(:,:),kind=jprb)

      gpcmplx(:,:)=qdata(:,:,oedata(ifld,1))**2+qdata(:,:,oedata(ifld,2))**2
      qnorm(ifld)=maxval(real(gpcmplx(:,:)))
      qnorm(ifld)=sqrt(qnorm(ifld))

      q1mean=sum(qdata(:,:,oedata(ifld,1)))
      q2mean=sum(qdata(:,:,oedata(ifld,2)))

      iok(ifld)=0
      CALL checksolution(iok(ifld),ifld)

      if ( verboselev == 2 )  write(nout(myproc),'(A,I3.3,A5,I3.3,X,I3.3,A,I2.2,A,F8.2,A,I2.2,2(A5,E14.7))') &
       ' SolveALgnEq_gsl:'//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,k+kmn-1,&
       ' ifld=',ifld,' Q-norm : norm ',qnorm(ifld),' (0=ok) (1/=ok) ',iok(ifld),' q1m ',q1mean,' q2m ',q2mean


      ENDDO

!
!! is renormalization required?
!

!      if ( any(iok(1:nfld) > 0 ) ) then

      qqnorm=maxval(qnorm(1:nfld))

      if ( qqnorm > 1.0 ) qdata(:,:,:)=qdata(:,:,:)/qqnorm

      qnorm(:)=qqnorm

      DO ifld=1,nfld
      iok(ifld)=0
      CALL checksolution(iok(ifld),ifld)

        if ( iok(ifld) > 0 ) then
        write(*,*) 'SolveALgnEq_gsl:'//trim(adjustl(rdnam))//' '//ctype//' iter=',it,' level=',k,k+kmn-1,' ifld=',ifld,' Q-norm fails'
        CALL abort 
        endif
      ENDDO 

!      endif

      CONTAINS

      subroutine checksolution(indc,indx)

      implicit none

      integer, intent(inout) :: indc
      integer, intent(in)    :: indx

      real(kind=jprb), dimension(nx,ny,2)  :: ds
      real :: mindx,maxdx,mindy,maxdy
      integer :: i,j

      do i=1,nx
      ds(i,:,1)=i-qdata(i,:,oedata(indx,1))
      enddo

      do j=1,ny
      ds(:,j,2)=j-qdata(:,j,oedata(indx,2))
      enddo
!
!! including arrows right on the borders would make the test too stringent
!  
      mindx=minval(ds(2:nx/2-1,2:ny/2-1,1))                                                                         
      maxdx=maxval(ds(2:nx/2-1,2:ny/2-1,1))
      
      mindy=minval(ds(2:nx/2-1,2:ny/2-1,2))
      maxdy=maxval(ds(2:nx/2-1,2:ny/2-1,2))

      if ( mindx < 1 ) then
      if ( verboselev == 2 ) &
      write(nout(myproc),*) 'SolveALgnEq_gsl:'//trim(adjustl(rdnam))//' '//ctype//' iter=',it,&
      ' level=',k,k+kmn-1,' ifld=',indx,' Warning: mindx < 1 ',mindx
      indc=1 
      endif

      if ( maxdx > nx/2 ) then
      if ( verboselev == 2 ) &
      write(nout(myproc),*) 'SolveALgnEq_gsl:'//trim(adjustl(rdnam))//' '//ctype//' iter=',it,&
      ' level=',k,k+kmn-1,' ifld=',indx,' Warning: maxdx > nx/2 ',maxdx
      indc=1
      endif

      if ( mindy < 1 ) then
      if ( verboselev == 2 ) &
      write(nout(myproc),*) 'SolveALgnEq_gsl:'//trim(adjustl(rdnam))//' '//ctype//' iter=',it,&
      ' level=',k,k+kmn-1,' ifld=',indx,' Warning: mindy < 1 ',mindy
      indc=1
      endif

      if ( maxdy > ny/2 ) then
      if ( verboselev == 2 ) &
      write(nout(myproc),*) 'SolveALgnEq_gsl:'//trim(adjustl(rdnam))//' '//ctype//' iter=',it,&
      ' level=',k,k+kmn-1,' ifld=',indx,' Warning: maxdy > ny/2 ',maxdy
      indc=1
      endif

      end subroutine checksolution
      
      end subroutine SolveALgnEq_gsl
