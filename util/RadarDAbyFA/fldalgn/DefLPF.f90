      subroutine DefLPF(lambtra,lambstop)

      use mod_kons, only : jprb, RPI
      use iso_c_binding, only : c_double_complex, c_int
      use mod_nml, only : verboselev
      use mod_luio, only : nout
      use mod_radar, only : idim, jdim, leftm, rightm, upm, bottm,rdnam
      use mod_fldalgn, only : lenf, digfilt 
      use mod_mpi, only : myproc

      implicit none

      real(kind=jprb), intent(in) :: lambtra,lambstop

      real(kind=jprb), parameter :: dx=2.5 

      complex(kind=c_double_complex) :: kcmplx(idim,jdim)
      complex(kind=c_double_complex) :: gpcmplx(idim,jdim)
      integer(kind=c_int)            :: retcode

      real(kind=jprb) :: dd, phase, kfilt
      integer :: i,j,ii,jj,i1,i2,j1,j2
      real(kind=jprb) :: kxcut, kycut, kxtra, kytra
      real(kind=jprb), dimension(idim,jdim) :: testf, testconv 
      integer :: luo,irec

      real(kind=jprb) :: dm, blackman
!
      kxcut=(idim-1)/2+1
      if ( lambstop > 0. ) kxcut=(dx/lambstop)*(idim-1)+1  
      kycut=kxcut

      kxtra=kxcut          
      if ( lambtra > 0. ) kxtra=(dx/lambtra)*(idim-1)+1
      kytra=kxtra

      if ( verboselev == 2 ) then
      write(nout(myproc),*) 'DefLPF:'//trim(adjustl(rdnam))//' Nyquist=',(idim-1)/2+1
      write(nout(myproc),*) 'DefLPF:'//trim(adjustl(rdnam))//' kxcut=',kxcut,' kxtra=',kxtra
      endif

      if ( kxtra > kxcut .or. kxcut > (idim-1)/2+1 .or. kxtra > (idim-1)/2+1 ) then
      write(*,*) 'DefLPF wrong arguments'
      call abort
      endif

      kcmplx=cmplx(0.)

      do i=1,(idim-1)/2+1
      do j=1,(jdim-1)/2+1

      kfilt=1.0

      dd=( i -1 )**2 + ( j -1 )**2
      dd= sqrt(dd)

      if ( dd <= kxtra ) then

       kfilt=1.0

      else  if ( dd > kxtra .and. dd <= kxcut ) then 

       phase=RPI*(dd - kxtra)/(kxcut - kxtra)
     
       kfilt=0.5*(1.0 + cos(phase))

      else if ( dd > kxcut ) then
      
       kfilt=0.0
        
      endif

      kcmplx(i,j)=cmplx(kfilt)
    
      ii=idim-(i-2)
      jj=jdim-(j-2)

      if ( ii <= idim .and. jj <= jdim ) then
       kcmplx(ii,j) =cmplx(kfilt)
       kcmplx(i,jj) =cmplx(kfilt)
       kcmplx(ii,jj)=cmplx(kfilt) 

      else if ( ii <= idim .and. jj > jdim ) then
       kcmplx(ii,j) =cmplx(kfilt)
      
      else if ( ii > idim .and. jj <= jdim ) then
       kcmplx(i,jj) =cmplx(kfilt)

      endif 

      enddo
      enddo

! find f(t)

      retcode=0
      call gslw2fft(gpcmplx(:,:),kcmplx(:,:),int(idim,kind=c_int),int(jdim,kind=c_int),-1,retcode)
      if ( retcode < 0 ) then
      write(*,*) 'DefLPF(1): retcode= ',retcode
      call abort
      endif

! center the filter (1,1) -> (n/2+1,n/2+1)

      call arrspcfld4plot(gpcmplx,idim,jdim,1)

      testf(:,:)=real(gpcmplx,kind=jprb)
!
! window the filter (how long in x-space ?)
! try blackman 10 + 1 + 10  long (lenf=10). calculated for a domain size of 96 

      lenf=10

      if ( lenf > min0(leftm, rightm, upm, bottm) ) then
      write(*,*) 'DefLPF : lenf > min0(leftm, rightm, lowm, bottm)'
      call abort
      endif

      if ( allocated(digfilt) ) deallocate(digfilt)

      allocate (digfilt(-lenf:lenf,-lenf:lenf))

      do i=(idim/2)+1-lenf,(idim/2)+1+lenf
      do j=(jdim/2)+1-lenf,(jdim/2)+1+lenf

      dd= ((idim/2)+1 - i)**2 + ((jdim/2)+1 -j)**2 

      dd = sqrt(dd)

      dm=sqrt( real(lenf)**2 + real(lenf)**2 )

      blackman=0.42 + 0.5*cos(2.0*RPI*dd/dm) + 0.08*cos(4.0*RPI*dd/dm)
      
      testf(i,j)=testf(i,j)*blackman

      enddo
      enddo

      digfilt(-lenf:lenf,-lenf:lenf)= &
                     testf((idim/2)+1-lenf:(idim/2)+1+lenf,(jdim/2)+1-lenf:(jdim/2)+1+lenf)

! normalize

      testf=1.0_jprb
      testconv=0.0_jprb

      do i1=1,idim
      do j1=1,jdim

      if ( i1-lenf < 1 .or. i1+lenf > idim .or. j1-lenf < 1 .or. j1+lenf > jdim ) cycle

        do i2=-lenf,lenf
        do j2=-lenf,lenf
        testconv(i1,j1)=testconv(i1,j1)+testf(i1-i2,j1-j2)*digfilt(i2,j2)
        enddo
        enddo

      enddo
      enddo

      if ( verboselev == 2 ) write(nout(myproc),*) 'DefLPF:'//trim(adjustl(rdnam))//' maxval(testconv) = ',maxval(testconv)

      if ( maxval(testconv) > 0. ) then
      digfilt=digfilt/maxval(testconv)
      else
      write(*,*) 'DefLPF: Error: maxval(testconv) <= 0'
      call abort
      endif

      CONTAINS

      subroutine arrspcfld4plot(spcfld,nnx,nny,idir)

      implicit none

      complex(kind=c_double_complex), intent(inout) :: spcfld(nnx,nny)
      integer, intent(in)    :: idir,nnx,nny

      complex(kind=c_double_complex) :: cmpaux
      integer :: i,j

      select case (idir)

      case (1)
! from corner to centre
! re-arrange order for plotting
      do j=1,nny
      do i=1,nnx/2
      cmpaux=spcfld(nnx/2+i,j)
      spcfld(nnx/2+i,j)=spcfld(i,j)
      spcfld(i,j)=cmpaux
      enddo
      enddo

      do i=1,nnx
      do j=1,nny/2
      cmpaux=spcfld(i,nny/2+j)
      spcfld(i,nny/2+j)=spcfld(i,j)
      spcfld(i,j)=cmpaux
      enddo
      enddo

      case (-1)
! from centre to corner
! undo the re-arrangement 
      do j=1,nny
      do i=1,nnx/2
      cmpaux=spcfld(i,j)
      spcfld(i,j)=spcfld(nnx/2+i,j)
      spcfld(nnx/2+i,j)=cmpaux
      enddo
      enddo

      do i=1,nnx
      do j=1,nny/2
      cmpaux=spcfld(i,j)
      spcfld(i,j)=spcfld(i,nny/2+j)
      spcfld(i,nny/2+j)=cmpaux
      enddo
      enddo

      case default

      write(*,*) 'arrspcfld4plot : wrong idir ',idir
      call abort 

      end select

      return
      end subroutine arrspcfld4plot 

      end subroutine DefLPF
