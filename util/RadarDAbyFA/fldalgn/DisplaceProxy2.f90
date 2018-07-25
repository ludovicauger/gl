      subroutine DisplaceProxy2(ctype,iter,k)
   
      use mod_kons, only : jprb, missing 
      use mod_luio, only : nout
      use mod_radar , only : idim, jdim, kmn, rdnam
      use mod_fldalgn, only : ProxyBounds, edata
      use mod_mpi, only : myproc
      use mod_nml, only : verboselev

      implicit none

      character(len=3),   intent(in) :: ctype
      integer, intent(in) :: iter, k
      
      integer :: kk
      integer :: nfld, ifld

      real(kind=jprb) :: aux1,aux2,aux3
!
!!
!
      SELECT CASE (ctype)

      CASE ('DOW','REF')
      nfld=1

      if ( iter == 1 ) then
      ProxyBounds(1,k,1)=minval(edata(1:idim,1:jdim,1))
      ProxyBounds(1,k,2)=maxval(edata(1:idim,1:jdim,1))
      ProxyBounds(2,k,1)=missing
      ProxyBounds(2,k,2)=missing
      endif

      CASE ('WND')
      nfld=2

      if ( iter == 1 ) then
      ProxyBounds(1,k,1)=minval(edata(1:idim,1:jdim,1))
      ProxyBounds(1,k,2)=maxval(edata(1:idim,1:jdim,1))
      ProxyBounds(2,k,1)=minval(edata(1:idim,1:jdim,2))
      ProxyBounds(2,k,2)=maxval(edata(1:idim,1:jdim,2))
      endif

      CASE DEFAULT
      write(nout(myproc),*) 'DisplaceProxy2: wrong case '//ctype
      CALL abort 

      END SELECT
!
      DO ifld=1,nfld

      edata(1:idim,1:jdim,ifld+2)=0.0_jprb

! .TRUE. for spline interpolation
! .FALSE. for linear interpolation

      CALL DisplaceFLD(ifld,0,k,.TRUE.)

! Transfer is done next (CheckConvergence_ByModLevel) 

      aux1=minval(edata(1:idim,1:jdim,ifld+2))
      aux2=maxval(edata(1:idim,1:jdim,ifld+2))
      aux3=sum(edata(1:idim,1:jdim,ifld+2))

      if ( verboselev == 2 ) &
      write(nout(myproc),'(A,I2.2,A5,I3.3,X,I3.3,A6,I2.2,3(A5,E14.6))') &
      ' DisplaceProxy2:'//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter ',iter,&
      ' lev=',k,k+kmn-1,' ifld=',ifld,' min ',aux1,' max ',aux2,' sum ',aux3

      ENDDO

      end subroutine DisplaceProxy2
