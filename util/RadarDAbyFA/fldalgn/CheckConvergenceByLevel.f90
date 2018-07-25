      subroutine CheckConvergenceByLevel(ctype,iter,k,iok)
    
      use mod_kons
      use mod_luio, only : nout
      use mod_radar , only : idim, jdim, kmn, rdnam
      use mod_flds, only : VR, PUF5, PVF5, REF
      use mod_fldalgn, only : edata, qdata, qnorm, oedata, fincLevel, maxiters, miniters
      use mod_mpi, only : myproc
      use mod_nml, only : verboselev
 
      implicit none

      character(len=3),   intent(in) :: ctype
      integer, intent(in) :: k,iter
      integer, intent(inout) :: iok
 
      integer :: ifld, nfld, ii, kk, nnc 

      real :: aux1,aux2,aux3,dfinc
!     
!!
!
      SELECT CASE (ctype)

      CASE ('REF')
      nfld=1

      CASE ('WND')
      nfld=2

      CASE DEFAULT
      write(*,*) 'CheckConvergenceByLevel: wrong case '//ctype
      CALL abort

      END SELECT
!
!!
!
      ONFLDS : DO ifld=1,nfld

!
! convergence ( only where obs&H not missing ?i; no! fails to detect breaks in the q field)
! e(,,1,2) -> Xo(current k)
! e(,,3,4) -> Xf(current k)
! edata(:,:,5) and edata(:,:,6) acting as work arrays

      edata(:,:,ifld+4)=0.0_jprb
      edata(1:idim,1:jdim,ifld+4)=edata(1:idim,1:jdim,ifld+2)-edata(1:idim,1:jdim,ifld)

      aux1=sum(abs(edata(1:idim,1:jdim,ifld+4)))/(idim*jdim)
  
      aux2=sum(abs(qdata(1:idim,1:jdim,oedata(ifld,1))))/(idim*jdim)
      aux3=sum(abs(qdata(1:idim,1:jdim,oedata(ifld,2))))/(idim*jdim)
!
! q-data normalized
!
      aux2=aux2*qnorm(ifld)
      aux3=aux3*qnorm(ifld)
!
      fincLevel(ifld,iter,k)=aux1
      nnc=0
      dfinc=0.0

      do ii=iter,iter-4,-1
      if ( ii <= 1 ) cycle
      dfinc=dfinc + fincLevel(ifld,ii,k)-fincLevel(ifld,ii-1,k)
      nnc=nnc + 1
      enddo
      if ( nnc > 0 ) dfinc=dfinc/nnc

      kk=k+kmn-1

      if ( verboselev == 2 ) then
      write(nout(myproc),'(A,I2.2,A5,I3.3,X,I3.3,A6,I2.2,2(A7,F8.2),3(A7,F8.2))') &
      'CheckConvergenceByLevel:'//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter ',iter,' lev=',k,kk,' ifld=',ifld, &
      ' |inc| ',aux1,' dfinc ',dfinc,' |q1|  ',aux2,' |q2|  ',aux3,' qnorm ',qnorm(ifld)
      endif

!  fields not updated.

       if ( iter > 1 ) then
       if ( fincLevel(ifld,iter,k) > 10.*fincLevel(ifld,iter-1,k) ) then
       iok=1
       write(nout(myproc),'(A,I2.2,A5,I3.3,X,I3.3,A,I2.2,A)') &
       ' CheckConvergenceByLevel:'//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter ',iter,' lev=',k,kk,&
       ' ifld=',ifld,' breaks. No more iterations on this level'
       return
       endif
       endif

       ENDDO ONFLDS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!! update + iterate 
!

      SELECT CASE (ctype)

      CASE ('REF')

      iok=0
      kk=k+kmn-1

!      if ( mod(iter,5) == 0 ) then
!      edata(:,:,6)=missing
!      CALL SmoothFLD(idim,jdim,edata(1:idim,1:jdim,3))
!      where ( edata(1:idim,1:jdim,3) < epsilon(missing) ) edata(1:idim,1:jdim,3)=epsilon(missing)
!      endif

      REF(:,:,kk)=edata(1:idim,1:jdim,3)

      CASE ('WND')

      iok=0
      kk=k+kmn-1

      PUF5(:,:,kk)=edata(1:idim,1:jdim,3)
 
      PVF5(:,:,kk)=edata(1:idim,1:jdim,4)

      END SELECT
 
      end subroutine CheckConvergenceByLevel 
