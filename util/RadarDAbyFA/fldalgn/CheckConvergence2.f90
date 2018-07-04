      subroutine CheckConvergence2(ctype,iter,iok)
    
      use mod_kons, only : missing
      use mod_nml, only : nscans
      use mod_luio, only : nout
      use mod_radar , only : idim, jdim, OBSDOWSCAN, MODDOWSCAN, rdnam, OBSREFSCAN, MODREFSCAN
      use mod_fldalgn, only : dobfg, maxiters, miniters, miniters, fincScan, fincTOT
      use mod_mpi, only : myproc
  
      implicit none

      character(len=3),   intent(in) :: ctype
      integer, intent(in) :: iter
      integer, intent(inout) :: iok
 
      integer :: ind, nnc, isc, ii
      real :: aux1, dfincTOTthreshold, dfincTOT, dfincScan(10), nv(10), dd(10)

      character(len=2) :: cisc
!!
!
      if ( nscans > 10 ) then
      write(*,*) 'CheckConvergence2 nscans > 10 '
      CALL abort
      endif
!     
! convergence on fit to obs ( only where obs not missing!) 
!
      SELECT CASE (ctype)

      CASE ('WND')

      do isc=1,nscans
      dobfg(:,:)=0.0
      where( OBSDOWSCAN(:,:,isc) /= missing ) dobfg(1:idim,1:jdim) = OBSDOWSCAN(:,:,isc) - MODDOWSCAN (:,:,isc) 
      nv(isc)= count ( OBSDOWSCAN(:,:,isc) /= missing )
      dd(isc)= sum( abs(dobfg(1:idim,1:jdim)) )
      enddo 

      CASE ('REF')

      do isc=1,nscans
      dobfg(:,:)=0.0
      where( OBSREFSCAN(:,:,isc) /= missing .and. MODREFSCAN (:,:,isc) /= missing ) dobfg(1:idim,1:jdim) = OBSREFSCAN(:,:,isc) - MODREFSCAN (:,:,isc)
      nv(isc)= count ( OBSREFSCAN(:,:,isc) /= missing .and. MODREFSCAN (:,:,isc) /= missing )
      dd(isc)= sum( abs(dobfg(1:idim,1:jdim)) )
      enddo

      CASE DEFAULT

      write(*,*) 'CheckConvergence2  wrong ctype '//ctype
      CALL abort

      END SELECT
!
!!
!
      aux1=0.0
      do isc=1,nscans 
      if ( nv(isc) == 0 ) cycle
      dd(isc)=dd(isc)/nv(isc)
      fincScan(iter,isc)=dd(isc)
      aux1=aux1 + dd(isc)
      enddo

      fincTOT(iter)=aux1

      dfincTOT=0.0
      dfincScan(:)=0.0
      nnc=0

      do ii=iter,iter-4,-1
      if ( ii <= 1 ) cycle 
      dfincTOT=dfincTOT + fincTOT(ii)-fincTOT(ii-1)
      do isc=1,nscans
      dfincScan(isc)=dfincScan(isc) + fincScan(ii,isc)-fincScan(ii-1,isc) 
      enddo
      nnc=nnc + 1
      enddo

      if ( nnc > 0 ) then
      dfincTOT=dfincTOT/nnc
      do isc=1,nscans
      dfincScan(isc)=dfincScan(isc)/nnc
      enddo
      endif
!
!! This calculates a dfinc threshold from the 4 first iterartions
!
      dfincTOTthreshold=0
      nnc=0

      do ii=2,4
      if ( ii > iter ) then
      dfincTOTthreshold=0.0
      nnc=0
      exit
      endif
      dfincTOTthreshold=dfincTOTthreshold + fincTOT(ii)-fincTOT(ii-1)
      nnc=nnc+1
      enddo

      if ( nnc > 0 ) then
      dfincTOTthreshold=dfincTOTthreshold/nnc
      endif 

      write(nout(myproc),'(A,I3.3,2(A7,F8.2))') &
      'CheckConvergence2:TOTAL '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter ',iter,' |inc| ',fincTOT(iter),' dfTOT ',dfincTOT 
 
      do isc=1,nscans
      write(cisc(1:2),'(I2.2)') isc
      write(nout(myproc),'(A,I3.3,2(A7,F8.2))') &
      '--CheckConvergence2:'//cisc(1:2)//' '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter ',&
      iter,' |inc| ',dd(isc),' dfinc ',dfincScan(isc)
      enddo

!!!!! ctype dependent?
!
      SELECT CASE (ctype)

      CASE ('WND')

      if ( ( ( fincTOT(iter) < fincTOT(1)*0.1 .or. abs(dfincTOT) < abs(dfincTOTthreshold)*0.05 ) .and. iter > maxval(miniters) ) &
      .or. (iter == maxval(maxiters)) ) then
      iok=1
      write(nout(myproc),*) 'CheckConvergence2:TOTAL '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter ',iter,' convergence reached'
      write(nout(myproc),*) 'CheckConvergence2:TOTAL '//trim(adjustl(rdnam))//' '//ctype(1:3)//' fincTOT=',fincTOT(iter),' thr=',fincTOT(1)*0.1
      write(nout(myproc),*) 'CheckConvergence2:TOTAL '//trim(adjustl(rdnam))//' '//ctype(1:3)//' dfincTOT=',dfincTOT,' thr=',dfincTOTthreshold*0.05
      return
      endif

      if ( iter > 1 .and. fincTOT(iter) > 1.05 * fincTOT(iter-1) ) then
      iok=1
      write(nout(myproc),*) 'CheckConvergence2:TOTAL '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter ',iter,' fincTOT(it) > fincTOT(it-1) convergence reached'
      endif

      CASE ('REF')

      if ( ( fincTOT(iter) < fincTOT(1)*0.05 .or. abs(dfincTOT) < abs(dfincTOTthreshold)*0.01 .and. iter > maxval(miniters) ) &
      .or. (iter == maxval(maxiters)) ) then
      iok=1
      write(nout(myproc),*) 'CheckConvergence2:TOTAL '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter ',iter,' convergence reached'
      write(nout(myproc),*) 'CheckConvergence2:TOTAL '//trim(adjustl(rdnam))//' '//ctype(1:3)//' fincTOT=',fincTOT(iter),' thr=',fincTOT(1)*0.1
      write(nout(myproc),*) 'CheckConvergence2:TOTAL '//trim(adjustl(rdnam))//' '//ctype(1:3)//' dfincTOT=',dfincTOT,' thr=',dfincTOTthreshold*0.05
      return
      endif

      if ( iter > 1 .and. fincTOT(iter) > 1.10 * fincTOT(iter-1) ) then
      iok=1
      write(nout(myproc),*) 'CheckConvergence2:TOTAL '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter ',iter,&
      ' fincTOT(it) > fincTOT(it-1) convergence reached'
      endif

      END SELECT

      end subroutine CheckConvergence2
