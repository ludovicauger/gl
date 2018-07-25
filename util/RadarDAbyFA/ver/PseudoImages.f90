      subroutine PseudoImages(cmode)

      use mod_kons, only : jpim, jprm, jprb, missing
      use mod_luio, only : nout, dumpluo
      use mod_radar, only : idim, jdim, rdnam, lradarmask
      use mod_radar, only : OBSDOWSCAN, MODDOWSCAN, OBSREFSCAN, MODREFSCAN, THREF, ldiskmask
      use mod_flds, only : PORO
      use mod_nml, only : lhydro
      use mod_mpi, only : myproc
      use mod_nml, only : nscans
 
      implicit none

      character(len=3), intent(in) :: cmode

      integer :: ndmpout,k,luorec
      integer :: cc, cco, isc

      if ( .not.lhydro ) then
      write(*,*) 'PseudoImages: lhydro must be TRUE for mode verification'
      call abort
      endif 

      if ( cmode(1:3) == 'VER' ) THEN

! cross clibrated
      call myreflectsimX

      do isc=1,nscans
      cc=count( MODREFSCAN(:,:,isc) > THREF(:,:,isc) .AND. OBSREFSCAN(:,:,isc) > THREF(:,:,isc) ) 
      cco=count ( ldiskmask(:,:,isc) )
      write(nout(myproc),*) 'PseudoImages: '//trim(adjustl(rdnam))//' REFLECTIVITY isc=',isc,' cc/cco= ',(1.0*cc)/cco
      enddo

      call mydopplsim2(1)

      do isc=1,nscans
      cc=count( MODDOWSCAN(:,:,isc) /= missing .AND. OBSDOWSCAN(:,:,isc) /= missing )
      cco=count ( ldiskmask(:,:,isc) )
      write(nout(myproc),*) 'PseudoImages: '//trim(adjustl(rdnam))//' DOW isc=',isc,' cc/cco= ',(1.0*cc)/cco
      enddo

      ELSEIF ( cmode(1:3) == 'BOG' ) THEN

      call myreflectsim

      call mydopplsim2(1)


      do isc=1,nscans
      OBSREFSCAN(:,:,isc)=MODREFSCAN(:,:,isc)

      where ( OBSREFSCAN(:,:,isc) <= THREF(:,:,isc) .and. OBSREFSCAN(:,:,isc) /= missing ) OBSREFSCAN(:,:,isc)=THREF(:,:,isc)

      lradarmask=.FALSE.
      where ( OBSREFSCAN(:,:,isc) /= missing ) lradarmask=.TRUE.
      
      call CalRef(OBSREFSCAN(1:idim,1:jdim,isc),lradarmask(1:idim,1:jdim),idim*jdim,'SIMREFSCAN',isc,.TRUE.)

! csk bins do not produce wind measurements
! include here the sign convention change, vr_obs > 0 outwards, vr_mf < 0 outwards
! from now on, OBSDOWSCAN points outwards when positive. ready to BUFR encoding
      lradarmask=.FALSE.
!      where ( OBSREFSCAN(:,:,isc) > THREF(:,:,isc)  ) 
      where ( OBSREFSCAN(:,:,isc) /= missing ) 
      OBSDOWSCAN(:,:,isc)=-1 * MODDOWSCAN(:,:,isc) 
      lradarmask=.TRUE.
      end where

      call CalRef(OBSDOWSCAN(1:idim,1:jdim,isc),lradarmask(1:idim,1:jdim),idim*jdim,'SIMDOWSCAN',isc,.TRUE.)

      enddo

      ELSE

      write(*,*) 'PseudoImages: wrong cmode ',cmode
      call abort

      ENDIF

! File contains 
! PORO
! OBSDOWSCAN (isc=1:nscans)
! MODDOWSCAN (isc=1:nscans) 
! OBSREFSCAN (isc=1:nscans)
! MODREFSCAN (isc=1:nscans)
! THREF      (isc=1:nscans)
!
      ndmpout=dumpluo(myproc)
      luorec=1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PORO(1:idim,1:jdim),kind=jprm))

      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(OBSDOWSCAN(1:idim,1:jdim,k),kind=jprm))
      enddo

      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(MODDOWSCAN(1:idim,1:jdim,k),kind=jprm))
      enddo

      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(OBSREFSCAN(1:idim,1:jdim,k),kind=jprm))
      enddo

      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(MODREFSCAN(1:idim,1:jdim,k),kind=jprm))
      enddo

      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(THREF(1:idim,1:jdim,k),kind=jprm))
      enddo

      end subroutine PseudoImages
