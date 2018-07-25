      SUBROUTINE myreflectsimX

      use mod_kons, only : JPIM, JPRB, missing
      use mod_luio, only : nout
      use mod_radar, only : idim, jdim, kdim, kmn, MODREFSCAN, THREF, obscal, modcal, rdnam
      use mod_radarobop, only : HMASK,HRADAROBOP
      use mod_flds, only : REF 
      use mod_nml, only : nscans, verboselev
      use mod_mpi, only : myproc

      implicit none

      integer :: isc, k, kk, ic1, ic2, ndis, ntot, ncsk
      real(kind=JPRB) :: elev 

      if ( count( obscal(1:4,1:nscans) == missing ) > 0 ) then
      write(*,*) 'myreflectsimX: calvals == missing ?! myproc=',myproc,' rdnam ',trim(rdnam)
      endif

      do k=1,kdim
      kk=k+kmn-1
      ic1=count( REF(:,:,kk) == missing )
      ic2=count( HRADAROBOP(:,:,k,:) == missing )

      if ( ic1 > 0 .or. ic2 > 0 ) then
      write(*,*) 'myreflectsimX: REF ,HRADAROBOP == missing ?! k=',k,' kk=',kk
      call abort
      endif
      enddo

      IF ( any(modcal(1:4,1:nscans) == missing) )  THEN 

      do isc=1,nscans

      MODREFSCAN(:,:,isc) = 0.0_JPRB 
      HMASK=.FALSE.
      do k=1,kdim
      where ( HRADAROBOP(:,:,k,isc) > epsilon(missing) ) HMASK=.TRUE.
      enddo

      do k=1,kdim
      kk=k+kmn-1
      MODREFSCAN(:,:,isc) = MODREFSCAN(:,:,isc) + HRADAROBOP(:,:,k,isc) * REF(:,:,kk)
      enddo

      call CalRef(MODREFSCAN(1:idim,1:jdim,isc),HMASK(1:idim,1:jdim),idim*jdim,'MODREFSCAN',isc,.TRUE.)

      ndis=count(HMASK)
      ntot=count(MODREFSCAN(:,:,isc) > 0.0_JPRB .AND. HMASK)
      if ( ndis /= ntot ) write(nout(myproc),*) 'myreflectsimX:WARNING: MODEL GP with REF data /= GP in HMASK ',ntot,ndis

      ncsk=count(MODREFSCAN(:,:,isc) <= THREF(:,:,isc) .AND. HMASK)
      write(nout(myproc),*) 'myreflectsimX: Number MODEL GP CSK (i.e. MODREF <= THREF) scan=',isc,' is ',ncsk,' %CSK=',100.0*ncsk/ntot

!      MODREFSCAN(:,:,isc)=MODREFSCAN(:,:,isc)-modcal(1,isc)+obscal(1,isc)

      where ( MODREFSCAN(:,:,isc) > THREF(:,:,isc) ) &
      MODREFSCAN(:,:,isc)=((obscal(2,isc)-obscal(1,isc))/(modcal(2,isc)-modcal(1,isc)))*(MODREFSCAN(:,:,isc)-modcal(1,isc))+obscal(1,isc)

      ncsk=count(MODREFSCAN(:,:,isc) <= THREF(:,:,isc) .AND. HMASK)
      write(nout(myproc),*) 'myreflectsimX: Number MODEL GP CSK (i.e. MODREF <= THREF) X-CALed  scan=',isc,' is ',ncsk,' %CSK=',100.0*ncsk/ntot 
      where ( HMASK .and. MODREFSCAN(:,:,isc) < THREF(:,:,isc) ) MODREFSCAN(:,:,isc)=THREF(:,:,isc)

      where ( .not.HMASK ) MODREFSCAN(:,:,isc)=missing
 
      enddo ! on scans

      ELSE

      do isc=1,nscans

      MODREFSCAN(:,:,isc) = 0.0_JPRB
      HMASK=.FALSE.
      do k=1,kdim
      where ( HRADAROBOP(:,:,k,isc) > epsilon(missing) ) HMASK=.TRUE.
      enddo

      do k=1,kdim
      kk=k+kmn-1
      MODREFSCAN(:,:,isc) = MODREFSCAN(:,:,isc) + HRADAROBOP(:,:,k,isc) * REF(:,:,kk)
      enddo

!      MODREFSCAN(:,:,isc)=MODREFSCAN(:,:,isc)-modcal(1,isc)+obscal(1,isc)

      where ( MODREFSCAN(:,:,isc) > THREF(:,:,isc) ) &
      MODREFSCAN(:,:,isc)=((obscal(2,isc)-obscal(1,isc))/(modcal(2,isc)-modcal(1,isc)))*(MODREFSCAN(:,:,isc)-modcal(1,isc))+obscal(1,isc)

      where ( HMASK .and. MODREFSCAN(:,:,isc) < THREF(:,:,isc) ) MODREFSCAN(:,:,isc)=THREF(:,:,isc)

      where ( .not.HMASK ) MODREFSCAN(:,:,isc)=missing

      enddo ! on scans

      ENDIF
 
      END SUBROUTINE myreflectsimX 
