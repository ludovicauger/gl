      subroutine DataVoidAreasREF 
!
      use mod_kons, only : RG, jprb,jpim, missing 
      use mod_luio, only : nout
      use mod_radar, only : idim, jdim, kdim, kmn, ic, jc, imn, jmn, lradarmask
      use mod_radar, only : MODREFSCAN, OBSREFSCAN, THREF 
      use mod_radarobop, only : HMASK, HRADAROBOP, Hlevlist,iccmin
      use mod_flds, only : PORO, HEIGHT_HL
      use mod_clsver, only : fcls
      use mod_nml, only : nscans, verboselev
      use mod_mpi, only : myproc
      use mod_intf, only : connectivity
      implicit none

      integer(kind=jpim) :: icc, i, j, ii, jj, i1, i2, j1, j2, isc, k
      real(kind=jprb)    :: dist, deno, nume, dens 
      integer(kind=jpim) :: ncls
      logical :: llflag
!
!-------------------------------------------------------------------------------

      ONLEVELS : do k=1,kdim

      if ( verboselev == 1 ) write(nout(myproc),*) 'DataVoidAreasREF: Processing level= ',k

      HMASK=.FALSE.
      ONPPIS : do isc=1,nscans
      where ( HRADAROBOP(:,:,k,isc) > epsilon(missing) ) HMASK=.TRUE. 
      enddo ONPPIS

! extract the holes on this level

      lradarmask=.TRUE.
      where ( .not.HMASK ) lradarmask=.FALSE. 

      CALL connectivity(lradarmask,idim,jdim,fcls(:,:),ncls,.FALSE.,.FALSE.,lprint=.FALSE.)
!
!! ONCLS1: There can be some inner radar blind gaps (i.e. HRADAROBOP=0.0) due to having two beams whose projections on
!! model levels do not overlap.
!! To let the deformation field flow into these gaps, change the label from FALSE to TRUE.
!! Be careful not to process the inner central disk (should stay as FALSE)
!
      ONCLS1 : do i=2,ncls

! All clusters but the first are inner, that's why loops from 2
! ... and also the point (1,1) is spurious
!
      if ( fcls(ic-imn+1,jc-jmn+1) == i .or. fcls(1,1) == i ) cycle ONCLS1

      where ( fcls(:,:) == i ) HMASK(:,:)=.TRUE.
      enddo ONCLS1

! OROGRAPHY+50m

      where ( (PORO(:,:)/RG+50.) >= HEIGHT_HL(k+kmn-1) ) HMASK(:,:)=.FALSE.

!! CHECK ON NON-EMPTY LEVEL

      icc=0
      ONPPIS2 : do isc=1,nscans
      icc = icc + count ( HMASK .and. OBSREFSCAN(:,:,isc) > THREF(:,:,isc) .and. MODREFSCAN(:,:,isc) > THREF(:,:,isc) ) 
      enddo ONPPIS2

      if ( icc < 0.05*count(HMASK) ) then
      write(nout(myproc),*) 'DataVoidAreasREF:WARNING level k=',k,' empty icc=',icc,' thrhold(5% of HMASK)=',0.05*count(HMASK)
      Hlevlist(k)=.FALSE.
      cycle ONLEVELS
      endif

!! Compute Weights for the q vector field
!

      CALL CalQWdist(k)
 
      enddo ONLEVELS 

      end subroutine DataVoidAreasREF  
