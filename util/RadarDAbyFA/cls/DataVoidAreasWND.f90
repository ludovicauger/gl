      subroutine DataVoidAreasWND 

      use mod_kons, only : RG, jprb, jpim, missing 
      use mod_luio, only : nout
      use mod_radar, only : idim, jdim, kdim, kmn, ic, jc, imn, jmn, lradarmask, OBSDOWSCAN 
      use mod_radarobop, only : HRADAROBOP, Wdist, mindist, HMASK, WdistL, Hlevlist,iccmin
      use mod_clsver, only : fcls, linemask
      use mod_flds, only : PORO, HEIGHT_HL 
      use mod_nml, only : nscans, verboselev
      use mod_mpi, only : myproc
      use mod_intf, only : connectivity

      implicit none

      integer(kind=jpim) :: icc, i, j, ii, jj, i1, i2, j1, j2, isc, k
      real(kind=jprb)    :: dist, deno, nume, dens 

      integer(kind=jpim)   :: ncls
      logical :: llflag

!
!-------------------------------------------------------------------------------

      ONLEVELS : do k=1,kdim

      if ( verboselev == 1 ) write(nout(myproc),*) 'DataVoidAreasWND: Processing level= ',k

      HMASK=.FALSE.
      ONPPIS : do isc=1,nscans
      where ( HRADAROBOP(:,:,k,isc) > epsilon(missing) .and. OBSDOWSCAN(:,:,isc) /= missing ) HMASK=.TRUE.
      enddo ONPPIS

! extract the holes on this level

      lradarmask=.TRUE.
      where ( .not.HMASK ) lradarmask=.FALSE.
      call connectivity(lradarmask,idim,jdim,fcls,ncls,.FALSE.,.FALSE.,lprint=.FALSE.)

!
!! ONCLS1: There can be some inner radar blind gaps (i.e. HRADAROBOP=0.0) due to having two beams whose projections on
!! model levels do not overlap.
!! To let the deformation field flow into these gaps, change the label from FALSE to TRUE.
!! Be careful not to process the inner central disk (should stay as FALSE)
!
      ONCLS1 : do i=2,ncls
!
! All clusters but the first are inner (implicitly assumes that the biggest cluster is the external) 
! ... and also the point (1,1) is spurious

      if ( fcls(ic-imn+1,jc-jmn+1) == i .or. fcls(1,1) == i ) cycle ONCLS1 
      where ( fcls(:,:) == i ) HMASK(:,:)=.TRUE. 
      enddo ONCLS1 
 
!
!! OROGRAPHY+50m

      where ( (PORO(:,:)/RG+50.) >= HEIGHT_HL(k+kmn-1) ) HMASK(:,:)=.FALSE.

!! IMPROVE THE CLUSTER ANALYSIS
!
! a) fill small holes ( < iccmin ), including the centre (eventually) 

      lradarmask=.TRUE.
      where ( .not.HMASK .and. HEIGHT_HL(k+kmn-1) > (PORO(:,:)/RG+50.) ) lradarmask=.FALSE.

      call connectivity(lradarmask,idim,jdim,fcls,ncls,.FALSE.,.FALSE.,lprint=.FALSE.)

      ONVOID : do i=1,ncls
      icc = count ( fcls(:,:) == i )
      if ( icc >= iccmin .or. fcls(1,1) == i ) cycle ONVOID
      where ( fcls(:,:) == i ) HMASK=.TRUE.
      if ( verboselev == 2 ) write(nout(myproc),*) 'DataVoidAreasWND: k= ',k,' small VOID removed icc=',icc
      enddo ONVOID

!
! b) make the mask more compact  
! b.1)
      lradarmask=.FALSE.

      do i=1,idim
      linemask(i,:)=HMASK(i,:) 
      do j=2,jdim-1
      if ( .not.linemask(i,j) .and. (linemask(i,j-1) .and. linemask(i,j+1)) ) lradarmask(i,j)=.TRUE. 
      enddo
      enddo

      do j=1,jdim
      linemask(:,j)=HMASK(:,j)
      do i=2,idim-1
      if ( .not.linemask(i,j) .and. (linemask(i-1,j) .and. linemask(i+1,j)) ) lradarmask(i,j)=.TRUE.
      enddo
      enddo

      if ( verboselev == 2 ) write(nout(myproc),*) 'DataVoidAreasWND: k= ',k,' count of bridge points: ',count(lradarmask)

      where ( lradarmask ) HMASK(:,:)=.TRUE.

! b.2) 
      lradarmask=.TRUE.
      where ( .not.HMASK .and. HEIGHT_HL(k+kmn-1) > (PORO(:,:)/RG+50.) ) lradarmask=.FALSE.

      call connectivity(lradarmask,idim,jdim,fcls,ncls,.FALSE.,.FALSE.,lprint=.FALSE.)

      ONCLS2 : do i=2,ncls
      if ( fcls(ic-imn+1,jc-jmn+1) == i .or. fcls(1,1) == i ) cycle ONCLS2
      where ( fcls(:,:) == i ) HMASK(:,:)=.TRUE.
      enddo ONCLS2 

! c) remove small clusters ( < iccmin )

      lradarmask=.TRUE.
      where ( HMASK ) lradarmask=.FALSE.

      call connectivity(lradarmask,idim,jdim,fcls,ncls,.FALSE.,.FALSE.,lprint=.FALSE.)

      ONCLS3 : do i=2,ncls
      if ( fcls(ic-imn+1,jc-jmn+1) == i .or. fcls(1,1) == i ) cycle ONCLS3
      icc = count ( fcls(:,:) == i )
      if ( icc >= iccmin ) cycle ONCLS3
      where ( fcls(:,:) == i ) HMASK(:,:)=.FALSE.
      if ( verboselev == 2 ) write(nout(myproc),*) 'DataVoidAreasWND: k= ',k,' small cluster removed icc=',icc
      enddo ONCLS3 
!
!! CHECK ON NON-EMPTY LEVEL
!
      icc=0
      ONPPIS2 : do isc=1,nscans
      icc = icc + count ( HRADAROBOP(:,:,k,isc) > epsilon(missing) )
      enddo ONPPIS2

      if ( count( HMASK ) < 0.05*icc ) then
      write(nout(myproc),*) 'DataVoidAreasWND:WARNING level k=',k,' empty data=',count( HMASK ),' threshold(5%)=',0.05*icc
      Hlevlist(k)=.FALSE.
      cycle ONLEVELS
      endif

!
!! Compute Weights for the q vector field
!
      call CalQWdist(k)

      enddo ONLEVELS 

      end subroutine DataVoidAreasWND  
