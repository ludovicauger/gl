      subroutine Overlap

      use mod_kons, only : jpim, jprm, jprb, missing
      use mod_luio, only : nout
      use mod_radar, only : idim, jdim, rdnam, radaractive
      use mod_radar, only : OBSDOWSCAN, MODDOWSCAN, OBSREFSCAN, MODREFSCAN, THREF, ldiskmask
      use mod_flds, only : PORO
      use mod_nml, only : lhydro
      use mod_mpi, only : myproc
      use mod_nml, only : nscans
 
      implicit none

      integer :: ndmpout,k,luorec
      integer(kind=jpim) :: isc, cc, cco

      if ( lhydro ) then

! this x-calibrate mod-obs ref
      call myreflectsimX

      do isc=1,nscans
      cc=count( MODREFSCAN(:,:,isc) > THREF(:,:,isc) .AND. OBSREFSCAN(:,:,isc) > THREF(:,:,isc) ) 
      cco=count ( ldiskmask(:,:,isc) )

      write(nout(myproc),*) 'Overlap: '//trim(adjustl(rdnam))//' REFLECTIVITY isc=',isc,' cc/cco= ',(1.0*cc)/cco

! minimum overlap hardcoded to 15%
      if ( (1.0*cc)/cco < 0.15 ) radaractive(isc,1)=0
      enddo

      endif

      call mydopplsim2(1)

      do isc=1,nscans
      cc=count( MODDOWSCAN(:,:,isc) /= missing .AND. OBSDOWSCAN(:,:,isc) /= missing )
      cco=count ( ldiskmask(:,:,isc) )

      write(nout(myproc),*) 'Overlap: '//trim(adjustl(rdnam))//' DOW isc=',isc,' cc/cco= ',(1.0*cc)/cco

! minimum overlap hardcoded to 15%
      if ( (1.0*cc)/cco < 0.15 ) radaractive(isc,2)=0 
      enddo

      end subroutine Overlap
