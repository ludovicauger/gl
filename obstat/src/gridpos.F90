subroutine gridpos(idx,zlat,zlon,nbgrlat, nbgrlon,ilat,ilon,nbhrlat, nbhrlon, jlat, jlon,nblocrlat,nblocrlon,klat,klon)
!
!    DESCRIPTION
!    -----------
!    define grids and observation position within the grid
!
!    INTERFACE
!    ---------
!     CALL gridpos(idx,zlat,zlon,nbgrlat, nbgrlon,ilat,ilon,nbhrlat, nbhrlon, jlat, jlon)
!           idx       =   stat block index
!           zlat      =   obs latitude
!           zlon      =   obs longitude
!           nbgrlat   =   number of longitudes for high res grids
!           nbgrlon   =   number of latitudes for high res grids
!           ilat      =   latitude index within the high res grid
!           ilon      =   longitude index within the high res grid
!           nbhrlat   =   number of latitudes for low res grids
!           nbhrlon   =   number of longitudes for low res grids
!           jlat      =   latitude index within the low res grid
!           jlon      =   longitude index within the low res grid
!           nblocrlat =   number of latitudes for targeted sites grid
!           nblocrlon =   number of longitudes for targeted sites grid
!           jlat      =   latitude index within the targeted sites grid
!           jlon      =   longitude index within the targeted sites grid
!
!      GRIDPOS is called from obstat/updsoft.F90
!
!     EXTERNALS
!     ---------
!         None
!
!     MODIFICATIONS
!     -------------
!
!     M.DAHOUI          ECMWF           2009/06/01            *Original*

use globvar
use obsdata
use statsoft
use bufrcodes
use general

implicit none

real, intent(in) :: zlat, zlon
integer, intent(inout) :: idx, nbgrlat, nbgrlon, nbhrlat, nbhrlon, ilat, ilon, jlat, jlon,&
                          nblocrlat, nblocrlon,klat,klon

integer :: ndgl, ii, ij
real :: zgglat, zgglon
real :: zresol


if (sta(idx)%gridtyp=='REGULAR') then

   ndgl=int(180/sta(idx)%resol)
   zresol=180./ndgl                       ! Effective resolution


   if (.not.allocated(gaussgrid)) then
       if (lalldata) then
         allocate(gaussgrid(2000))
         do ii=1, 2000
          nullify(gaussgrid(ii)%zlatedge)
          nullify(gaussgrid(ii)%zlonedge)
          nullify(gaussgrid(ii)%nlatpts)
          nullify(gaussgrid(ii)%zgauslat)
         enddo
       else
         allocate(gaussgrid(insdef))
         do ii=1, insdef
          nullify(gaussgrid(ii)%zlatedge)
          nullify(gaussgrid(ii)%zlonedge)
          nullify(gaussgrid(ii)%nlatpts)
          nullify(gaussgrid(ii)%zgauslat)
         enddo
       endif
   endif

   if (sta(idx)%highresgrib == 'y' .and. .not.(associated(gaussgrid(idx)%zlatedge))) then

      allocate(gaussgrid(idx)%zlatedge(ndgl+1))
      allocate(gaussgrid(idx)%zlonedge(1,1+ndgl*2))

      do ii=1, ndgl+1
        zgglat=zresol
        gaussgrid(idx)%zlatedge(ii)=90.-(ii-1)*zgglat
      enddo
      do ii=1, 1+2*ndgl
        zgglon=zresol
        gaussgrid(idx)%zlonedge(1,ii)=(ii-1)*zgglon
      enddo
   endif

   if (sta(idx)%highresgrib == 'y') then
     ilat=CEILING((gaussgrid(idx)%zlatedge(1)-zlat)/zresol)
     ilon=CEILING((zlon-gaussgrid(idx)%zlonedge(1,1))/zresol)
     if (ilat .eq. 0 ) ilat=1
     if (ilon .eq. 0 ) ilon=2*ndgl
   else
     ilat=1
     ilon=1
   endif

   
   if (sta(idx)%lowresgrib == 'y' .or. sta(idx)%fovgrib == 'y') then
       jlat=CEILING((zgrnorth-zlat)/sta(idx)%zhlat)
       jlon=CEILING((zlon-zgrwest)/sta(idx)%zhlon)
       if (jlat .eq. 0 ) jlat=1
       if (jlon .eq. 0 ) jlon=1
   else
       jlat=1
       jlon=1
   endif

   if (sta(idx)%locgrib == 'y') then
       klat=CEILING((zgrnorth-zlat)/sta(idx)%zloclat)
       klon=CEILING((zlon-zgrwest)/sta(idx)%zloclon)
       if (klat .eq. 0 ) klat=1
       if (klon .eq. 0 ) klon=1
       nblocrlon=int(360/sta(idx)%zloclon)
       nblocrlat=int(180/sta(idx)%zloclat)
   else
       klat=1
       klon=1
       nblocrlon=1
       nblocrlat=1
   endif

   nbgrlat=ndgl
   nbgrlon=2*ndgl

   nbhrlon=int(360/sta(idx)%zhlon)
   nbhrlat=int(180/sta(idx)%zhlat)

else

   ndgl=int(sta(idx)%resol)+1


   if (.not.allocated(gaussgrid)) then
       allocate(gaussgrid(insdef))
       do ii=1, insdef
          nullify(gaussgrid(ii)%zlatedge)
          nullify(gaussgrid(ii)%zlonedge)
          nullify(gaussgrid(ii)%nlatpts)
          nullify(gaussgrid(ii)%zgauslat)
       enddo
   endif
   if (sta(idx)%highresgrib == 'y' .and. .not.(associated(gaussgrid(idx)%zlatedge))) then

      allocate(gaussgrid(idx)%zlatedge(ndgl+1))
      allocate(gaussgrid(idx)%nlatpts(ndgl))
      allocate(gaussgrid(idx)%zgauslat(ndgl))

      call sucalcgauw(idx,ndgl,gaussgrid(idx)%zlatedge,gaussgrid(idx)%zgauslat,gaussgrid(idx)%nlatpts)

      if ( sta(idx)%gridtyp =='REGGAUSSIAN') &
             gaussgrid(idx)%nlatpts(:)=ndgl*2

      allocate(gaussgrid(idx)%zlonedge(ndgl,1+2*ndgl))

      do ii=1, ndgl
        zgglon=360./gaussgrid(idx)%nlatpts(ii)
        gaussgrid(idx)%zlonedge(ii,1)=360-(zgglon/2.)
        do ij=2, gaussgrid(idx)%nlatpts(ii)+1
          gaussgrid(idx)%zlonedge(ii,ij)=(ij-1)*zgglon-(zgglon/2.)
        enddo
      enddo

   endif
   if (sta(idx)%highresgrib == 'y') then
     latloop2 : do ii=1, ndgl
        if (zlat .le. gaussgrid(idx)%zlatedge(ii) .and. &
           zlat .gt. gaussgrid(idx)%zlatedge(ii+1)) then
           ilat=ii
           exit latloop2
        endif
     enddo latloop2
     if ( zlon .ge. gaussgrid(idx)%zlonedge(ilat,1) .or. &
            zlon .lt. gaussgrid(idx)%zlonedge(ilat,2) ) then
         ilon=1
     else
       lonloop2 : do ii=2, gaussgrid(idx)%nlatpts(ilat)
          if (zlon .ge. gaussgrid(idx)%zlonedge(ilat,ii) .and. &
             zlon .lt. gaussgrid(idx)%zlonedge(ilat,ii+1)) then
             ilon=ii
             exit lonloop2
          endif
       enddo lonloop2
     endif
   else
     ilon=1
     ilat=1
   endif

   if (sta(idx)%lowresgrib == 'y' .or. sta(idx)%fovgrib == 'y') then
       jlat=CEILING((zgrnorth-zlat)/sta(idx)%zhlat)
       jlon=CEILING((zlon-zgrwest)/sta(idx)%zhlon)
       if (jlat .eq. 0 ) jlat=1
       if (jlon .eq. 0 ) jlon=1
   else
       jlat=1
       jlon=1
   endif

   if (sta(idx)%locgrib == 'y') then
       klat=CEILING((zgrnorth-zlat)/sta(idx)%zloclat)
       klon=CEILING((zlon-zgrwest)/sta(idx)%zloclon)
       if (klat .eq. 0 ) klat=1
       if (klon .eq. 0 ) klon=1
       nblocrlon=int(360/sta(idx)%zloclon)
       nblocrlat=int(180/sta(idx)%zloclat)
   else
       klat=1
       klon=1
       nblocrlon=1
       nblocrlat=1
   endif

   nbgrlat=int(sta(idx)%resol)+1
   nbgrlon=2*nbgrlat

   nbhrlon=int(360/sta(idx)%zhlon)
   nbhrlat=int(180/sta(idx)%zhlat)


endif

end
