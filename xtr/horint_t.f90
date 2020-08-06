      subroutine horint_t(nx,ny,nlev_t,                                 &
     &                    fip,ttp,tdp,rhp,                              &
     &                    ddp,ffp,qqp,                                  &
     &                    fis,                                          &
     &                    maxobs,nobs,                                  &
     &                    llat,llon,                                    &
     &                    inside_obs,                                   &
     &                    fip_obs,ttp_obs,rhp_obs,                      &
     &                    ddp_obs,ffp_obs,qqp_obs,                      &
     &                    fis_obs,tdp_obs,                              &
     &                    modgeo,obsgeo,iexclude)
!
      use glkind, only: jpim,jprb
      use typez, only : geometry
      use interpol, only : gp_lat,gp_lon,iex,is_a_field,inside, &
                           clear_interpol,interpolate, &
                           setup_interpol,setup_weights,demand_inside

      implicit none
!
!     Input and output parameters
!
      integer(kind=jpim) nx,ny,nlev_t,iexclude
      real(kind=jprb)  fis(nx,ny),                                      &
     &      fip(nx,ny,nlev_t),                                          &
     &      ttp(nx,ny,nlev_t),                                          &
     &      tdp(nx,ny,nlev_t),                                          &
     &      qqp(nx,ny,nlev_t),                                          &
     &      rhp(nx,ny,nlev_t),                                          &
     &      ddp(nx,ny,nlev_t),                                          &
     &      ffp(nx,ny,nlev_t)
      integer(kind=jpim) maxobs,nobs
      logical inside_obs(maxobs)
      real(kind=jprb)  llat(maxobs),llon(maxobs)
      real(kind=jprb)  fis_obs(maxobs),                                 &
     &      fip_obs(maxobs,nlev_t),                                     &
     &      ttp_obs(maxobs,nlev_t),                                     &
     &      tdp_obs(maxobs,nlev_t),                                     &
     &      qqp_obs(maxobs,nlev_t),                                     &
     &      rhp_obs(maxobs,nlev_t),                                     &
     &      ddp_obs(maxobs,nlev_t),                                     &
     &      ffp_obs(maxobs,nlev_t)

      type(geometry) :: modgeo,obsgeo
      integer(kind=jpim) :: order,klev
!
!-------------------------------------------------------------------------------
      CALL clear_interpol

      order = 1
      iex   = iexclude

      IF (ALLOCATED(gp_lat)) DEALLOCATE(gp_lat)
      IF (ALLOCATED(gp_lon)) DEALLOCATE(gp_lon)
      ALLOCATE(gp_lat(nobs),gp_lon(nobs))
      is_a_field    = .false.
      demand_inside = .false.
      gp_lat = llat(1:nobs)
      gp_lon = llon(1:nobs)

      CALL setup_interpol(modgeo,obsgeo)
      CALL setup_weights(order,obsgeo,modgeo)
!
      do klev =1,nlev_t
!
         CALL interpolate(order,                                        &
     &     modgeo%nlon,modgeo%nlat,fip(:,:,klev),                       &
     &     nobs,1,fip_obs(1:nobs,klev))

         CALL interpolate(order,                                        &
     &     modgeo%nlon,modgeo%nlat,ttp(:,:,klev),                       &
     &     nobs,1,ttp_obs(1:nobs,klev))

         CALL interpolate(order,                                        &
     &     modgeo%nlon,modgeo%nlat,tdp(:,:,klev),                       &
     &     nobs,1,tdp_obs(1:nobs,klev))

         CALL interpolate(order,                                        &
     &     modgeo%nlon,modgeo%nlat,qqp(:,:,klev),                       &
     &     nobs,1,qqp_obs(1:nobs,klev))

         CALL interpolate(order,                                        &
     &     modgeo%nlon,modgeo%nlat,rhp(:,:,klev),                       &
     &     nobs,1,rhp_obs(1:nobs,klev))

         CALL interpolate(order,                                        &
     &     modgeo%nlon,modgeo%nlat,ddp(:,:,klev),                       &
     &     nobs,1,ddp_obs(1:nobs,klev))

         CALL interpolate(order,                                        &
     &     modgeo%nlon,modgeo%nlat,ffp(:,:,klev),                       &
     &     nobs,1,ffp_obs(1:nobs,klev))

      end do

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,fis,                                 &
     &     nobs,1,fis_obs(1:nobs))

      inside_obs = .false.
      inside_obs(1:nobs) = inside(:,1)

      CALL clear_interpol

!
!
!-------------------------------------------------------------------------------
!
      return
      end subroutine horint_t
