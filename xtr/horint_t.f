      subroutine horint_t(nx,ny,nlev_t,
     x                    fip,ttp,tdp,rhp,
     x                    ddp,ffp,qqp,
     x                    fis,mask,
     x                    maxobs,nobs,
     x                    llat,llon,
     x                    inside_obs,
     x                    fip_obs,ttp_obs,rhp_obs,
     x                    ddp_obs,ffp_obs,qqp_obs,
     x                    fis_obs,tdp_obs,
     x                    modgeo,obsgeo,iexclude,
     x                    err_ind)
c
      use glkind, only: jpim,jprb
      use typez, only : geometry
      use interpol

      implicit none
c
c     Input and output parameters
c
      integer(kind=jpim) nx,ny,nlev_t,iexclude
      real(kind=jprb)  fis(nx,ny),
     x      fip(nx,ny,nlev_t),
     x      ttp(nx,ny,nlev_t),
     x      tdp(nx,ny,nlev_t),
     x      qqp(nx,ny,nlev_t),
     x      rhp(nx,ny,nlev_t),
     x      ddp(nx,ny,nlev_t),
     x      ffp(nx,ny,nlev_t)
      logical mask(nx,ny)
      integer(kind=jpim) maxobs,nobs
      logical inside_obs(maxobs)
      real(kind=jprb)  llat(maxobs),llon(maxobs)
      real(kind=jprb)  fis_obs(maxobs),
     x      fip_obs(maxobs,nlev_t),
     x      ttp_obs(maxobs,nlev_t),
     x      tdp_obs(maxobs,nlev_t),
     x      qqp_obs(maxobs,nlev_t),
     x      rhp_obs(maxobs,nlev_t),
     x      ddp_obs(maxobs,nlev_t),
     x      ffp_obs(maxobs,nlev_t)

      type(geometry) :: modgeo,obsgeo
      integer(kind=jpim) :: order,klev
      real(kind=jprb) :: err_ind
c
c-------------------------------------------------------------------------------
      CALL clear_interpol
      CALL set_interpol_misval(err_ind)

      order = 1
      iex   = iexclude 

      IF (ALLOCATED(gp_lat)) DEALLOCATE(gp_lat)
      IF (ALLOCATED(gp_lon)) DEALLOCATE(gp_lon)
      ALLOCATE(gp_lat(nobs),gp_lon(nobs))
      is_a_field = .false.
      gp_lat = llat(1:nobs)
      gp_lon = llon(1:nobs)

      CALL setup_interpol(modgeo,obsgeo)
      CALL setup_weights(order,obsgeo,modgeo,mask)
c
      do klev =1,nlev_t
c
         CALL interpolate(order,
     +     modgeo%nlon,modgeo%nlat,fip(:,:,klev),
     +     nobs,1,fip_obs(1:nobs,klev))

         CALL interpolate(order,
     +     modgeo%nlon,modgeo%nlat,ttp(:,:,klev),
     +     nobs,1,ttp_obs(1:nobs,klev))

         CALL interpolate(order,
     +     modgeo%nlon,modgeo%nlat,tdp(:,:,klev),
     +     nobs,1,tdp_obs(1:nobs,klev))

         CALL interpolate(order,
     +     modgeo%nlon,modgeo%nlat,qqp(:,:,klev),
     +     nobs,1,qqp_obs(1:nobs,klev))

         CALL interpolate(order,
     +     modgeo%nlon,modgeo%nlat,rhp(:,:,klev),
     +     nobs,1,rhp_obs(1:nobs,klev))

         CALL interpolate(order,
     +     modgeo%nlon,modgeo%nlat,ddp(:,:,klev),
     +     nobs,1,ddp_obs(1:nobs,klev))

         CALL interpolate(order,
     +     modgeo%nlon,modgeo%nlat,ffp(:,:,klev),
     +     nobs,1,ffp_obs(1:nobs,klev))

      end do

      CALL interpolate(order,
     +     modgeo%nlon,modgeo%nlat,fis,
     +     nobs,1,fis_obs(1:nobs))

      inside_obs = .false.
      inside_obs(1:nobs) = inside(:,1)

      CALL clear_interpol

c
c
c-------------------------------------------------------------------------------
c
      return
      end
