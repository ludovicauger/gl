c Library:ver $RCSfile: horint_t.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: horint_t.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:37:57  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      subroutine horint_t(nx,ny,nlev_t,
     x                    fip,ttp,rhp,ddp,ffp,qqp,
     x                    maxobs,nobs,
     x                    lat,lon,
     x                    inside_obs,
     x                    fip_obs,ttp_obs,rhp_obs,
     x                    ddp_obs,ffp_obs,qqp_obs,
     x                    modgeo,obsgeo,iexclude)
c
      use types, only : geometry
      use interpol

      implicit none
c
c     Input and output parameters
c
      integer nx,ny,nlev_t,iexclude
      real  fip(nx,ny,nlev_t),
     x      ttp(nx,ny,nlev_t),
     x      qqp(nx,ny,nlev_t),
     x      rhp(nx,ny,nlev_t),
     x      ddp(nx,ny,nlev_t),
     x      ffp(nx,ny,nlev_t)
      integer maxobs,nobs
      logical inside_obs(maxobs)
      real  lat(maxobs),lon(maxobs)
      real  fip_obs(maxobs,nlev_t),
     x      ttp_obs(maxobs,nlev_t),
     x      qqp_obs(maxobs,nlev_t),
     x      rhp_obs(maxobs,nlev_t),
     x      ddp_obs(maxobs,nlev_t),
     x      ffp_obs(maxobs,nlev_t)

      type(geometry) :: modgeo,obsgeo
      integer :: order,klev
c
c-------------------------------------------------------------------------------
      CALL clear_interpol

      order = 1
      iex   = iexclude 

      IF (ALLOCATED(gp_lat)) DEALLOCATE(gp_lat)
      IF (ALLOCATED(gp_lon)) DEALLOCATE(gp_lon)
      ALLOCATE(gp_lat(nobs),gp_lon(nobs))
      is_a_field = .false.
      gp_lat = lat(1:nobs)
      gp_lon = lon(1:nobs)

      CALL setup_interpol(modgeo,obsgeo)
      CALL setup_weights(order,obsgeo,modgeo)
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

      inside_obs = .false.
      inside_obs(1:nobs) = inside(:,1)

c
c
c-------------------------------------------------------------------------------
c
      return
      end
