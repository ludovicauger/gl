c Library:ver $RCSfile: horint_s.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: horint_s.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:37:58  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      subroutine horint_s(nx,ny,nlev,
     x                    pmsl,ntotal,vis,q2m,
     x                    t2m,rh2m,u10m,v10m,accprl,accprc,
     x                    mask,
     x                    maxobs,nobs,
     x                    llat,llon,
     x                    inside_obs,
     x                    pmsl_obs,ntotal_obs,vis_obs,q2m_obs,
     x                    t2m_obs,rh2m_obs,
     x                    u10m_obs,v10m_obs,
     x                    accprl_obs,accprc_obs,
     x                    modgeo,obsgeo,iexclude)
c
      use types, only : geometry
      use interpol
      use griblist

      implicit none
c
c     Input and output parameters
c
      integer nx,ny,nlev,kobs,iexclude
      real pmsl(nx,ny),
     x      t2m(nx,ny),
     x      q2m(nx,ny),
     x     rh2m(nx,ny),
     x     u10m(nx,ny),
     x     v10m(nx,ny),
     x   accprl(nx,ny),
     x   accprc(nx,ny),
     x      vis(nx,ny),
     x   ntotal(nx,ny)
      logical mask(nx,ny)
      integer maxobs,nobs
      logical inside_obs(maxobs)
      real llat(maxobs),llon(maxobs)
      real pmsl_obs(maxobs),
     x      t2m_obs(maxobs),
     x      q2m_obs(maxobs),
     x     rh2m_obs(maxobs),
     x     u10m_obs(maxobs),
     x     v10m_obs(maxobs),
     x   accprl_obs(maxobs),
     x   accprc_obs(maxobs),
     x      vis_obs(maxobs),
     x   ntotal_obs(maxobs)

      type(geometry) :: modgeo,obsgeo
      integer :: order
c
c-------------------------------------------------------------------------------
c
      ! Set debug level for interpolation

      int_print = 0
c
      pmsl = alog( pmsl )
c
c     Horizontal interpolation to observation positions

      CALL clear_interpol

      iex = iexclude

      is_a_field = .false.

      IF(ALLOCATED(gp_lat)) DEALLOCATE(gp_lat)
      IF(ALLOCATED(gp_lon)) DEALLOCATE(gp_lon)
      ALLOCATE(gp_lat(nobs),gp_lon(nobs))
      gp_lat = llat(1:nobs)
      gp_lon = llon(1:nobs)

      order = 1

      CALL setup_interpol(modgeo,obsgeo)
      CALL setup_weights(order,obsgeo,modgeo,mask)

      CALL interpolate(order,                   
     +     modgeo%nlon,modgeo%nlat,pmsl,    
     +     nobs,1,pmsl_obs(1:nobs))

      CALL interpolate(order,                   
     +     modgeo%nlon,modgeo%nlat,t2m,    
     +     nobs,1,t2m_obs(1:nobs))

      CALL interpolate(order,                   
     +     modgeo%nlon,modgeo%nlat,rh2m,    
     +     nobs,1,rh2m_obs(1:nobs))

      CALL interpolate(order,                   
     +     modgeo%nlon,modgeo%nlat,q2m,    
     +     nobs,1,q2m_obs(1:nobs))

      CALL interpolate(order,                   
     +     modgeo%nlon,modgeo%nlat,u10m,    
     +     nobs,1,u10m_obs(1:nobs))

      CALL interpolate(order,                   
     +     modgeo%nlon,modgeo%nlat,v10m,    
     +     nobs,1,v10m_obs(1:nobs))

      CALL interpolate(order,                   
     +     modgeo%nlon,modgeo%nlat,accprl,    
     +     nobs,1,accprl_obs(1:nobs))

      CALL interpolate(order,                   
     +     modgeo%nlon,modgeo%nlat,accprc,    
     +     nobs,1,accprc_obs(1:nobs))

      CALL interpolate(order,                   
     +     modgeo%nlon,modgeo%nlat,ntotal,    
     +     nobs,1,ntotal_obs(1:nobs))

      CALL interpolate(order,                   
     +     modgeo%nlon,modgeo%nlat,vis,    
     +     nobs,1,vis_obs(1:nobs))
      inside_obs = .FALSE.
      inside_obs(1:nobs)  = inside(:,1)
      do kobs=1,nobs
         if( inside_obs(kobs) ) pmsl_obs(kobs) = exp(pmsl_obs(kobs))
      end do
c
      pmsl = exp( pmsl )
c
c-------------------------------------------------------------------------------
c
      return
      end
