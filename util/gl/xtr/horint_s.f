      subroutine horint_s(nx,ny,                                        &
     &                   pmsl,ntotal,vis,q2m,td2m,                      &
     &                   t2m,rh2m,u10m,v10m,accprl,accprc,              &
     &                   fis,mask,                                      &

     &                   tmin,                                          &
     &                   tmax,                                          &
     &                   gust,                                          &
     &                   gus6,wmax,                                     &

     &                   maxobs,nobs,                                   &
     &                   llat,llon,                                     &
     &                   inside_obs,                                    &
     &                   pmsl_obs,ntotal_obs,vis_obs,q2m_obs,           &
     &                   td2m_obs,t2m_obs,rh2m_obs,                     &
     &                   u10m_obs,v10m_obs,                             &
     &                   accprl_obs,accprc_obs,fis_obs,                 &

     &                   TX_obs,TM_obs,GU_obs,G6_obs,wx_obs,            &

     &                   t2m_up_max,t2m_up_min,                         &
     &                   w10m_up_max,w10m_up_min,                       &
     &                   prec_up_max,prec_up_min,                       &

     &                   modgeo,obsgeo,iexclude,                        &
     &                   n_s,height_s,lmrgp,                            &
     &                   scan_radius,search_radius,                     &
     &                   err_ind)
!
!     Interpolate model surface data to observations points
!     Data can be interpolated either bi-linear or by nearest gridpoint
!     min/max data within a search radius can be extracted using order=2
!
      use glkind, only: jpim,jprb
      use typez, only : geometry
      use interpol
      use griblist
      use konstants, only : gravit

      implicit none
!
!     Input and output parameters
!
      integer(kind=jpim) nx,ny,kobs,iexclude,n_s,                       &
     &        scan_radius,search_radius
      real(kind=jprb) pmsl(nx,ny),                                      &
     &      fis(nx,ny),                                                 &
     &      t2m(nx,ny),                                                 &
     &     td2m(nx,ny),                                                 &
     &      q2m(nx,ny),                                                 &
     &     rh2m(nx,ny),                                                 &
     &     u10m(nx,ny),                                                 &
     &     v10m(nx,ny),                                                 &
     &     w10m(nx,ny),                                                 &
     &   accprl(nx,ny),                                                 &
     &   accprc(nx,ny),                                                 &
     &     prec(nx,ny),                                                 &
     &      vis(nx,ny),                                                 &
     &   ntotal(nx,ny),                                                 &
     &   height_s(n_s),                                                 &
     &     tmin(nx,ny),                                                 &
     &     tmax(nx,ny),                                                 &
     &     gust(nx,ny),                                                 &
     &     gus6(nx,ny),                                                 &
     &     wmax(nx,ny)

      logical mask(nx,ny),lmrgp
      integer(kind=jpim) maxobs,nobs, ii,jj
      logical inside_obs(maxobs)
      real(kind=jprb) llat(maxobs),llon(maxobs)
      real(kind=jprb)  fis_obs(maxobs),                                 &
     &     pmsl_obs(maxobs),                                            &
     &      t2m_obs(maxobs),                                            &
     &     td2m_obs(maxobs),                                            &
     &      q2m_obs(maxobs),                                            &
     &     rh2m_obs(maxobs),                                            &
     &     u10m_obs(maxobs),                                            &
     &     v10m_obs(maxobs),                                            &
     &   accprl_obs(maxobs),                                            &
     &   accprc_obs(maxobs),                                            &
     &      vis_obs(maxobs),                                            &
     &   ntotal_obs(maxobs),                                            &

     &   t2m_up_max(maxobs),                                            &
     &   t2m_up_min(maxobs),                                            &
     &   w10m_up_max(maxobs),                                           &
     &   w10m_up_min(maxobs),                                           &
     &   prec_up_max(maxobs),                                           &
     &   prec_up_min(maxobs),                                           &

     &     TX_obs(maxobs),                                              &
     &     TM_obs(maxobs),                                              &
     &     GU_obs(maxobs),                                              &
     &     G6_obs(maxobs),                                              &
     &     wx_obs(maxobs)

      type(geometry) :: modgeo,obsgeo
      integer(kind=jpim) :: order
      real(kind=jprb) :: err_ind
!
!-------------------------------------------------------------------------------
!
      ! Set debug level for interpolation

      int_print = 0
!
      pmsl = log( pmsl )
      IF ( ALL(( accprl -err_ind ) > 1.e-6) .AND.                       &
     &     ALL(( accprc -err_ind ) > 1.e-6) ) THEN

        prec = accprl + accprc
      ELSE
        prec = err_ind
      ENDIF

      do ii = 1, nx
      do jj = 1, ny
         w10m(ii,jj) = sqrt((u10m(ii,jj)**2 + v10m(ii,jj)**2))
      end do
      end do
!
!     Horizontal interpolation to observation positions

      CALL clear_interpol
      CALL set_interpol_misval(err_ind)

      iex = iexclude

      is_a_field = .false.

      IF(ALLOCATED(gp_lat)) DEALLOCATE(gp_lat)
      IF(ALLOCATED(gp_lon)) DEALLOCATE(gp_lon)
      ALLOCATE(gp_lat(nobs),gp_lon(nobs))
      gp_lat = llat(1:nobs)
      gp_lon = llon(1:nobs)

      CALL setup_interpol(modgeo,obsgeo)

!     Setup interpolation for nearest gridpoint
      CALL setup_weights(0,obsgeo,modgeo,mask)

!     Setup bi linear interpolation
      CALL setup_weights(1,obsgeo,modgeo,mask)

!     Setup MIN/MAX scanning
      sr = search_radius
      ltrunk_search = .false.
      CALL setup_weights(-2,obsgeo,modgeo,mask)

!     MostRepresentativeGridPoint interpolation
      IF ( lmrgp )                                                      &
     &CALL find_mrgp(modgeo,obsgeo,scan_radius,                         &
     &               fis,height_s*gravit)

      ! Bilinear interpolation
      IF ( lmrgp ) THEN
         order = -1
      ELSE
         order = 1
      ENDIF

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,pmsl,                                &
     &     nobs,1,pmsl_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,t2m,                                 &
     &     nobs,1,t2m_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,td2m,                                &
     &     nobs,1,td2m_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,rh2m,                                &
     &     nobs,1,rh2m_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,q2m,                                 &
     &     nobs,1,q2m_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,u10m,                                &
     &     nobs,1,u10m_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,v10m,                                &
     &     nobs,1,v10m_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,tmin,                                &
     &     nobs,1,tm_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,tmax,                                &
     &     nobs,1,tx_obs(1:nobs))

      !
      ! Do nearest gridpoint interpolation for the
      ! following variables, except for now with lmrgp
      !

      IF ( lmrgp ) THEN
         order = -1
      ELSE
         order = 0
      ENDIF

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,accprl,                              &
     &     nobs,1,accprl_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,accprc,                              &
     &     nobs,1,accprc_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,ntotal,                              &
     &     nobs,1,ntotal_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,vis,                                 &
     &     nobs,1,vis_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,fis,                                 &
     &     nobs,1,fis_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,gust,                                &
     &     nobs,1,gu_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,gus6,                                &
     &     nobs,1,g6_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,wmax,                                &
     &     nobs,1,wx_obs(1:nobs))

!     MIN/MAX scanning

      search_type = 'MAX'
      CALL interpolate(-2,                                              &
     &     modgeo%nlon,modgeo%nlat,t2m,                                 &
     &     nobs,1,t2m_up_max(1:nobs))

      CALL interpolate(-2,                                              &
     &     modgeo%nlon,modgeo%nlat,w10m,                                &
     &     nobs,1,w10m_up_max(1:nobs))

      CALL interpolate(-2,                                              &
     &     modgeo%nlon,modgeo%nlat,prec,                                &
     &     nobs,1,prec_up_max(1:nobs))

      search_type = 'MIN'
      CALL interpolate(-2,                                              &
     &     modgeo%nlon,modgeo%nlat,t2m,                                 &
     &     nobs,1,t2m_up_min(1:nobs))

      CALL interpolate(-2,                                              &
     &     modgeo%nlon,modgeo%nlat,w10m,                                &
     &     nobs,1,w10m_up_min(1:nobs))

      CALL interpolate(-2,                                              &
     &     modgeo%nlon,modgeo%nlat,prec,                                &
     &     nobs,1,prec_up_min(1:nobs))

      inside_obs = .FALSE.
      inside_obs(1:nobs) = ( inside_0(:,1) .AND. inside_1(:,1) )
      do kobs=1,nobs
         if( inside_obs(kobs) ) pmsl_obs(kobs) = exp(pmsl_obs(kobs))
      end do
!
      pmsl = exp( pmsl )
!
      CALL clear_interpol
!
!-------------------------------------------------------------------------------
!
      return
      end
