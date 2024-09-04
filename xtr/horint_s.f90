      subroutine horint_s(nx,ny,np,mp,                                  &
     &                   ps,pmsl,ntotal,vis,dsn,wsn,q2m,td2m,           &
     &                   cb,lc,n75,patch,                               &
     &                   grad,dni,lwavr,swavr,                          &                 
     &                   nswrs,nlwrs,csnsw,csnlw,                         &
     &                   t2m,rh2m,u10m,v10m,accprt,                     &
     &                   fis,mask,                                      &

     &                   tmin,                                          &
     &                   tmax,                                          &
     &                   gust,                                          &
     &                   gus1,wmax,                                     &

     &                   maxobs,nobs,                                   &
     &                   llat,llon,                                     &
     &                   inside_obs,                                    &
     &                   pmsl_obs,pss_obs,ntotal_obs,vis_obs,           &
     &                   dsn_obs,wsn_obs,q2m_obs,                       &
     &                   cb_obs,lc_obs,n75_obs,patch_obs,               &
     &                   grad_obs,dni_obs,lwavr_obs,swavr_obs,          &       
     &                   nswrs_obs,nlwrs_obs,csnsw_obs,csnlw_obs,         &
     &                   td2m_obs,t2m_obs,rh2m_obs,                     &
     &                   u10m_obs,v10m_obs,                             &
     &                   accprt_obs,fis_obs,                            &

     &                   tx_obs,tm_obs,gu_obs,g6_obs,wx_obs,            &

     &                   t2m_up_max,t2m_up_min,                         &
     &                   w10m_up_max,w10m_up_min,                       &
     &                   prec_up_max,prec_up_min,                       &

     &                   modgeo,obsgeo,iexclude,                        &
     &                   height_s,lmrgp,                                &
     &                   scan_radius,search_radius,                     &
     &                   err_ind,lprintrad)
!
!     Interpolate model surface data to observations points
!     Data can be interpolated either bi-linear or by nearest gridpoint
!     min/max data within a search radius can be extracted using order=-2
!
      use glkind, only: jpim,jprb
      use typez, only : geometry
      use interpol, only : gp_lat,gp_lon,inside_0,inside_1,iex, &
                           int_print,is_a_field,ltrunk_search, &
                           search_type,sr, clear_interpol,find_mrgp, &
                           interpolate,set_interpol_misval, &
                           setup_interpol,setup_weights,demand_inside
      use konstants, only : gravit

      implicit none
!
!     Input and output parameters
!
      integer(kind=jpim) nx,ny,np,mp,kobs,iexclude,                     &
     &        scan_radius,search_radius,i,nobs
      real(kind=jprb) pmsl(nx,ny),                                      &
     &       ps(nx,ny),                                                 &
     &      fis(nx,ny),                                                 &
     &    patch(nx,ny,1:mp),                                            &
     &      t2m(nx,ny,0:mp),                                            &
     &     td2m(nx,ny,0:mp),                                            &
     &      q2m(nx,ny,0:mp),                                            &
     &     rh2m(nx,ny,0:mp),                                            &
     &     u10m(nx,ny,0:mp),                                            &
     &     v10m(nx,ny,0:mp),                                            &
     &     tmin(nx,ny,0:mp),                                            &
     &     tmax(nx,ny,0:mp),                                            &
     &     dsn(nx,ny,0:mp),                                             &
     &     w10m(nx,ny),                                                 &
     &   accprt(nx,ny),                                                 &
     &      vis(nx,ny),                                                 &
     &      wsn(nx,ny),                                                 &
     &       cb(nx,ny),                                                 &
     &       lc(nx,ny),                                                 &
     &      n75(nx,ny),                                                 &
     &   ntotal(nx,ny),                                                 &
     &     gust(nx,ny),                                                 &
     &     gus1(nx,ny),                                                 &
     &     wmax(nx,ny),                                                 &
     &     grad(nx,ny),                                                 &
     &     dni(nx,ny),                                                  &
     &    lwavr(nx,ny),                                                 &
     &     swavr(nx,ny),                                                &
     &     nswrs(nx,ny),                                                &
     &     nlwrs(nx,ny),                                                &
     &     csnsw(nx,ny),                                                 &
     &     csnlw(nx,ny),                                                 &
     &   height_s(nobs)

      logical mask(nx,ny),lmrgp
      integer(kind=jpim) maxobs,ii,jj
      logical inside_obs(maxobs)
      real(kind=jprb) llat(maxobs),llon(maxobs)
      real(kind=jprb)  fis_obs(maxobs),                                 &
     &     pmsl_obs(maxobs),                                            &
     &     pss_obs(maxobs),                                             &
     &     patch_obs(maxobs,1:mp),                                      &
     &      t2m_obs(maxobs,0:mp),                                       &
     &     td2m_obs(maxobs,0:mp),                                       &
     &      q2m_obs(maxobs,0:mp),                                       &
     &     rh2m_obs(maxobs,0:mp),                                       &
     &     u10m_obs(maxobs,0:mp),                                       &
     &     v10m_obs(maxobs,0:mp),                                       &
     &       tx_obs(maxobs,0:mp),                                       &
     &       tm_obs(maxobs,0:mp),                                       &
     &      dsn_obs(maxobs,0:mp),                                       &
     &   accprt_obs(maxobs),                                            &
     &      vis_obs(maxobs),                                            &
     &      wsn_obs(maxobs),                                            &
     &       cb_obs(maxobs),                                            &
     &       lc_obs(maxobs),                                            &
     &      n75_obs(maxobs),                                            &
     &     grad_obs(maxobs),                                            &
     &     dni_obs(maxobs),                                             &
     &    lwavr_obs(maxobs),                                            &
     &    swavr_obs(maxobs),                                            &
     &    nswrs_obs(maxobs),                                            &
     &    nlwrs_obs(maxobs),                                            &
     &    csnsw_obs(maxobs),                                             &
     &    csnlw_obs(maxobs),                                             &
     &   ntotal_obs(maxobs),                                            &

     &   t2m_up_max(maxobs),                                            &
     &   t2m_up_min(maxobs),                                            &
     &   w10m_up_max(maxobs),                                           &
     &   w10m_up_min(maxobs),                                           &
     &   prec_up_max(maxobs),                                           &
     &   prec_up_min(maxobs),                                           &

     &     gu_obs(maxobs),                                              &
     &     g6_obs(maxobs),                                              &
     &     wx_obs(maxobs)

      type(geometry) :: modgeo,obsgeo
      integer(kind=jpim) :: order
      real(kind=jprb) :: err_ind,lnp(nx,ny), &
                         ps_obs(nobs)
      logical :: treat_pmsl,treat_pss,mask2(nx,ny)

      LOGICAL :: lprintrad
!
!-------------------------------------------------------------------------------
!
      ! Set debug level for interpolation

      int_print = 0
!
      treat_pmsl = ALL( pmsl > 0._jprb )
      treat_pss  = ALL( ps > 0._jprb )
!
      do ii = 1, nx
      do jj = 1, ny
         w10m(ii,jj) = sqrt((u10m(ii,jj,0)**2 + v10m(ii,jj,0)**2))
      end do
      end do
!
!     Horizontal interpolation to observation positions

      CALL clear_interpol
      CALL set_interpol_misval(err_ind)

      iex = iexclude

      is_a_field    = .false.
      demand_inside = .false.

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

      if ( search_radius > 0 ) then
       ! Setup MIN/MAX scanning
       sr = search_radius
       ltrunk_search = .false.
       CALL setup_weights(-2,obsgeo,modgeo,mask)
      endif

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

      if ( treat_pmsl ) then
        lnp = log( pmsl )
        CALL interpolate(order,                                         &
     &     modgeo%nlon,modgeo%nlat,lnp,                                 &
     &     nobs,1,pmsl_obs(1:nobs))
      endif
      if ( treat_pss ) then
        lnp = log( ps )
        CALL interpolate(order,                                         &
     &     modgeo%nlon,modgeo%nlat,lnp,                                 &
     &     nobs,1,pss_obs(1:nobs))
      endif

      DO i=0,np

       ! Modify mask to exclude points with no
       ! information for this patch
       WHERE(ABS( t2m(:,:,i) - err_ind ) > 1.e-6) 
         mask2 = .TRUE.
       ELSEWHERE
         mask2 = .FALSE.
       ENDWHERE
       mask2 = (mask2 .AND. mask )
       
       CALL setup_weights(1,obsgeo,modgeo,mask2)


      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,t2m(:,:,i),                          &
     &     nobs,1,t2m_obs(1:nobs,i))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,td2m(:,:,i),                         &
     &     nobs,1,td2m_obs(1:nobs,i))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,rh2m(:,:,i),                         &
     &     nobs,1,rh2m_obs(1:nobs,i))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,q2m(:,:,i),                          &
     &     nobs,1,q2m_obs(1:nobs,i))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,u10m(:,:,i),                         &
     &     nobs,1,u10m_obs(1:nobs,i))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,v10m(:,:,i),                         &
     &     nobs,1,v10m_obs(1:nobs,i))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,tmin(:,:,i),                         &
     &     nobs,1,tm_obs(1:nobs,i))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,tmax(:,:,i),                         &
     &     nobs,1,tx_obs(1:nobs,i))

      ENDDO

      ! Snow has a separate missing value mask
      DO i=0,np

       WHERE(ABS( dsn(:,:,i) - err_ind ) > 1.e-6) 
         mask2 = .TRUE.
       ELSEWHERE
         mask2 = .FALSE.
       ENDWHERE
       mask2 = (mask2 .AND. mask )
       
       CALL setup_weights(1,obsgeo,modgeo,mask2)


       CALL interpolate(order,                                          &
     &      modgeo%nlon,modgeo%nlat,dsn(:,:,i),                         &
     &      nobs,1,dsn_obs(1:nobs,i))

      ENDDO


      ! Restore gridpoint average weights to get a correct inside_1
      ! array
      CALL setup_weights(1,obsgeo,modgeo,mask)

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
     &     modgeo%nlon,modgeo%nlat,accprt,                              &
     &     nobs,1,accprt_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,ntotal,                              &
     &     nobs,1,ntotal_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,cb,                                  &
     &     nobs,1,cb_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,lc,                                  &
     &     nobs,1,lc_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,n75,                                 &
     &     nobs,1,n75_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,vis,                                 &
     &     nobs,1,vis_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,wsn,                                 &
     &     nobs,1,wsn_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,fis,                                 &
     &     nobs,1,fis_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,gust,                                &
     &     nobs,1,gu_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,gus1,                                &
     &     nobs,1,g6_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,wmax,                                &
     &     nobs,1,wx_obs(1:nobs))

      if ( lprintrad ) then !Only if radiation parameters are needed
      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,grad,                                &
     &     nobs,1,grad_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,dni,                                 &
     &     nobs,1,dni_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,lwavr,                               &
     &     nobs,1,lwavr_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,swavr,                               &
     &     nobs,1,swavr_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,nswrs,                               &
     &     nobs,1,nswrs_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,nlwrs,                               &
     &     nobs,1,nlwrs_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,csnsw,                                &
     &     nobs,1,csnsw_obs(1:nobs))

      CALL interpolate(order,                                           &
     &     modgeo%nlon,modgeo%nlat,csnlw,                                &
     &     nobs,1,csnlw_obs(1:nobs))
      endif

!     MIN/MAX scanning

      IF ( search_radius > 0 ) THEN

       search_type = 'MAX'
       CALL interpolate(-2,                                             &
     &     modgeo%nlon,modgeo%nlat,t2m(:,:,0),                          &
     &     nobs,1,t2m_up_max(1:nobs))

       CALL interpolate(-2,                                             &
     &     modgeo%nlon,modgeo%nlat,w10m,                                &
     &     nobs,1,w10m_up_max(1:nobs))

       CALL interpolate(-2,                                             &
     &     modgeo%nlon,modgeo%nlat,accprt,                              &
     &     nobs,1,prec_up_max(1:nobs))

       search_type = 'MIN'
       CALL interpolate(-2,                                             &
     &     modgeo%nlon,modgeo%nlat,t2m,                                 &
     &     nobs,1,t2m_up_min(1:nobs))

       CALL interpolate(-2,                                             &
     &     modgeo%nlon,modgeo%nlat,w10m,                                &
     &     nobs,1,w10m_up_min(1:nobs))

       CALL interpolate(-2,                                             &
     &     modgeo%nlon,modgeo%nlat,accprt,                              &
     &     nobs,1,prec_up_min(1:nobs))

      ENDIF

      inside_obs = .FALSE.
      inside_obs(1:nobs) = ( inside_0(:,1) .AND. inside_1(:,1) )
      if ( treat_pmsl ) then
        do kobs=1,nobs
         if( inside_obs(kobs) ) pmsl_obs(kobs) = exp(pmsl_obs(kobs))
        end do
      endif
!
      if ( treat_pss ) then
        do kobs=1,nobs
         if( inside_obs(kobs) ) then
           ps_obs(kobs) = exp(pss_obs(kobs))
         endif
        end do
        pss_obs(1:nobs) = ps_obs(1:nobs)
      endif

      DO i=1,np

        ! Modify mask to exclude points with no
        ! information for this patch
        WHERE(ABS( patch(:,:,i) - err_ind ) > 1.e-6) 
         mask2 = .TRUE.
        ELSEWHERE
         mask2 = .FALSE.
        ENDWHERE
        mask2 = (mask2 .AND. mask )
       
        CALL setup_weights(1,obsgeo,modgeo,mask2)

       CALL interpolate(order,                                          &
     &      modgeo%nlon,modgeo%nlat,patch(:,:,i),                       &
     &      nobs,1,patch_obs(1:nobs,i))

      ENDDO


      CALL clear_interpol
!
!-------------------------------------------------------------------------------
!
      return
      end subroutine horint_s
