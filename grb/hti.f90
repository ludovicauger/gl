SUBROUTINE hti(gid,par_ind,nreadkey,readkey,geo,allfld)

 ! Calculate HTI (Helicopter Triggered lightning Index)
 ! 
 ! Original: HTI-scheme by Morten Køltzow (Met Norway)
 ! gl-implementation: Kasper Hintz, DMI, 2020
 ! 

 USE glkind,         ONLY : jpim,jprb
 USE typez,          ONLY : geometry,grib_api_key
 USE grib_api_list,  ONLY : glist,soft_check_key,init_grib_api_key
 USE konstants,      ONLY : gravit,rair

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey,gid
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: ix, jy, jk, i, nij, ngrd, jjy, iix, &
                       ixmax, ixmin, jymax, jymin

 REAL(KIND=jprb)    :: cmax, cmin, pmax, pmin, afull, bfull,   &
                       wmax, wmin

 ! Local 2D
 REAL(KIND=jprb)    :: t_intp(geo%nlon,geo%nlat),         &
                       w_intp(geo%nlon,geo%nlat),         &
                       cloudcover(geo%nlon,geo%nlat),     &
                       precip(geo%nlon,geo%nlat),         &
                       htli(geo%nlon,geo%nlat),           &
                       ps(geo%nlon,geo%nlat),             &
                       pf(geo%nlon,geo%nlat)

 REAL(KIND=jprb)    :: insr(geo%nlon,geo%nlat),              &
                       inss(geo%nlon,geo%nlat),              &
                       insg(geo%nlon,geo%nlat),              &
                       instot(geo%nlon,geo%nlat),            &
                       tindex(geo%nlon,geo%nlat),            &
                       cindex(geo%nlon,geo%nlat),            &
                       pindex(geo%nlon,geo%nlat),            &
                       windex(geo%nlon,geo%nlat)

 ! Local 3D
 REAL(KIND=jprb)    :: w(geo%nlev,geo%nlon,geo%nlat),          &
                       t(geo%nlev,geo%nlon,geo%nlat),          &
                       zk(geo%nlev,geo%nlon,geo%nlat),         &
                       zw(geo%nlev,geo%nlon,geo%nlat)

 ! Local Parameters
 REAL(KIND=jprb), PARAMETER :: sp = 0.75,             & ! scaling parameter for precipitation index
                               sw = 0.75,             & ! scaling parameter for vertical velocity index
                               zhti = 700.0,          & ! unit: m, flying height of helicopter
                               nhood = 18.0             ! unit: km, length of square side of neighbourhood

 TYPE(grib_api_key) :: key

! ------------------------------------------------------------------------

 write(*,*)'in to hti, shortname= ',readkey(par_ind)%shortname

 CALL init_grib_api_key(key)

 ! Compute vertical velocities
 CALL vert_vel(gid,nreadkey,readkey,geo,allfld,w)

 key%levtype = 'hybrid'
 key%tri     = 0
 key%shortname = 't'

 DO i = 1,geo%nlev
    key%level = i
    CALL soft_check_key(key,readkey,nreadkey)
    t(i,:,:) = allfld(:,:,key%pos)
 ENDDO

 key%levtype = 'heightAboveGround'
 key%level = 0
 key%shortname = 'pres'
 CALL soft_check_key(key,readkey,nreadkey)
 ps(:,:) = allfld(:,:,key%pos)


 key%levtype = 'hybrid'
 DO i = 1,geo%nlev
 
    key%level = i
    afull = 0.5_jprb*(glist(gid)%ahalf(i) + glist(gid)%ahalf(i+1))
    bfull = 0.5_jprb*(glist(gid)%bhalf(i) + glist(gid)%bhalf(i+1))
    
    pf(:,:) = afull + bfull*ps(:,:) 

    zk(i,:,:) = rair/gravit * ( 0.5 * (t(geo%nlev,:,:) + t(i,:,:)) ) * log(ps(:,:)/pf(:,:))

 ENDDO

 zw = ((zk - zhti)+epsilon(zhti))**(-2)

 DO i = 1,geo%nlev
    zw(i,:,:) = zw(i,:,:) / sum(zw, dim=1)
 ENDDO

 t_intp(:,:) = sum(zw*t, dim=1) / sum(zw, dim=1) - 273.15
 w_intp(:,:) = sum(zw*w, dim=1) / sum(zw, dim=1)


 key%shortname = 'tcc'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0
 CALL soft_check_key(key,readkey,nreadkey)
 cloudcover = allfld(:,:,key%pos)


 instot(:,:) = 0._jprb
 insr(:,:)   = 0._jprb
 inss(:,:)   = 0._jprb
 insg(:,:)   = 0._jprb

 key%shortname = 'rain'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 insr = allfld(:,:,key%pos)
 insr = 3600._jprb*max(insr,0._jprb)

 key%shortname = 'snow'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 inss = allfld(:,:,key%pos)
 inss = 3600._jprb*MAX(inss,0._jprb)

 key%shortname = 'grpl'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 insg = allfld(:,:,key%pos)
 insg = 3600._jprb*MAX(insg,0._jprb)

 instot = insr + inss + insg

 ngrd = INT(nhood / (geo%dlat * 0.001))

 DO jy = 1,geo%nlat
    DO ix = 1,geo%nlon

       IF( (t_intp(ix,jy) > -6.) .AND. (t_intp(ix,jy) < -1.) )THEN
          tindex(ix,jy) = 1.0
       ELSE IF( (t_intp(ix,jy) >= -1.) .AND. (t_intp(ix,jy) < 0. ) )THEN
          tindex(ix,jy) = 0.0 - t_intp(ix,jy)
       ELSE IF( (t_intp(ix,jy) > -7.) .AND. (t_intp(ix,jy) <= -6.) )THEN
          tindex(ix,jy) = ABS(-7.0 - t_intp(ix,jy))
       ELSE
          tindex(ix,jy) = 0.0
       ENDIF

       ! Neighbourhood calculations     
       ixmax = MIN(geo%nlon,ix+ngrd)
       ixmin = MAX(1,ix-ngrd)

       jymax = MIN(geo%nlat,jy+ngrd)
       jymin = MAX(1,jy-ngrd)

       cmax = 0.0
       cmin = 1.0
       pmax = 0.0
       pmin = 1.0
       wmax = 0.0
       wmin = 1.0

       DO jjy = jymin,jymax
          DO iix = ixmin,ixmax
            
            IF( cmax < cloudcover(iix,jjy) )THEN
               cmax = cloudcover(iix,jjy)
            ENDIF
            IF( cmin > cloudcover(iix,jjy) )THEN
               cmin = cloudcover(iix,jjy)
            ENDIF

            pmin = MIN(1.0, instot(iix,jjy)/sp)
            IF( pmax < pmin )THEN
               pmax = pmin
            ENDIF

            wmin = MIN(1.0, w_intp(iix,jjy)/sw)
            IF( wmax < wmin )THEN
               wmax = wmin
            ENDIF

          ENDDO
       ENDDO

       cindex(ix,jy) = cmax - cmin
       pindex(ix,jy) = pmax
       windex(ix,jy) = wmax

       htli(ix,jy) = 0.25 * (tindex(ix,jy) + windex(ix,jy) + cindex(ix,jy) + pindex(ix,jy)) 

    ENDDO
 ENDDO

 allfld(:,:,par_ind) = htli(:,:)

 RETURN

END SUBROUTINE hti

