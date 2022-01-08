SUBROUTINE hti(par_ind,nreadkey,readkey,geo,allfld)

 ! Calculate HTI (Helicopter Triggered lightning Index)
 !
 ! Original: HTI-scheme by Morten Køltzow (Met Norway)
 ! gl-implementation: Kasper Hintz, DMI, 2020
 !

 USE glkind,         ONLY : jpim,jprb
 USE typez,          ONLY : geometry,grib_api_key
 USE grib_api_list,  ONLY : soft_check_key,init_grib_api_key
 USE konstants,      ONLY : gravit,rair,tzero,zz

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: ix, jy, i, ngrd, jjy, iix, &
                       ixmax, ixmin, jymax, jymin

 REAL(KIND=jprb)    :: cmax, cmin, pmax, pmin,  &
                       wmax, wmin,maxz,minz

 ! Local 2D
 REAL(KIND=jprb)    :: t_intp(geo%nlon,geo%nlat),         &
                       w_intp(geo%nlon,geo%nlat)

 REAL(KIND=jprb), POINTER :: htli(:,:) => NULL(), &
                              fis(:,:) => NULL(), &
                             cloudcover(:,:) => NULL()

 REAL(KIND=jprb)    :: insr(geo%nlon,geo%nlat),              &
                       inss(geo%nlon,geo%nlat),              &
                       insg(geo%nlon,geo%nlat),              &
                       instot(geo%nlon,geo%nlat),            &
                       tindex(geo%nlon,geo%nlat),            &
                       cindex(geo%nlon,geo%nlat),            &
                       pindex(geo%nlon,geo%nlat),            &
                       windex(geo%nlon,geo%nlat)

 ! Local 3D
 REAL(KIND=jprb)    :: w(geo%nlon,geo%nlat,geo%nlev),          &
                       t(geo%nlon,geo%nlat,geo%nlev),          &
                       zw(geo%nlon,geo%nlat,geo%nlev)

 ! Local Parameters
 REAL(KIND=jprb), PARAMETER :: sp = 0.75_jprb,             & ! scaling parameter for precipitation index
                               sw = 0.75_jprb,             & ! scaling parameter for vertical velocity index
                               zhti = 700.0_jprb,          & ! unit: m, flying height of helicopter
                               nhood = 18.0_jprb,          & ! unit: km, length of square side of neighbourhood
                               maxtopo = 750._jprb*gravit, & ! upper topography limit
                               mintopo = 10.0_jprb*gravit    ! lower topography limit

 TYPE(grib_api_key) :: key

! ------------------------------------------------------------------------

 write(*,*)'in to hti, shortname= ',readkey(par_ind)%shortname

 htli => allfld(:,:,par_ind)

 CALL init_grib_api_key(key)

 ! Compute vertical velocities
 CALL vert_vel(nreadkey,readkey,geo,allfld,w)

 key%levtype   = 'hybrid'
 key%tri       = 0
 key%shortname = 't'

 DO i = 1,geo%nlev
    key%level = i
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)
 ENDDO

 ! Use pre calculated zz instead of zk
 !key%levtype = 'hybrid'
 !DO i = 1,geo%nlev
 !   zk(:,:,i) = rair/gravit * ( 0.5 * (t(:,:,geo%nlev) + t(:,:,i)) ) * log(ps(:,:)/pfull(:,:,i))
 !   WRITE(6,*)i,'MAXVAL(zk,zz):',MAXVAL(zk(:,:,i)),MAXVAL(zz(:,:,i))
 !ENDDO

 zw = ((zz - zhti)+epsilon(zhti))**(-2)

 DO i = 1,geo%nlev
    zw(:,:,i) = zw(:,:,i) / sum(zw, dim=3)
 ENDDO

 t_intp(:,:) = sum(zw*t, dim=3) / sum(zw, dim=3) - tzero
 w_intp(:,:) = sum(zw*w, dim=3) / sum(zw, dim=3)


 key%shortname = 'tcc'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 cloudcover => allfld(:,:,key%pos)

 key%shortname = 'z'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 fis => allfld(:,:,key%pos)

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
 insr = 3600._jprb*MAX(insr,0._jprb)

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

 ngrd = INT(nhood / (geo%dlat * 0.001_jprb))

!$omp parallel do private(jy,ix,ixmax,ixmin,jymax,jymin) &
!$omp& private(cmax,cmin,pmax,pmin,wmax,wmin,maxz,minz,jjy,iix)
 DO jy = 1,geo%nlat
    DO ix = 1,geo%nlon

       IF( (t_intp(ix,jy) > -6._jprb) .AND. (t_intp(ix,jy) < -1._jprb) )THEN
          tindex(ix,jy) = 1.0_jprb
       ELSE IF( (t_intp(ix,jy) >= -1._jprb) .AND. (t_intp(ix,jy) < 0._jprb ) )THEN
          tindex(ix,jy) = 0.0_jprb - t_intp(ix,jy)
       ELSE IF( (t_intp(ix,jy) > -7._jprb) .AND. (t_intp(ix,jy) <= -6._jprb) )THEN
          tindex(ix,jy) = ABS(-7.0_jprb - t_intp(ix,jy))
       ELSE
          tindex(ix,jy) = 0.0_jprb
       ENDIF

       ! Neighbourhood calculations
       ixmax = MIN(geo%nlon,ix+ngrd)
       ixmin = MAX(1,ix-ngrd)

       jymax = MIN(geo%nlat,jy+ngrd)
       jymin = MAX(1,jy-ngrd)

       cmax = 0.0_jprb
       cmin = 1.0_jprb
       pmax = 0.0_jprb
       pmin = 1.0_jprb
       wmax = 0.0_jprb
       wmin = 1.0_jprb

       maxz = -HUGE(1.0_jprb)
       minz =  HUGE(1.0_jprb)

       DO jjy = jymin,jymax
          DO iix = ixmin,ixmax

            IF( maxz < fis(iix,jjy) )THEN
                maxz = fis(iix,jjy)
            ENDIF
            IF( minz > fis(iix,jjy) )THEN
                minz = fis(iix,jjy)
            ENDIF

            IF( cmin > cloudcover(iix,jjy) )THEN
                cmin = cloudcover(iix,jjy)
            ENDIF

            IF( cmax < cloudcover(iix,jjy) )THEN
                cmax = cloudcover(iix,jjy)
            ENDIF
            IF( cmin > cloudcover(iix,jjy) )THEN
                cmin = cloudcover(iix,jjy)
            ENDIF

            pmin = MIN(1.0_jprb, instot(iix,jjy)/sp)
            IF( pmax < pmin )THEN
                pmax = pmin
            ENDIF

            wmin = MIN(1.0_jprb, w_intp(iix,jjy)/sw)
            IF( wmax < wmin )THEN
                wmax = wmin
            ENDIF

          ENDDO
       ENDDO

       cindex(ix,jy) = cmax - cmin
       pindex(ix,jy) = pmax
       windex(ix,jy) = wmax

       ! Remove points with high topography or without any sea
       IF ( maxz > maxtopo .OR. minz > mintopo ) THEN
         htli(ix,jy) = 0.0_jprb
       ELSE
         htli(ix,jy) = 0.25_jprb * (tindex(ix,jy) + windex(ix,jy) + &
                                    cindex(ix,jy) + pindex(ix,jy))
       ENDIF

    ENDDO
 ENDDO
!$omp end parallel do

 NULLIFY(htli,fis,cloudcover)

 RETURN

END SUBROUTINE hti

