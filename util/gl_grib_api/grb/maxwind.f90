SUBROUTINE maxwind(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate maximum wind speed and corresponding 
 ! height in all model columns
 !
 ! Esbjörn Olsson SMHI, jan 2016

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : soft_check_key,init_grib_api_key
 USE konstants,        ONLY : rair,gravit,tlapse,refpres, &
                              p=> pfull
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk,toplev

 REAL(KIND=jprb) :: ws, tstandard

 REAL(KIND=jprb)    :: &
                         t(geo%nlon,geo%nlat,geo%nlev),     &
                         u(geo%nlon,geo%nlat,geo%nlev),     &
                         v(geo%nlon,geo%nlat,geo%nlev),     &
                 max_speed(geo%nlon,geo%nlat)
 REAL(KIND=jprb) :: maxlev(geo%nlon,geo%nlat)

 TYPE(grib_api_key)  :: key

 !
 ! ---------------------------------------------------------------------------
 !

 CALL init_grib_api_key(key)

 IF(readkey(par_ind)%shortname == 'lmxws')THEN

    tstandard = 288.15_jprb
    toplev = 5

    key%levtype = 'hybrid'
    key%tri     = 0

    DO i = toplev,geo%nlev

       key%level = i

       key%shortname = 't'
       CALL soft_check_key(key,readkey,nreadkey)
       t(:,:,i) = allfld(:,:,key%pos)

       key%shortname = 'u'
       CALL soft_check_key(key,readkey,nreadkey)
       u(:,:,i) = allfld(:,:,key%pos)

       key%shortname = 'v'
       CALL soft_check_key(key,readkey,nreadkey)
       v(:,:,i) = allfld(:,:,key%pos)

    ENDDO

    maxlev(:,:) = -9._jprb
    max_speed(:,:) = 0._jprb

    DO jy = 1,geo%nlat
    
       DO jx = 1,geo%nlon

          DO jk = toplev,geo%nlev
          
             ws = SQRT(u(jx,jy,jk)*u(jx,jy,jk)+v(jx,jy,jk)*v(jx,jy,jk))

             IF(ws > max_speed(jx,jy))THEN
                max_speed(jx,jy) = ws
                maxlev(jx,jy) = p(jx,jy,jk)
                u(jx,jy,1) = u(jx,jy,jk)
                v(jx,jy,1) = v(jx,jy,jk)
             ENDIF

          ENDDO

          IF(maxlev(jx,jy) < 23400._jprb)THEN
             maxlev(jx,jy) = 10769._jprb+6381.6_jprb*log(23452._jprb/maxlev(jx,jy))
          ELSE 
             maxlev(jx,jy) = (tstandard/tlapse)*(1.-(maxlev(jx,jy)/refpres)**((rair*tlapse)/gravit))
          ENDIF

       ENDDO

    ENDDO

    WHERE ( ABS( maxlev(:,:) + 9._jprb ) < 1.e-6_jprb ) maxlev(:,:) = rmisval
 
    key%levtype = 'entireAtmosphere'
    key%level   = 0
    key%tri     = 0

    key%shortname = 'lmxws'
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos /= -1 ) &
    allfld(:,:,key%pos) = maxlev(:,:)

    key%shortname = 'maxucol'
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos /= -1 ) &
    allfld(:,:,key%pos) = u(:,:,1)

    key%shortname = 'maxvcol'
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos /= -1 ) &
    allfld(:,:,key%pos) = v(:,:,1)

 ENDIF

 RETURN

END SUBROUTINE maxwind
