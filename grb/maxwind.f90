SUBROUTINE maxwind(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate maximum wind speed and corresponding 
 ! height in all model columns
 !
 ! Esbjörn Olsson SMHI, jan 2016

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : soft_check_key,init_grib_api_key
 USE konstants,        ONLY : rair,gravit,zt,do_maxw
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk,toplev

 REAL(KIND=jprb) :: ws,max_speed

 REAL(KIND=jprb)    ::   t(geo%nlev,geo%nlon,geo%nlat),     &
                         u(geo%nlev,geo%nlon,geo%nlat),     &
                         v(geo%nlev,geo%nlon,geo%nlat)
 REAL(KIND=jprb), ALLOCATABLE, SAVE :: maxlev(:,:),umax(:,:),vmax(:,:)

 TYPE(grib_api_key)  :: key

 !
 ! ---------------------------------------------------------------------------
 !

 CALL init_grib_api_key(key)

 IF ( do_maxw ) THEN

    IF ( ALLOCATED(maxlev)) DEALLOCATE(maxlev,umax,vmax)
    ALLOCATE(maxlev(geo%nlon,geo%nlat), &
             umax(geo%nlon,geo%nlat), &
             vmax(geo%nlon,geo%nlat))

    toplev = 5

    key%levtype = 'hybrid'
    key%tri     = 0

    DO i = toplev,geo%nlev

       key%level = i

       key%shortname = 't'
       CALL soft_check_key(key,readkey,nreadkey)
       t(i,:,:) = allfld(:,:,key%pos)

       key%shortname = 'u'
       CALL soft_check_key(key,readkey,nreadkey)
       u(i,:,:) = allfld(:,:,key%pos)

       key%shortname = 'v'
       CALL soft_check_key(key,readkey,nreadkey)
       v(i,:,:) = allfld(:,:,key%pos)

    ENDDO

    maxlev(:,:) = rmisval
      umax(:,:) = rmisval
      vmax(:,:) = rmisval

!$omp parallel do private(jy,jx,jk,max_speed,ws)
    DO jy = 1,geo%nlat
       DO jx = 1,geo%nlon

          max_speed = 0._jprb
          DO jk = toplev,geo%nlev
          
             ws = SQRT(u(jk,jx,jy)*u(jk,jx,jy)+v(jk,jx,jy)*v(jk,jx,jy))

             IF(ws > max_speed)THEN
                max_speed = ws
                maxlev(jx,jy) = zt(jk,jx,jy)
                  umax(jx,jy) =  u(jk,jx,jy)
                  vmax(jx,jy) =  v(jk,jx,jy)
             ENDIF

          ENDDO

       ENDDO
    ENDDO
!$omp end parallel do

    do_maxw = .FALSE. 
 ENDIF

 SELECT CASE(readkey(par_ind)%shortname)

  CASE('lmxws')
    allfld(:,:,par_ind) = maxlev(:,:)
  CASE('maxucol')
    allfld(:,:,par_ind) = umax(:,:)
  CASE('maxvcol')
    allfld(:,:,par_ind) = vmax(:,:)
  CASE DEFAULT
    allfld(:,:,par_ind) = rmisval

 END SELECT

 RETURN

END SUBROUTINE maxwind
