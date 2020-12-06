SUBROUTINE boundary_layer_height(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate boundary layer height as level where TKE <0.01 for first time
 !
 ! Sander Tijm, KNMI, March 2012

 USE glkind,         ONLY : jpim,jprb
 USE typez,          ONLY : geometry,grib_api_key
 USE grib_api_list,  ONLY : soft_check_key,init_grib_api_key
 USE konstants,      ONLY : zz

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb)    :: tke(geo%nlon,geo%nlat,geo%nlev),     &
                         t(geo%nlon,geo%nlat,geo%nlev)

 REAL(KIND=jprb), POINTER :: pbl(:,:) => NULL()

 TYPE(grib_api_key)  :: key

 
 ! ---------------------------------------------------------------------------
 !

 pbl => allfld(:,:,par_ind)

 CALL init_grib_api_key(key)

 key%levtype = 'hybrid'
 key%tri     = 0

 DO i=1,geo%nlev

    key%level = i

    key%shortname = 'tke'
    CALL soft_check_key(key,readkey,nreadkey)
    tke(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 't'
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)

 ENDDO

 do jy = 1,geo%nlat

    do jx = 1,geo%nlon

       pbl(jx,jy) = -9._jprb

       jk = geo%nlev

       do while(pbl(jx,jy) .lt. 0._jprb .and. jk .ge. 1)
          tke(jx,jy,jk) = max(tke(jx,jy,jk),0._jprb)
          if(tke(jx,jy,jk) .lt. 0.01_jprb) pbl(jx,jy) = zz(jx,jy,jk)
          jk = jk - 1
       enddo

    enddo

 enddo

 NULLIFY(pbl)

 RETURN

END SUBROUTINE boundary_layer_height
