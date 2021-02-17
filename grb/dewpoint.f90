SUBROUTINE dewpoint(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate 2m dewpoint
 ! 
 !
 ! Esbjorn Olsson SMHI 2015
 ! 

 USE glkind,         ONLY : jpim,jprb
 USE typez,          ONLY : geometry,grib_api_key
 USE grib_api_list,  ONLY : soft_check_key,init_grib_api_key
 USE konstants,      ONLY : rair,tzero

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: ix,jy

 REAL(KIND=jprb)    :: t2m(geo%nlon,geo%nlat),    &
                       q2m(geo%nlon,geo%nlat),    &
                        ps(geo%nlon,geo%nlat),    &
                      td2m(geo%nlon,geo%nlat)

 REAL(KIND=jprb) :: alfa,rvair,c1es,c3es,c4es
 
 TYPE(grib_api_key)  :: key

 
 ! ---------------------------------------------------------------------------

 !
 ! Copy 2m temp, spec hum and surface pressure
 !

 CALL init_grib_api_key(key)

 key%tri = 000

 key%shortname = 't'
 key%level = 002
 key%levtype = 'heightAboveGround'
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 t2m = allfld(:,:,key%pos)

 key%shortname = 'q'
 key%level = 002
 key%levtype = 'heightAboveGround'
 key%tri = 000  
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 q2m = allfld(:,:,key%pos)

 key%shortname = 'pres'
 key%level = 000
 key%levtype = 'heightAboveGround'
 key%tri = 000  
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 ps = allfld(:,:,key%pos)

 rvair = 461.51_jprb
 c1es  = 610.78_jprb
 c3es  = 17.269_jprb
 c4es  = 35.86_jprb  

 DO jy = 1,geo%nlat

    DO ix = 1,geo%nlon

       alfa = log(rvair*ps(ix,jy)*q2m(ix,jy)/c1es/(q2m(ix,jy)*(rvair-rair)+rair))

       td2m(ix,jy) = (c3es*tzero-c4es*alfa)/(c3es-alfa)
       td2m(ix,jy) = MIN(td2m(ix,jy),t2m(ix,jy))

    ENDDO

 ENDDO

 allfld(:,:,par_ind) = td2m(:,:)

 RETURN

END SUBROUTINE dewpoint
