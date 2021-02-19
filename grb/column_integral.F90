SUBROUTINE column_integral(gid,par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate column integral values of any hydrometeor,
 ! level 0 is total column
 ! level 459 is column for temperatures below -5 C (especially for
 ! graupel, where you want to exclude the graupel formed by melting of snow)
 !
 ! Sander Tijm, KNMI, March 2012

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : glist,soft_check_key,init_grib_api_key
 USE konstants,        ONLY : gravit

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: gid,par_ind,nreadkey
 TYPE(grib_api_key),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb) :: dafull, dbfull

 REAL(KIND=jprb)    ::  ps(geo%nlon,geo%nlat),              &
                     param(geo%nlev,geo%nlon,geo%nlat),     &
                         t(geo%nlev,geo%nlon,geo%nlat),     &
                        dp(geo%nlev,geo%nlon,geo%nlat)

 REAL(KIND=jprb), POINTER ::  col(:,:)

 CHARACTER(LEN=30) :: shortname
 TYPE(grib_api_key)  :: key
 
 !
 ! ---------------------------------------------------------------------------
 !
 SELECT CASE(readkey(par_ind)%shortname)
  CASE('cwat_vint','ciwc_vint','rain_vint','grpl_vint','snow_vint')
    shortname = readkey(par_ind)%shortname(1:4)//'_cond'
  CASE DEFAULT
    shortname = readkey(par_ind)%shortname
 END SELECT

 col => allfld(:,:,par_ind)

 CALL init_grib_api_key(key)
 key%levtype = 'hybrid'
 key%tri     = 0

 DO i=1,geo%nlev

    key%level = i

    key%shortname = shortname
    CALL soft_check_key(key,readkey,nreadkey)
    param(i,:,:) = allfld(:,:,key%pos)

    key%shortname = 't'
    CALL soft_check_key(key,readkey,nreadkey)
    t(i,:,:) = allfld(:,:,key%pos)

 ENDDO

 !
 ! Copy surface pressure
 !

 key%shortname = 'pres'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
  
 CALL soft_check_key(key,readkey,nreadkey)
 ps = allfld(:,:,key%pos)

 do jk = 1,geo%nlev
    dafull = (glist(gid)%ahalf(jk+1) - glist(gid)%ahalf(jk))
    dbfull = (glist(gid)%bhalf(jk+1) - glist(gid)%bhalf(jk))
    dp(jk,:,:) = (dafull+dbfull*ps(:,:))/gravit
 enddo
 
 do jy = 1,geo%nlat

    do jx = 1,geo%nlon

       col(jx,jy)=0._jprb

       if (readkey(par_ind)%level==0) then

          do jk = 1,geo%nlev
             col(jx,jy) = col(jx,jy)+max(param(jk,jx,jy)*dp(jk,jx,jy),0._jprb)
          enddo

       endif

       if (readkey(par_ind)%level==459) then

          do jk = 1,geo%nlev

             if (t(jk,jx,jy).le.268.15) then
                   col(jx,jy) = col(jx,jy)+max(param(jk,jx,jy)*dp(jk,jx,jy),0._jprb)
             endif

          enddo

       endif

    enddo

 enddo

 NULLIFY(col)

 RETURN

END SUBROUTINE column_integral

