SUBROUTINE get_column_integral(gid,shortname,nreadkey,readkey,geo,allfld,col)

 ! 
 ! Calculate column integral values of any hydrometeor.
 ! The result is given out as parameter col
 ! Adopted from column_integral.F90
 !
 ! shortname is the variable code for hydrometeor (given by user)
 !
 ! Sami Niemela, FMI, 2012

 USE glkind, ONLY: jpim,jprb
 USE typez, ONLY : geometry,grib_api_key
 USE grib_api_list, ONLY : glist,soft_check_key,init_grib_api_key
 USE konstants, ONLY : gravit

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey,gid
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(IN) :: allfld(geo%nlon,geo%nlat,nreadkey)
 REAL(KIND=jprb),    INTENT(OUT):: col(geo%nlon,geo%nlat)
 CHARACTER(LEN=*) :: shortname

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb) :: dafull, dbfull

 REAL(KIND=jprb)    ::  ps(geo%nlon,geo%nlat),              &
                     param(geo%nlev,geo%nlon,geo%nlat),     &
                        dp(geo%nlev,geo%nlon,geo%nlat)

 TYPE(grib_api_key)  :: key

 ! ---------------------------------------------------------------------------

 !
 ! Get model level hyrometeor
 !

 CALL init_grib_api_key(key)

 key%shortname = shortname
 key%levtype = 'hybrid'
 key%tri     = 0

 DO i=1,geo%nlev

    key%level     = i

    CALL soft_check_key(key,readkey,nreadkey)
    param(i,:,:) = allfld(:,:,key%pos)

 ENDDO

 !
 ! Copy surface pressure
 !

 key%shortname = 'pres'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0
  
 CALL soft_check_key(key,readkey,nreadkey)
 ps = allfld(:,:,key%pos)

 do jk = 1,geo%nlev
    dafull = (glist(gid)%ahalf(jk+1) - glist(gid)%ahalf(jk))
    dbfull = (glist(gid)%bhalf(jk+1) - glist(gid)%bhalf(jk))
    dp(jk,:,:) = (dafull+dbfull*ps(:,:))/gravit
 enddo

 col(:,:)=0._jprb
 
 do jy = 1,geo%nlat

    do jx = 1,geo%nlon

       do jk = 1,geo%nlev
          col(jx,jy) = col(jx,jy)+max(param(jk,jx,jy)*dp(jk,jx,jy),0._jprb)
       enddo

    enddo

 enddo

 RETURN

END SUBROUTINE get_column_integral
