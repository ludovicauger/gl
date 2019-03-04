SUBROUTINE prep_cloud_base_top(par_ind,nreadkey,readkey,geo,allfld)

 USE glkind,        ONLY : jpim,jprb
 USE typez,         ONLY : geometry,grib_api_key
 USE grib_api_list, ONLY : soft_check_key,init_grib_api_key

 IMPLICIT NONE

 INTEGER(KIND=jpim),         INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key),         INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),             INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET, INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 INTEGER(KIND=jpim) :: i

 REAL(KIND=jprb)    :: cov(geo%nlon,geo%nlat,geo%nlev)

 TYPE(grib_api_key)  :: key

 ! ---------------------------------------------------------------------------

 CALL init_grib_api_key(key)

 key%levtype = 'hybrid'
 key%tri     = 0

 DO i=1,geo%nlev

    key%level = i

    key%shortname = 'tcc'
    CALL soft_check_key(key,readkey,nreadkey)
    cov(:,:,i) = allfld(:,:,key%pos)

 ENDDO

 CALL cloud_base_top(geo,cov, &
                     readkey(par_ind)%shortname, &
                     readkey(par_ind)%level, &
                   & allfld(:,:,par_ind))

END SUBROUTINE prep_cloud_base_top
SUBROUTINE cloud_base_top(geo,cov,shortname,level,fld)

 ! 
 ! Calculate base and top of significant (>4/8) clouds
 ! a mask of gridpoints with amount > 4/8 is also created
 !
 ! Esbjörn Olsson, SMHI, feb 2010

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE namelist_control, ONLY : rmisval
 USE konstants,        ONLY : zz

 IMPLICIT NONE

 ! Input
 TYPE(geometry),     INTENT(IN ) :: geo
 REAL(KIND=jprb),    INTENT(IN ) :: cov(geo%nlon,geo%nlat,geo%nlev)
 CHARACTER(LEN=*),   INTENT(IN ) :: shortname
 INTEGER(KIND=jpim), INTENT(IN ) :: level
 REAL(KIND=jprb),    INTENT(OUT) :: fld(geo%nlon,geo%nlat)

 ! Local
 INTEGER(KIND=jpim) :: jx,jy,jk,n8,na

 REAL(KIND=jprb) :: zr,zcob,rcov

 REAL(KIND=jprb) :: base(geo%nlon,geo%nlat),             &
                     top(geo%nlon,geo%nlat),             &
                    mask(geo%nlon,geo%nlat)

 
 ! ---------------------------------------------------------------------------

 na=level

 zr = 0.6 ! correation of cloudiness between level
 
 base(:,:) = -9._jprb
  top(:,:) = -9._jprb

 SELECT CASE(shortname)

  CASE('cb','cb38','msca')

   DO jy = 1,geo%nlat
    DO jx = 1,geo%nlon

          jk = geo%nlev

          DO WHILE(base(jx,jy) .lt. 0._jprb .and. jk .ge. 1)
             rcov = MAX(cov(jx,jy,jk),0._jprb)
             n8 = nint(8._jprb*rcov)
             IF(na == 0 .and. n8 >= 5  ) base(jx,jy) = zz(jx,jy,jk)
             IF(na  > 0 .and. n8 >= na ) base(jx,jy) = zz(jx,jy,jk)
             jk = jk - 1
          ENDDO

          mask(jx,jy) = 0.25_jprb
          IF(base(jx,jy) > 0._jprb) mask(jx,jy) = 0.75_jprb

    ENDDO
   ENDDO

  CASE('ct')

   DO jy = 1,geo%nlat
    DO jx = 1,geo%nlon

          jk = 1

          DO WHILE(top(jx,jy) .lt. 0._jprb .and. jk .le. geo%nlev)
             rcov = MAX(cov(jx,jy,jk),0._jprb)
             n8 = nint(8._jprb*rcov)
             IF(n8 >= 5)top(jx,jy) = zz(jx,jy,jk)
             jk = jk + 1
          ENDDO

    ENDDO
   ENDDO

  CASE('tcc')

   DO jy = 1,geo%nlat
    DO jx = 1,geo%nlon

          jk = geo%nlev 
          mask(jx,jy) = max(cov(jx,jy,jk),0._jprb)

          jk = jk - 1

          DO WHILE(zz(jx,jy,jk) < 7500. .and. jk > 2)
             rcov = max(cov(jx,jy,jk),0._jprb)
             zcob = 1. - (1. -  mask(jx,jy))*(1. - rcov)
             mask(jx,jy) = zcob + (max( mask(jx,jy), rcov) -  zcob)*zr
             jk = jk - 1
          ENDDO

    ENDDO
   ENDDO

  END SELECT

 IF(na > 0)THEN
   WHERE ( base < 0._jprb )
     base(:,:) = 7500._jprb 
   ENDWHERE
   WHERE ( base > 7500._jprb )
     base(:,:) = 7500._jprb 
   ENDWHERE
 ELSE
   WHERE ( base < 0._jprb )
     base(:,:) = rmisval
   ENDWHERE
 ENDIF

 WHERE ( top < 0._jprb )
  top(:,:) = rmisval
 ENDWHERE

 SELECT CASE(shortname)
 CASE('cb','cb38')
    fld(:,:) = base(:,:)
 CASE('ct')
    fld(:,:) = top(:,:)
 CASE('tcc','msca')
    fld(:,:) = mask(:,:)
 CASE default
    write(6,*)'Uknown option',shortname
    call abort
 END SELECT
 
 RETURN

END SUBROUTINE cloud_base_top
