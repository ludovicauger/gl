SUBROUTINE prep_cloud_base_top(gid,par_ind,nreadkey,readkey,geo,allfld)

 USE glkind,        ONLY : jpim,jprb
 USE typez,         ONLY : geometry,grib_api_key
 USE grib_api_list, ONLY : glist,soft_check_key

 IMPLICIT NONE

 INTEGER(KIND=jpim),         INTENT(IN   ) :: gid,par_ind,nreadkey
 TYPE(grib_api_key),         INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),             INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET, INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 INTEGER(KIND=jpim) :: i,jk

 REAL(KIND=jprb)    ::  ps(geo%nlon,geo%nlat),              &
                         t(geo%nlon,geo%nlat,geo%nlev),     &
                       cov(geo%nlon,geo%nlat,geo%nlev)

 REAL(KIND=jprb) :: afull,bfull

 TYPE(grib_api_key)  :: key

 ! ---------------------------------------------------------------------------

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

 USE glkind,        ONLY : jpim,jprb
 USE typez,         ONLY : geometry,grib_api_key
 USE grib_api_list, ONLY : glist,soft_check_key
 USE namelist_control, ONLY : rmisval
 USE konstants,     ONLY : zz

 IMPLICIT NONE

 ! Input
 TYPE(geometry),  INTENT(IN ) :: geo
 REAL(KIND=jprb), INTENT(IN ) :: cov(geo%nlon,geo%nlat,geo%nlev)
 CHARACTER(LEN=*), INTENT(IN) :: shortname
 INTEGER(KIND=jpim), INTENT(IN) :: level
 REAL(KIND=jprb), INTENT(OUT) :: fld(geo%nlon,geo%nlat)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk,n8,na

 REAL(KIND=jprb) :: zr,zcob,rcov

 REAL(KIND=jprb)    :: base(geo%nlon,geo%nlat),             &
                       top(geo%nlon,geo%nlat),              &
                      mask(geo%nlon,geo%nlat)

 
 ! ---------------------------------------------------------------------------

 na=level

 zr = 0.6 ! correation of cloudiness between level
 
 base(:,:) = -9._jprb
  top(:,:) = -9._jprb

 do jy = 1,geo%nlat
    do jx = 1,geo%nlon

       if( shortname == 'cb' .or.      &
           shortname == 'msca' )then

          jk = geo%nlev

          do while(base(jx,jy) .lt. 0._jprb .and. jk .ge. 1)
             rcov = MAX(cov(jx,jy,jk),0._jprb)
             n8 = nint(8._jprb*rcov)
             if(na == 0 .and. n8 >= 5  ) base(jx,jy) = zz(jx,jy,jk)
             if(na  > 0 .and. n8 >= na ) base(jx,jy) = zz(jx,jy,jk)
             jk = jk - 1
          enddo

          mask(jx,jy) = 0.25_jprb
          if(base(jx,jy) > 0._jprb) mask(jx,jy) = 0.75_jprb

       endif

       if( shortname == 'ct' )then

          jk = 1

          do while(top(jx,jy) .lt. 0._jprb .and. jk .le. geo%nlev)
             rcov = MAX(cov(jx,jy,jk),0._jprb)
             n8 = nint(8._jprb*rcov)
             if(n8 >= 5)top(jx,jy) = zz(jx,jy,jk)
             jk = jk + 1
          enddo

       endif

       if( shortname == 'n75' )then

          jk = geo%nlev 
          mask(jx,jy) = max(cov(jx,jy,jk),0._jprb)

          jk = jk - 1

          do while(zz(jx,jy,jk) < 7500. .and. jk > 2)
             rcov = max(cov(jx,jy,jk),0._jprb)
             zcob = 1. - (1. -  mask(jx,jy))*(1. - rcov)
             mask(jx,jy) = zcob + (max( mask(jx,jy), rcov) -  zcob)*zr
             jk = jk - 1
          enddo

       endif
    enddo
 enddo

 if(na > 0)then
   where ( base < 0._jprb )
     base(:,:) = 7500._jprb 
   endwhere
   where ( base > 7500._jprb )
     base(:,:) = 7500._jprb 
   endwhere
 else
   where ( base < 0._jprb )
     base(:,:) = rmisval
   endwhere
 endif

 where ( top < 0._jprb )
  top(:,:) = rmisval
 endwhere

 select case(shortname)
 case('cb')
    fld(:,:) = base(:,:)
 case('ct')
    fld(:,:) = top(:,:)
 case('n75','msca')
    fld(:,:) = mask(:,:)
 case default
    write(6,*)'Uknown option',shortname
    call abort
 end select
 
 RETURN

END SUBROUTINE cloud_base_top
