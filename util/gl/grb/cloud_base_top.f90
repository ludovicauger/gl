SUBROUTINE cloud_base_top(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate base and top of significant (>4/8) clouds
 ! a mask of gridpoints with amount > 4/8 is also created
 !
 ! Esbjörn Olsson, SMHI, feb 2010

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key
 USE namelist_control, ONLY : rmisval
 USE konstants,        ONLY : zz,lprep_helpers

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk,n8,na

 REAL(KIND=jprb) :: zr, zcob

 REAL(KIND=jprb)    :: &
                       cov(geo%nlon,geo%nlat,geo%nlev),     &
                      base(geo%nlon,geo%nlat),              &
                       top(geo%nlon,geo%nlat),              &
                      mask(geo%nlon,geo%nlat)

 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 !
 IF (lprep_helpers) CALL prep_pressure(nreadkey,allfld)

 key%ttt = 109
 key%tri = 000
 key%name = '#'

 DO i=1,geo%nlev

    key%lll = i

    key%ppp = 071
    CALL soft_check_key(key,readkey,nreadkey)
    cov(:,:,i) = allfld(:,:,key%pos)

 ENDDO

 na = readkey(par_ind)%lll
 zr = 0.6 ! correation of cloudiness between level

 do jy = 1,geo%nlat

    do jx = 1,geo%nlon

       base(jx,jy) = -9._jprb
       top(jx,jy) = -9._jprb

       if(readkey(par_ind)%ppp == 186 .or. readkey(par_ind)%ppp == 133)then

          jk = geo%nlev

          do while(base(jx,jy) .lt. 0._jprb .and. jk .ge. 1)
             cov(jx,jy,jk) = max(cov(jx,jy,jk),0._jprb)
             n8 = nint(8._jprb*cov(jx,jy,jk))
             if(na ==0 .and. n8 .ge. 5 )base(jx,jy) = zz(jx,jy,jk)
             if(na >0 .and. n8 >= na ) base(jx,jy)  = zz(jx,jy,jk)
             jk = jk - 1
          enddo

          mask(jx,jy) = 0.25_jprb
          if(base(jx,jy) .gt. 0._jprb)mask(jx,jy) = 0.75_jprb

       endif

       if(readkey(par_ind)%ppp == 187)then

          jk = 1

          do while(top(jx,jy) .lt. 0._jprb .and. jk .le. geo%nlev)
             cov(jx,jy,jk) = max(cov(jx,jy,jk),0._jprb)
             n8 = nint(8._jprb*cov(jx,jy,jk))
             if(n8 .ge. 5)top(jx,jy) = zz(jx,jy,jk)
             jk = jk + 1
          enddo

       endif

       if(readkey(par_ind)%ppp == 71)then
          jk = geo%nlev 
          mask(jx,jy) = max(cov(jx,jy,jk),0._jprb)

          jk = jk - 1

          do while(zz(jx,jy,jk) < 7500. .and. jk > 2)
             cov(jx,jy,jk) = max(cov(jx,jy,jk),0._jprb)
             zcob = 1. - (1. -  mask(jx,jy))*(1. - cov(jx,jy,jk))
             mask(jx,jy) = zcob + (max( mask(jx,jy), cov(jx,jy,jk)) -  zcob)*zr
             jk = jk - 1
          enddo

       endif
    enddo

 enddo
 
 if(na > 0)then
   where ( base < 0._jprb )
     base = 7500._jprb 
   endwhere
   where ( base > 7500._jprb )
     base = 7500._jprb 
   endwhere

 else
   where ( base < 0._jprb )
     base = rmisval
   endwhere
 endif

 where ( top < 0._jprb )
  top = rmisval
 endwhere

 select case(readkey(par_ind)%ppp)
  case(186)
    allfld(:,:,par_ind) = base(:,:)
  case(187)
    allfld(:,:,par_ind) = top(:,:)
  case(71,133)
    allfld(:,:,par_ind) = mask(:,:)
 end select

 RETURN

END SUBROUTINE cloud_base_top
