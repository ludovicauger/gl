SUBROUTINE cloud_base_top(gid,par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate base and top of significant (>4/8) clouds
 ! a mask of gridpoints with amount > 4/8 is also created
 !
 ! Esbjörn Olsson, SMHI, feb 2010

 USE glkind,        ONLY: jpim,jprb
 USE typez,         ONLY : geometry,grib_api_key
 USE grib_api_list, ONLY : glist,soft_check_key
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),         INTENT(IN   ) :: gid,par_ind,nreadkey
 TYPE(grib_api_key),         INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),             INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET, INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk,n8

 REAL(KIND=jprb) :: afull, bfull, zdiff

 REAL(KIND=jprb)    ::  ps(geo%nlon,geo%nlat),              &
                         t(geo%nlon,geo%nlat,geo%nlev),     &
                       cov(geo%nlon,geo%nlat,geo%nlev),     &
                        pf(geo%nlon,geo%nlat,geo%nlev),     &
                        zz(geo%nlon,geo%nlat,geo%nlev),     &
                      base(geo%nlon,geo%nlat),              &
                       top(geo%nlon,geo%nlat),              &
                      mask(geo%nlon,geo%nlat)

 TYPE(grib_api_key)  :: key

 
 ! ---------------------------------------------------------------------------

 !

 key%levtype = 'hybrid'
 key%tri     = 0

 DO i=1,geo%nlev

    key%level = i

    key%shortname = 't'
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 'tcc'
    CALL soft_check_key(key,readkey,nreadkey)
    cov(:,:,i) = allfld(:,:,key%pos)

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
    afull = 0.5_jprb*(glist(gid)%ahalf(jk) + glist(gid)%ahalf(jk+1))
    bfull = 0.5_jprb*(glist(gid)%bhalf(jk) + glist(gid)%bhalf(jk+1))
    pf(:,:,jk) = afull+bfull*ps(:,:)
 enddo
 
 do jy = 1,geo%nlat

    do jx = 1,geo%nlon

       base(jx,jy) = -9._jprb
        top(jx,jy) = -9._jprb

       jk = geo%nlev

       call thick(ps(jx,jy),t(jx,jy,jk),   &
            pf(jx,jy,jk),t(jx,jy,jk),pf(jx,jy,jk),zdiff)

       zz(jx,jy,jk) = zdiff

       do jk = geo%nlev-1,1,-1

          call thick(pf(jx,jy,jk+1),t(jx,jy,jk+1),    &
               pf(jx,jy,jk),t(jx,jy,jk),pf(jx,jy,jk),zdiff)
          zz(jx,jy,jk) = zz(jx,jy,jk+1) + zdiff
          
       enddo

       if( readkey(par_ind)%shortname == 'cb' .or.      &
           readkey(par_ind)%shortname == 'msca' )then

          jk = geo%nlev

          do while(base(jx,jy) .lt. 0._jprb .and. jk .ge. 1)
             cov(jx,jy,jk) = max(cov(jx,jy,jk),0._jprb)
             n8 = nint(8._jprb*cov(jx,jy,jk))
             if(n8 .ge. 5)base(jx,jy) = zz(jx,jy,jk)
             jk = jk - 1
          enddo

          mask(jx,jy) = 0.25_jprb
          if(base(jx,jy) .gt. 0._jprb)mask(jx,jy) = 0.75_jprb

       endif

       if(readkey(par_ind)%shortname == 'ct' )then

          jk = 1

          do while(top(jx,jy) .lt. 0._jprb .and. jk .le. geo%nlev)
             cov(jx,jy,jk) = max(cov(jx,jy,jk),0._jprb)
             n8 = nint(8._jprb*cov(jx,jy,jk))
             if(n8 .ge. 5)top(jx,jy) = zz(jx,jy,jk)
             jk = jk + 1
          enddo

       endif

    enddo

 enddo

 where ( base < 0._jprb )
  base = rmisval
 endwhere

 where ( top < 0._jprb )
  top = rmisval
 endwhere

 select case(readkey(par_ind)%shortname)
 case('cb')
    allfld(:,:,par_ind) = base(:,:)
 case('ct')
    allfld(:,:,par_ind) = top(:,:)
 case('msca')
    allfld(:,:,par_ind) = mask(:,:)
 case default
    write(6,*)'Uknown option',readkey(par_ind)%shortname
    call abort
 end select
 
 RETURN

END SUBROUTINE cloud_base_top

SUBROUTINE THICK(P1,T1,P2,T2,PB,DZ)

  USE GLKIND

  REAL(KIND=JPRB), INTENT(IN):: P1,P2,T1,T2,PB
  REAL(KIND=JPRB), INTENT(OUT):: DZ

  DZ = 0.5_JPRB*(LOG(PB)**2-LOG(P1)**2)-LOG(P1)*LOG(PB/P1)
  DZ = DZ*(T2-T1)/LOG(P2/P1)+T1*LOG(PB/P1)
  DZ = - DZ*29.259939_JPRB

END SUBROUTINE THICK
