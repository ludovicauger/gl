SUBROUTINE cloud_base_top(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate base and top of significant (>4/8) clouds
 ! a mask of gridpoints with amount > 4/8 is also created
 !
 ! Esbjörn Olsson, SMHI, feb 2010

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : glist,soft_check_key
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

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

 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 !

 key%ttt = 109
 key%tri = 000
 key%name = '#'

 DO i=1,geo%nlev

    key%lll = i

    key%ppp = 011
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)

    key%ppp = 071
    CALL soft_check_key(key,readkey,nreadkey)
    cov(:,:,i) = allfld(:,:,key%pos)

 ENDDO

 !
 ! Copy surface pressure
 !

 key%ppp = 001
 key%lll = 000
 key%ttt = 105
  
 CALL soft_check_key(key,readkey,nreadkey)
 ps = allfld(:,:,key%pos)

 do jk = 1,geo%nlev
    afull = 0.5_jprb*(glist%ahalf(jk) + glist%ahalf(jk+1))
    bfull = 0.5_jprb*(glist%bhalf(jk) + glist%bhalf(jk+1))
    pf(:,:,jk) = afull+bfull*ps(:,:)
 enddo
 
 do jy = 1,geo%nlat

    do jx = 1,geo%nlon

       base(jx,jy) = -9._jprb
       top(jx,jy) = -9._jprb

       jk = geo%nlev

       call thick(ps(jx,jy),t(jx,jy,jk),pf(jx,jy,jk),t(jx,jy,jk),pf(jx,jy,jk),zdiff)

       zz(jx,jy,jk) = zdiff

       do jk = geo%nlev-1,1,-1

          call thick(pf(jx,jy,jk+1),t(jx,jy,jk+1),pf(jx,jy,jk),t(jx,jy,jk),pf(jx,jy,jk),zdiff)
          zz(jx,jy,jk) = zz(jx,jy,jk+1) + zdiff
          
       enddo

       if(readkey(par_ind)%ppp == 186 .or. readkey(par_ind)%ppp == 133)then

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

       if(readkey(par_ind)%ppp == 187)then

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

 if(readkey(par_ind)%ppp == 186)then
    
    allfld(:,:,par_ind) = base(:,:)

 endif

 if(readkey(par_ind)%ppp == 187)then
    
    allfld(:,:,par_ind) = top(:,:)

 endif

 if(readkey(par_ind)%ppp == 133)then
    
    allfld(:,:,par_ind) = mask(:,:)

 endif
 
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
