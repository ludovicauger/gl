SUBROUTINE cat(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate Ellrod2-index for clear air turbulence 
 !
 ! Esbjörn Olsson SMHI, jan 2016

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key,maxkey
 USE konstants,        ONLY : rair,gravit,tlapse,refpres, &
                              p => pfull, z => zt

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb) :: tstandard, plev, zlev, wa, wb

 REAL(KIND=jprb)    ::   t(geo%nlev,geo%nlon,geo%nlat),     &
                         u(geo%nlev,geo%nlon,geo%nlat),     &
                         v(geo%nlev,geo%nlon,geo%nlat),     &
                      uint(geo%nlon,geo%nlat),              &
                      vint(geo%nlon,geo%nlat),              &
                      dudz(geo%nlon,geo%nlat),              &
                      dvdz(geo%nlon,geo%nlat),              &
                        w1(geo%nlon,geo%nlat),              &
                        w2(geo%nlon,geo%nlat),              &
                        ti(geo%nlon,geo%nlat)

 TYPE(gribkey)  :: key

 !
 ! ---------------------------------------------------------------------------
 !

 WRITE(*,*)'in to cat, par= ',readkey(par_ind)%ppp,' lev= ',readkey(par_ind)%lll

 key%ttt = 109
 key%tri = 000

 tstandard = 288.15_jprb
 zlev = float(readkey(par_ind)%lll)
 plev = refpres*(1.-(tlapse*zlev/tstandard))**(gravit/(rair*tlapse))

 DO i = 1,geo%nlev

    key%lll = i

    key%ppp = 11
    CALL soft_check_key(key,readkey,nreadkey)
    t(i,:,:) = allfld(:,:,key%pos)

    key%ppp = 33
    CALL soft_check_key(key,readkey,nreadkey)
    u(i,:,:) = allfld(:,:,key%pos)

    key%ppp = 34
    CALL soft_check_key(key,readkey,nreadkey)
    v(i,:,:) = allfld(:,:,key%pos)

 ENDDO

 DO jy = 1,geo%nlat
    
    DO jx = 1,geo%nlon

       jk = 1

       DO WHILE(p(jx,jy,jk) < plev)
          jk = jk + 1
       ENDDO

       wa = (p(jx,jy,jk)-plev)/(p(jx,jy,jk)-p(jx,jy,jk-1))
       wb = 1.-wa

       uint(jx,jy) = wa*u(jk-1,jx,jy)+wb*u(jk,jx,jy)
       vint(jx,jy) = wa*v(jk-1,jx,jy)+wb*v(jk,jx,jy)
       dudz(jx,jy) = (u(jk-1,jx,jy) - u(jk,jx,jy))/(z(jk-1,jx,jy) - z(jk,jx,jy))
       dvdz(jx,jy) = (v(jk-1,jx,jy) - v(jk,jx,jy))/(z(jk-1,jx,jy) - z(jk,jx,jy))

    ENDDO

 ENDDO

 CALL defst(uint,vint,geo,w1)

 CALL defsh(uint,vint,geo,w2)

 w1 = SQRT(w1*w1 + w2*w2)

 CALL conv(uint,vint,geo,w2)

 w1 = w1 + w2

 ti = 1.e6_jprb * w1 * SQRT(dudz*dudz + dvdz*dvdz)

 IF(readkey(par_ind)%ppp == 145)THEN
    allfld(:,:,par_ind) = ti(:,:)
 ENDIF

 RETURN

END SUBROUTINE cat
