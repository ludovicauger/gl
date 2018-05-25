SUBROUTINE bvf(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate Brunt-Vaisala frequency
 !
 ! Esbjörn Olsson SMHI, feb 2016

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key,maxkey
 USE konstants,        ONLY : rair,gravit,tlapse,refpres,cpair, &
                              p => pfull, z => zt

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb) :: tstandard, plev, zlev, wa, wb, tint, theta, dthdz, &
                    theta_a, theta_b, p0

 REAL(KIND=jprb)    :: &
                         t(geo%nlev,geo%nlon,geo%nlat), &
                        bv(geo%nlon,geo%nlat)

 TYPE(gribkey)  :: key

 !
 ! ---------------------------------------------------------------------------
 !

 WRITE(*,*)'in to bvf, par= ',readkey(par_ind)%ppp,' lev= ',readkey(par_ind)%lll

 key%ttt = 109
 key%tri = 000

 tstandard = 288.15_jprb
 p0 = 100000._jprb
 zlev = float(readkey(par_ind)%lll)
 plev = refpres*(1.-(tlapse*zlev/tstandard))**(gravit/(rair*tlapse))

 DO i = 1,geo%nlev

    key%lll = i

    key%ppp = 11
    CALL soft_check_key(key,readkey,nreadkey)
    t(i,:,:) = allfld(:,:,key%pos)

 ENDDO

 DO jy = 1,geo%nlat
    
    DO jx = 1,geo%nlon

       jk = 1

       DO WHILE(p(jx,jy,jk) < plev)
          jk = jk + 1
       ENDDO

       wa = (p(jx,jy,jk)-plev)/(p(jx,jy,jk)-p(jx,jy,jk-1))
       wb = 1.-wa

       tint = wa*t(jk-1,jx,jy)+wb*t(jk,jx,jy)
       theta = tint*(p0/plev)**(rair/cpair)
       theta_a = t(jk-1,jx,jy)*(p0/p(jx,jy,jk-1))**(rair/cpair)
       theta_b = t(jk,jx,jy)*(p0/p(jx,jy,jk))**(rair/cpair)
       dthdz = (theta_a - theta_b)/(z(jk-1,jx,jy) - z(jk,jx,jy))
       bv(jx,jy) = 0._jprb
       IF(dthdz > 0._jprb)THEN
          bv(jx,jy) = SQRT((gravit/theta)*dthdz)
       ENDIF

    ENDDO

 ENDDO

 IF(readkey(par_ind)%ppp == 159)THEN
    allfld(:,:,par_ind) = bv(:,:)
 ENDIF

 RETURN

END SUBROUTINE bvf
