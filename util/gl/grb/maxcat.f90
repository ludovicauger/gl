SUBROUTINE maxcat(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate maximum turbulence index based on Ellrod2 index
 !
 ! Esbjörn Olsson SMHI, nov 2013

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key,maxkey
 USE konstants,        ONLY : rair,gravit,tlapse,refpres, &
                              z => zz, p => pfull,lprep_helpers
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk,jjk,levtop,tlev(geo%nlon,geo%nlat),mlev

 PARAMETER(mlev = 21)

 REAL(KIND=jprb) :: tstandard, plev, wa, wb

 REAL(KIND=jprb)    :: &
                         t(geo%nlon,geo%nlat,geo%nlev),     &
                         u(geo%nlon,geo%nlat,geo%nlev),     &
                         v(geo%nlon,geo%nlat,geo%nlev),     &
                      uint(geo%nlon,geo%nlat),              &
                      vint(geo%nlon,geo%nlat),              &
                      dudz(geo%nlon,geo%nlat),              &
                      dvdz(geo%nlon,geo%nlat),              &
                        w1(geo%nlon,geo%nlat),              &
                        w2(geo%nlon,geo%nlat),              &
                      base(geo%nlon,geo%nlat),              &
                       top(geo%nlon,geo%nlat),              &
                   max_cat(geo%nlon,geo%nlat),              &
                    maxlev(geo%nlon,geo%nlat),              &
                        ti(geo%nlon,geo%nlat,mlev)
 
 REAL(KIND=jprb)    :: flevs(mlev)

 TYPE(gribkey)  :: key

 DATA flevs/40000._jprb,38700._jprb,37500._jprb,36200._jprb,35000._jprb,33700._jprb, &
            32500._jprb,31200._jprb,30000._jprb,28700._jprb,27500._jprb,26200._jprb, &
            25000._jprb,23700._jprb,22500._jprb,21200._jprb,20000._jprb,18700._jprb, &
            17500._jprb,16200._jprb,15000._jprb/
 !
 ! ---------------------------------------------------------------------------
 !

 WRITE(*,*)'in to maxcat, par= ',readkey(par_ind)%ppp

 IF(lprep_helpers) CALL prep_pressure(nreadkey,allfld)


 IF(readkey(par_ind)%ppp == 150)THEN

    levtop = 7

    tstandard = 288.15_jprb

    key%ttt = 109
    key%tri = 000

    DO i = levtop,geo%nlev

       key%lll = i

       key%ppp = 11
       CALL soft_check_key(key,readkey,nreadkey)
       t(:,:,i) = allfld(:,:,key%pos)

       key%ppp = 33
       CALL soft_check_key(key,readkey,nreadkey)
       u(:,:,i) = allfld(:,:,key%pos)

       key%ppp = 34
       CALL soft_check_key(key,readkey,nreadkey)
       v(:,:,i) = allfld(:,:,key%pos)

    ENDDO

    DO jjk = 1,mlev

       plev = refpres*(1.-(tlapse*0.3048_jprb*flevs(jjk)/tstandard))**(gravit/(rair*tlapse))

       DO jy = 1,geo%nlat
    
          DO jx = 1,geo%nlon

             jk = levtop

             DO WHILE(p(jx,jy,jk) < plev)
                jk = jk + 1
             ENDDO

             wa = (p(jx,jy,jk)-plev)/(p(jx,jy,jk)-p(jx,jy,jk-1))
             wb = 1.-wa

             uint(jx,jy) = wa*u(jx,jy,jk-1)+wb*u(jx,jy,jk)
             vint(jx,jy) = wa*v(jx,jy,jk-1)+wb*v(jx,jy,jk)
             dudz(jx,jy) = (u(jx,jy,jk-1) - u(jx,jy,jk))/(z(jx,jy,jk-1) - z(jx,jy,jk))
             dvdz(jx,jy) = (v(jx,jy,jk-1) - v(jx,jy,jk))/(z(jx,jy,jk-1) - z(jx,jy,jk))

          ENDDO

       ENDDO

       CALL defst(uint,vint,geo,w1)

       CALL defsh(uint,vint,geo,w2)

       w1 = SQRT(w1*w1 + w2*w2)

       CALL conv(uint,vint,geo,w2)

       w1 = w1 + w2

       ti(:,:,jjk) = 1.e6_jprb * w1 * SQRT(dudz*dudz + dvdz*dvdz)

    ENDDO
    
    max_cat(:,:) = 0._jprb
    maxlev(:,:) = rmisval
    tlev(:,:) = 0
    base(:,:) = rmisval
    top(:,:) = rmisval

    DO jy = 1,geo%nlat
    
       DO jx = 1,geo%nlon

          DO jjk = 1,mlev

             IF(ti(jx,jy,jjk) > max_cat(jx,jy))THEN

                max_cat(jx,jy) = ti(jx,jy,jjk)
                 maxlev(jx,jy) = 0.3048_jprb*flevs(jjk)
                   tlev(jx,jy) = jjk

             ENDIF

          ENDDO

          IF(max_cat(jx,jy) <= 0._jprb) max_cat(jx,jy) = rmisval

       ENDDO

    ENDDO

    DO jy = 1,geo%nlat

       DO jx = 1,geo%nlon

          IF (tlev(jx,jy) > 0) THEN

             jjk = tlev(jx,jy)

             DO WHILE(ti(jx,jy,jjk) > 0._jprb .AND. jjk < mlev)
                base(jx,jy) = 0.3048_jprb*flevs(jjk)
                jjk = jjk + 1
             ENDDO

             jjk = tlev(jx,jy)

             IF ( jjk > 0 ) THEN
              DO WHILE(ti(jx,jy,jjk) > 0._jprb)
                top(jx,jy) = 0.3048_jprb*flevs(jjk)
                jjk = jjk - 1
                IF ( jjk == 0 ) EXIT
              ENDDO
             ENDIF

          ENDIF

       ENDDO

    ENDDO

    key%ppp = 150
    key%lll = 0
    key%ttt = 200
    CALL soft_check_key(key,readkey,nreadkey)
    allfld(:,:,key%pos) = maxlev(:,:)

    key%ppp = 151
    key%lll = 0
    key%ttt = 200
    CALL soft_check_key(key,readkey,nreadkey)
    allfld(:,:,key%pos) = max_cat(:,:)

    key%ppp = 152
    key%lll = 0
    key%ttt = 200
    CALL soft_check_key(key,readkey,nreadkey)
    allfld(:,:,key%pos) = base(:,:)

    key%ppp = 153
    key%lll = 0
    key%ttt = 200
    CALL soft_check_key(key,readkey,nreadkey)
    allfld(:,:,key%pos) = top(:,:)


 ENDIF

 RETURN

END SUBROUTINE maxcat
