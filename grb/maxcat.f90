SUBROUTINE maxcat(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate maximum turbulence index based on Ellrod2 index
 !
 ! Esbjörn Olsson SMHI, nov 2013

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : soft_check_key,init_grib_api_key
 USE konstants,        ONLY : rair,gravit,tlapse,refpres, &
                              z => zz, p => pfull
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 ! Parameters
 INTEGER, PARAMETER :: mlev = 21

 ! Input
 INTEGER(KIND=jpim),      INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),          INTENT(IN   ) :: geo
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk,jjk,levtop,tlev(geo%nlon,geo%nlat)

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

 TYPE(grib_api_key)  :: key

 DATA flevs/40000._jprb,38700._jprb,37500._jprb,36200._jprb,35000._jprb,33700._jprb, &
            32500._jprb,31200._jprb,30000._jprb,28700._jprb,27500._jprb,26200._jprb, &
            25000._jprb,23700._jprb,22500._jprb,21200._jprb,20000._jprb,18700._jprb, &
            17500._jprb,16200._jprb,15000._jprb/

 LOGICAL, SAVE :: do_calc = .TRUE.
 !
 ! ---------------------------------------------------------------------------
 !

 CALL init_grib_api_key(key)

 IF(do_calc)THEN

    levtop = 7

    tstandard = 288.15_jprb

    key%levtype = 'hybrid'
    key%tri     = 0

    DO i = levtop,geo%nlev

       key%level = i

       key%shortname = 't'
       CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
       t(:,:,i) = allfld(:,:,key%pos)

       key%shortname = 'u'
       CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
       u(:,:,i) = allfld(:,:,key%pos)

       key%shortname = 'v'
       CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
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

    do_calc = .FALSE.

    key%levtype = 'entireAtmosphere'
    key%level   = 0
    key%tri     = 0

    key%shortname = 'cat_maxlev'
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos /= -1 ) &
    allfld(:,:,key%pos) = maxlev(:,:)

    key%shortname = 'cat_max'
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos /= -1 ) &
    allfld(:,:,key%pos) = max_cat(:,:)

    key%shortname = 'cat_b'
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos /= -1 ) &
    allfld(:,:,key%pos) = base(:,:)

    key%shortname = 'cat_t'
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos /= -1 ) &
    allfld(:,:,key%pos) = top(:,:)

 ENDIF

 RETURN

END SUBROUTINE maxcat
