SUBROUTINE prep_visibility(gid,par_ind,nreadkey,readkey,geo,allfld)

 !
 ! Extract data for visibility calculations
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : glist,soft_check_key,init_grib_api_key

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN) :: par_ind,nreadkey,gid
 TYPE(grib_api_key), INTENT(IN) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN) :: geo
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: jk
 REAL(KIND=jprb)    :: afull, bfull
 TYPE(grib_api_key) :: key

 REAL(KIND=jprb) ::  &
      cw(geo%nlon,geo%nlat), &
      ci(geo%nlon,geo%nlat), &
    rain(geo%nlon,geo%nlat), &
    snow(geo%nlon,geo%nlat), &
   graup(geo%nlon,geo%nlat), &
       t(geo%nlon,geo%nlat), &
     t2m(geo%nlon,geo%nlat), &
     rh2m(geo%nlon,geo%nlat),&
  frland(geo%nlon,geo%nlat), &
      pf(geo%nlon,geo%nlat), &
     vis(geo%nlon,geo%nlat)

 ! ----------------------------------------------------------------------------------------------

 CALL init_grib_api_key(key)

 ! 
 ! Get lowest model level parameters
 ! 

 key%levtype = 'hybrid'
 key%level   = geo%nlev
 key%tri     = 0

 key%shortname = 'cwat_cond'
 CALL soft_check_key(key,readkey,nreadkey)
 cw(:,:) = allfld(:,:,key%pos)

 key%shortname = 'ciwc_cond'
 CALL soft_check_key(key,readkey,nreadkey)
 ci(:,:) = allfld(:,:,key%pos)

 key%shortname = 'rain_cond'
 CALL soft_check_key(key,readkey,nreadkey)
 rain(:,:) = allfld(:,:,key%pos)

 key%shortname = 'snow_cond'
 CALL soft_check_key(key,readkey,nreadkey)
 snow(:,:) = allfld(:,:,key%pos)

 key%shortname = 'grpl_cond'
 CALL soft_check_key(key,readkey,nreadkey)
 graup(:,:) = allfld(:,:,key%pos)

 key%shortname = 't'
 CALL soft_check_key(key,readkey,nreadkey)
 t(:,:) = allfld(:,:,key%pos)

 key%levtype = 'heightAboveGround'
 key%shortname = 't'
 key%level = 2
 CALL soft_check_key(key,readkey,nreadkey)
 t2m(:,:) = allfld(:,:,key%pos)

 key%shortname = 'r'
 key%level = 2
 CALL soft_check_key(key,readkey,nreadkey)
 rh2m(:,:) = allfld(:,:,key%pos)

 key%shortname = 'lsm'
 key%level = 0
 CALL soft_check_key(key,readkey,nreadkey)
 frland(:,:) = allfld(:,:,key%pos)

 key%shortname = 'pres'
 key%level     = 0
 CALL soft_check_key(key,readkey,nreadkey)
 pf = allfld(:,:,key%pos)

 jk = geo%nlev
 afull = 0.5_jprb*(glist(gid)%ahalf(jk) + glist(gid)%ahalf(jk+1))
 bfull = 0.5_jprb*(glist(gid)%bhalf(jk) + glist(gid)%bhalf(jk+1))
 pf(:,:) = afull+bfull*pf(:,:)

 CALL visibility(geo,cw,ci,rain,snow,graup,t,t2m,rh2m,frland,pf,vis)

 IF(readkey(par_ind)%shortname == 'vis' ) allfld(:,:,par_ind) = vis(:,:)

 RETURN

END SUBROUTINE prep_visibility

SUBROUTINE visibility(geo,cw,ci,rain,snow,graup,t,t2m,rh2m,frland,pf,vis)

 ! Here the visibility is calculated from the cloud water (parameter 76),
 ! the concentration of rain water (62) and the concentration
 ! of snow (79) at  the lowest model level.
 !
 ! The formula that is used to calculate the visibility is coming from
 ! Petersen and Nielsen, 2000: Diagnosis of visibility in DMI-HIRLAM
 ! VIS (in km) = -ln(0.02)/extinction
 ! extinction = 144.7*C0.88 for cloud water (C in grams/m3)
 ! extinction = 163.9*C**1.00 for cloud ice (Added by Esbjörn Olsson, Stoelinga and Warner, 1999)
 ! extinction = 1.1*C0.75 for rain
 ! extinction = 2.5*C**0.75 for rain (change constant after some tests, Esbjörn Olsson) 
 ! extinction = 10.4*C0.78 for snow
 ! extinction = 2.4*C0.78 for graupel (my own invention, not present in
 ! Petersen and Nielsen, 2000, Kunkel, 1984, based on the fact
 ! that graupel falls appr. 4 times as fast as snow)
 !
 ! Added a calculation of visibilty in mist based on relative humidity and 
 ! number of cloud concentration nuclei in the air. A pseudo cloud water
 ! content is calculated as a weighted combination of ccn and rh. 
 ! (Esbjörn Olsson SMHI, 2013) 
 !
 ! Here the visibility is calculated in metres, hence the multiplication
 ! with 1000.
 !
 ! Original, Sander Tijm, KNMI, 2012
 ! Modifications and gl-implementation, Sami Niemela, FMI, 2012
 ! Visibility due to cloud ice, ccn and rh, Esbjörn Olsson SMHI, 2013 

 USE glkind, ONLY: jpim,jprb
 USE konstants, ONLY : rair
 USE namelist_control, ONLY : rmisval
 USE interpol, ONLY : grid2latlon
 USE typez, ONLY: geometry

 IMPLICIT NONE

 ! Input
 TYPE(geometry), INTENT(IN) :: geo


 REAL(KIND=jprb),    INTENT(INOUT) :: &
     cw(geo%nlon,geo%nlat),           &
     ci(geo%nlon,geo%nlat),           &
   rain(geo%nlon,geo%nlat),           &
   snow(geo%nlon,geo%nlat),           &
  graup(geo%nlon,geo%nlat),           &
      t(geo%nlon,geo%nlat),           &
    t2m(geo%nlon,geo%nlat),           &
   rh2m(geo%nlon,geo%nlat),           &
 frland(geo%nlon,geo%nlat),           &
     pf(geo%nlon,geo%nlat)

 REAL(KIND=jprb),    INTENT(OUT) :: &
    vis(geo%nlon,geo%nlat)

 ! Local

 INTEGER(KIND=jpim) :: jy, jx

 REAL(KIND=jprb) ::  cwmin, cwmax, dcw, rh, w1, w2,   &
                     cwccn, cwrh, wccn, wrh, plimit, eps

 REAL(KIND=jprb)    ::  ec(geo%nlon,geo%nlat),                  &
                        ei(geo%nlon,geo%nlat),                  &
                        er(geo%nlon,geo%nlat),                  &
                        es(geo%nlon,geo%nlat),                  &
                        eg(geo%nlon,geo%nlat),                  &
                        ptot(geo%nlon,geo%nlat),                &
                        lon(geo%nlon,geo%nlat),                 &
                        lat(geo%nlon,geo%nlat),                 &
                        zccn(geo%nlon,geo%nlat),                &
                        rh2ml(geo%nlon,geo%nlat),               &
                        cwm(geo%nlon,geo%nlat)


 
 ! ---------------------------------------------------------------------------

 cwmin = 0.0001
 cwmax = 0.01
 dcw = cwmax - cwmin
 eps = 1.e-6_jprb

 plimit = 0.05_jprb/3600._jprb

 !
 ! Define lat-lon points for climatological ccn 
 ! 

 CALL grid2latlon(geo,lat,lon)

 !
 ! Define ccn
 ! 

 CALL ccn(geo%nlon,geo%nlat,lon,lat,zccn)

 WHERE(frland < 0.5_jprb)
    zccn = 100._jprb
 END WHERE

 cwm = 0._jprb

 DO jy = 1,geo%nlat
    DO jx = 1,geo%nlon

       IF( t2m(jx,jy) > 263._jprb ) THEN

          w1 = 0.75_jprb
          w2 = 1._jprb - w1

          wccn = (zccn(jx,jy) - 100._jprb)/300._jprb
          cwccn = cwmin + wccn*dcw

          rh = MIN(1._jprb,rh2m(jx,jy))

          IF (rh >= 0.94_jprb ) THEN

             wrh = (rh - 0.94_jprb)/0.06_jprb
             wrh = max(wrh,0._jprb)

             cwrh = cwmin + wrh*dcw

             cwm(jx,jy) = w2*cwccn + w1*cwrh
          
          ENDIF

       ENDIF

    ENDDO

 ENDDO

 !
 ! From mixing ratios (kg/kg) to g/m3
 ! 

 ptot = rain + snow + graup
 WHERE (ptot < plimit)
    rain  = 0._jprb
    snow  = 0._jprb
    graup = 0._jprb
 ENDWHERE

    cw = max(cw,0._jprb)
    ci = max(ci,0._jprb)
  rain = max(rain,0._jprb)
  snow = max(snow,0._jprb)
 graup = max(graup,0._jprb)

 cw    = 1000._jprb*cw*pf/(rair*t)
 ci    = 1000._jprb*ci*pf/(rair*t)
 rain  = 1000._jprb*rain*pf/(rair*t)
 snow  = 1000._jprb*snow*pf/(rair*t)
 graup = 1000._jprb*graup*pf/(rair*t)

 WHERE(cw < cwmax)
    cw = 0._jprb
 ENDWHERE
 cw    = MAX(cw,cwm)

 ! 
 ! Calculate visibility (m). Contribution to extinction coefficient from
 !
 ! - cloud water / mist
 ! - cloud ice
 ! - rain  
 ! - snow
 ! - graupel
 ! - "clean air" (0.013 1/km serve as safety)
 ! 

 vis(:,:) = rmisval

 ec(:,:) = 144.7_jprb*cw(:,:)**0.88_jprb
 ei(:,:) = 163.9_jprb*ci(:,:)
! er(:,:) = 1.1_jprb*rain(:,:)**0.75_jprb
 er(:,:) = 2.5_jprb*rain(:,:)**0.75_jprb
 es(:,:) = 10.4_jprb*snow(:,:)**0.78_jprb
 eg(:,:) = 2.4_jprb*graup(:,:)**0.78_jprb

 vis(:,:) = -1000._jprb*log(0.02_jprb)/(ec(:,:)+ei(:,:)+er(:,:)+es(:,:)+eg(:,:)+0.013_jprb)

 rh2ml(:,:) = MIN(1._jprb,rh2m(:,:))
 rh2ml(:,:) = MAX(0.001_jprb,rh2ml(:,:))

 WHERE(ec < eps .AND. ei < eps .AND. er < eps .AND. es < eps .AND. eg < eps)
    zccn = zccn*0.2_jprb
    cwm = -0.2618e-9_jprb*zccn/(LOG(rh2ml)-0.00001_jprb)
    vis = 0.000978_jprb/((LOG(zccn)+0.25_jprb)*cwm**0.6666667_jprb)
    vis = vis*1000._jprb
 END WHERE

 vis(:,:) = MIN(vis(:,:),50000._jprb)

 RETURN

END SUBROUTINE visibility
