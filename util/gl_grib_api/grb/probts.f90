SUBROUTINE probts(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate probability of thunder using K- and KO-index
 !
 ! Esbjörn Olsson SMHI 2013, original code from Karl-Ivar Ivarsson SMHI
 ! 

 USE glkind,        ONLY : jpim,jprb
 USE typez,         ONLY : geometry,grib_api_key
 USE grib_api_list, ONLY : soft_check_key

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: ihh, imm, ix, jy

 REAL(KIND=jprb) :: climfact, climt, k_index, ko_index, hh_index
 REAL(KIND=jprb) :: tae1000, tae850, tae700, tae500, td1000, td850, td700, td500

 REAL(KIND=jprb)    :: t1000(geo%nlon,geo%nlat),                &
                       rh1000(geo%nlon,geo%nlat),               &
                       t850(geo%nlon,geo%nlat),                 &
                       rh850(geo%nlon,geo%nlat),                &
                       t700(geo%nlon,geo%nlat),                 &
                       rh700(geo%nlon,geo%nlat),                &
                       t500(geo%nlon,geo%nlat),                 &
                       rh500(geo%nlon,geo%nlat),                &
                       prob(geo%nlon,geo%nlat)


 TYPE(grib_api_key)  :: key

 
 ! ---------------------------------------------------------------------------

 !

 write(*,*)'in to probts, shortname= ',readkey(par_ind)%shortname

 key%shortname = 't'
 key%level = 1000
 key%levtype = 'isobaricInhPa'
 key%tri = 000

 CALL soft_check_key(key,readkey,nreadkey)
 t1000 = allfld(:,:,key%pos)

 key%shortname = 'rh'
 CALL soft_check_key(key,readkey,nreadkey)
 rh1000 = allfld(:,:,key%pos)

 key%shortname = 't'
 key%level = 850
 CALL soft_check_key(key,readkey,nreadkey)
 t850 = allfld(:,:,key%pos)

 key%shortname = 'rh'
 CALL soft_check_key(key,readkey,nreadkey)
 rh850 = allfld(:,:,key%pos)

 key%shortname = 't'
 key%level = 700
 CALL soft_check_key(key,readkey,nreadkey)
 t700 = allfld(:,:,key%pos)

 key%shortname = 'rh'
 CALL soft_check_key(key,readkey,nreadkey)
 rh700 = allfld(:,:,key%pos)

 key%shortname = 't'
 key%level = 500
 CALL soft_check_key(key,readkey,nreadkey)
 t500 = allfld(:,:,key%pos)

 key%shortname = 'rh'
 CALL soft_check_key(key,readkey,nreadkey)
 rh500 = allfld(:,:,key%pos)

 WHERE(rh1000(:,:) < 0.1_jprb)
    rh1000(:,:) = 0.1_jprb
 ENDWHERE

 WHERE(rh850(:,:) < 0.1_jprb)
    rh850(:,:) = 0.1_jprb
 ENDWHERE

 WHERE(rh700(:,:) < 0.1_jprb)
    rh700(:,:) = 0.1_jprb
 ENDWHERE

 WHERE(rh500(:,:) < 0.1_jprb)
    rh500(:,:) = 0.1_jprb
 ENDWHERE

 ihh = key%time/10000
 ihh = ihh + key%endstep
 ihh = MOD(ihh,24)
 imm = MOD(key%date/100,100)

 climfact = SQRT(24._jprb/MAX(24._jprb,REAL(key%endstep,jprb)))

 CALL clim(imm,ihh,2,climt)

 DO jy = 1,geo%nlat

    DO ix = 1,geo%nlon

       td1000 = t1000(ix,jy)/(1._jprb + 1.84567e-4_jprb*log(1._jprb/rh1000(ix,jy))*t1000(ix,jy))

       td850 = t850(ix,jy)/(1._jprb + 1.84567e-4_jprb*log(1._jprb/rh850(ix,jy))*t850(ix,jy))

       td700 = t700(ix,jy)/(1._jprb + 1.84567e-4_jprb*log(1._jprb/rh700(ix,jy))*t700(ix,jy))

       td500 = t500(ix,jy)/(1._jprb + 1.84567e-4_jprb*log(1._jprb/rh500(ix,jy))*t500(ix,jy))

       call thetaae(t1000(ix,jy),td1000,100000._jprb,tae1000)

       call thetaae(t850(ix,jy),td850,85000._jprb,tae850)

       call thetaae(t700(ix,jy),td700,70000._jprb,tae700)

       call thetaae(t500(ix,jy),td500,50000._jprb,tae500)

       k_index = t850(ix,jy) - t500(ix,jy) + td850 + td700 - t700(ix,jy) - 273.15_jprb

       ko_index = -(tae1000 + tae850 - tae700 - tae500)*0.5_jprb

       hh_index = MIN(80._jprb,MAX(0._jprb,k_index*(20._jprb-ko_index)/12.5_jprb))

       prob(ix,jy) = 100._jprb*2.2_jprb*( (hh_index*0.01_jprb)**3.8_jprb )

       prob(ix,jy) = 0.01*(prob(ix,jy)*climfact + (1._jprb-climfact)*climt)

    ENDDO

 ENDDO

 allfld(:,:,par_ind) = prob(:,:)

 RETURN

END SUBROUTINE probts
