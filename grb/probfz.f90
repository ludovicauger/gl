SUBROUTINE probfz(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate probability of freezing rain
 !
 ! Esbjörn Olsson SMHI 2013, based on algorithm from Karl-Ivar Ivarsson SMHI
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

 REAL(KIND=jprb) :: climfact, climt, q, qsat, p, eps, tiw, wgt, probuu

 REAL(KIND=jprb)    ::  t850(geo%nlon,geo%nlat),  &
                       rh850(geo%nlon,geo%nlat),  &
                          ts(geo%nlon,geo%nlat),  &
                        prob(geo%nlon,geo%nlat)


 TYPE(grib_api_key)  :: key

 
 ! ---------------------------------------------------------------------------

 !

 write(*,*)'in to probfz, shortname= ',readkey(par_ind)%shortname

 p = 85000._jprb
 eps = 0.1_jprb
 wgt = 0.4_jprb

 key%tri = 000  

 key%shortname = 't'
 key%level = 850
 key%levtype = 'isobaricInhPa'
 CALL soft_check_key(key,readkey,nreadkey)
 t850 = allfld(:,:,key%pos)

 key%shortname = 'r'
 key%level = 850
 key%levtype = 'isobaricInhPa'
 CALL soft_check_key(key,readkey,nreadkey)
 rh850 = allfld(:,:,key%pos)

 key%shortname = 't'
 key%level = 000
 key%levtype = 'heightAboveGround'
 CALL soft_check_key(key,readkey,nreadkey)
 ts = allfld(:,:,key%pos)

 ihh = key%time/10000
 ! This assumes endstep is in hours which may not be the case
 CALL ABORT
 ihh = ihh + key%endstep
 ihh = MOD(ihh,24)
 imm = MOD(key%date/100,100)

 climfact = SQRT(24._jprb/MAX(24._jprb,REAL(key%endstep,jprb)))

 CALL clim(imm,ihh,1,climt)

 DO jy = 1,geo%nlat

    DO ix = 1,geo%nlon

       CALL qsatw(p,t850(ix,jy),qsat)

       q = rh850(ix,jy)*qsat

       CALL twet(p,t850(ix,jy),q,eps,tiw)

       CALL probu(tiw,wgt,ts(ix,jy),probuu)

       prob(ix,jy) = 0.01*(probuu*climfact + (1._jprb-climfact)*climt)

    ENDDO

 ENDDO

 IF(readkey(par_ind)%shortname == 'ciwc_cond')THEN

    allfld(:,:,par_ind) = prob(:,:)

 ENDIF

 RETURN

END SUBROUTINE probfz
