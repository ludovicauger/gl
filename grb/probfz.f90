SUBROUTINE probfz(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate probability of freezing rain
 !
 ! Esbjörn Olsson SMHI 2013, based on algorithm from Karl-Ivar Ivarsson SMHI
 ! 

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: ihh, ix, jy

 REAL(KIND=jprb) :: climfact, climt, q, qsat, p, eps, tiw, wgt, probuu

 REAL(KIND=jprb)    :: t850(geo%nlon,geo%nlat),                 &
                       rh850(geo%nlon,geo%nlat),                &
                       ts(geo%nlon,geo%nlat),                   &
                       prob(geo%nlon,geo%nlat)


 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 !

 write(*,*)'in to probfz, ppp= ',readkey(par_ind)%ppp

 p = 85000._jprb
 eps = 0.1_jprb
 wgt = 0.4_jprb

 key%ggg=253

 key%ppp = 011
 key%lll = 850
 key%ttt = 100
 key%tri = 000  
 CALL soft_check_key(key,readkey,nreadkey)
 t850 = allfld(:,:,key%pos)

 key%ppp = 052
 key%lll = 850
 key%ttt = 100
 key%tri = 000  
 CALL soft_check_key(key,readkey,nreadkey)
 rh850 = allfld(:,:,key%pos)

 key%ppp = 011
 key%lll = 000
 key%ttt = 105
 key%tri = 000  
 CALL soft_check_key(key,readkey,nreadkey)
 ts = allfld(:,:,key%pos)

 ihh = key%hh
 ihh = ihh + key%ff
 ihh = MOD(ihh,24)

 climfact = SQRT(24._jprb/MAX(24._jprb,REAL(key%ff)))

 CALL clim(key%mm,ihh,1,climt)

 DO jy = 1,geo%nlat

    DO ix = 1,geo%nlon

       CALL qsatw(p,t850(ix,jy),qsat)

       q = rh850(ix,jy)*qsat

       CALL twet(p,t850(ix,jy),q,eps,tiw)

       CALL probu(tiw,wgt,ts(ix,jy),probuu)

       prob(ix,jy) = 0.01*(probuu*climfact + (1._jprb-climfact)*climt)

    ENDDO

 ENDDO

 IF(readkey(par_ind)%ppp == 58)THEN

    allfld(:,:,par_ind) = prob(:,:)

 ENDIF

 RETURN

END SUBROUTINE probfz
