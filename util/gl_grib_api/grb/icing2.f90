SUBROUTINE icing2(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate maximum icing index based on icegrowth on a cylinder
 ! using all cloud species
 !
 ! Esbjorn Olsson SMHI, nov 2013

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : soft_check_key,init_grib_api_key
 USE konstants,        ONLY : tzero,p => pfull,zz,pi

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),      INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),          INTENT(IN   ) :: geo
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk,lev1,lev2,j,ii
 INTEGER(KIND=jpim) :: numnull,levs(3)


 REAL(KIND=jprb) :: Dstart, dt, ice_start, rho_it_start, weps, lwc, Nd, ff, ice_diam, ice_growth
 REAL(KIND=jprb) :: xccr, xccs, xccg, xcxs, xcxg, zfact_nucl, xalpi, xbetai, xgami, xalpw, &
                    xbetaw, xgamw, xmd, xmv, xtt, xnu10, xnu20, xalpha1, xalpha2, xbeta1, xbeta2, &
                    pcit, zcit, zzw, zssi, zusw,pl,xthick,diffs(-1:1)
 REAL(KIND=jprb) :: lamdar, lamdas, lamdag,heights(3)

 LOGICAL :: lsnow

 REAL(KIND=jprb)    :: &
                  icingind(geo%nlon,geo%nlat)


 REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:,:)  :: rho,t,snow,graupel,rain,cw,ci,q

 TYPE(grib_api_key) :: key

 !
 ! ---------------------------------------------------------------------------
 !

 xccr = 8.e6_jprb
 xccs = 5.0_jprb
 xccg = 5.e5_jprb
 xcxs = 1.0_jprb
 xcxg = -0.5_jprb
 zfact_nucl = 1.0_jprb
 xalpi = 0.3262E+02_jprb
 xbetai = 0.6295E+04_jprb
 xgami = 0.5631_jprb
 xalpw = 0.6022E+02_jprb
 xbetaw = 0.6822E+04_jprb
 xgamw = 0.5139E+01_jprb
 xmd = 0.2896E-01_jprb
 xmv = 0.1802E-01_jprb
 xtt = 0.2732E+03_jprb
 xnu10 = 50._jprb*zfact_nucl
 xnu20 = 1000._jprb*zfact_nucl
 xalpha1 = 4.5_jprb
 xalpha2 = 12.96_jprb
 xbeta1 = 0.6_jprb
 xbeta2 = 0.639_jprb

 xthick = 500._JPRB/pi*atan(readkey(par_ind)%level/300._JPRB)
 heights(1) = readkey(par_ind)%level-xthick
 heights(2) = readkey(par_ind)%level
 heights(3) = readkey(par_ind)%level+xthick

 levs=0
 DO i=1,3
  DO j=1,geo%nlev
   levs(i)=j
   IF ( zz(1,1,j) <= heights(i) ) EXIT
  ENDDO
 
  levs(i)=MAX(2,levs(i))
  levs(i)=MIN(levs(i),geo%nlev-1)

  DO ii=-1,1
   diffs(ii) = SUM(ABS(zz(:,:,levs(i)+ii)-heights(i)))
  ENDDO

  levs(i) = TRANSFER(MINLOC(diffs),i)+levs(i)-2
 
 ENDDO

 lev1=levs(1)
 lev2=levs(3)

 ALLOCATE(rho(geo%nlon,geo%nlat,lev2:lev1), &
           cw(geo%nlon,geo%nlat,lev2:lev1), &
         rain(geo%nlon,geo%nlat,lev2:lev1), &
           ci(geo%nlon,geo%nlat,lev2:lev1), &
         snow(geo%nlon,geo%nlat,lev2:lev1), &
      graupel(geo%nlon,geo%nlat,lev2:lev1), &
            t(geo%nlon,geo%nlat,lev2:lev1), &
            q(geo%nlon,geo%nlat,lev2:lev1) )


 CALL init_grib_api_key(key)

 key%levtype = 'hybrid'
 key%tri     = 0

 DO i = lev2,lev1

    key%level = i

    key%shortname = 'cwat_cond'
    CALL soft_check_key(key,readkey,nreadkey)
    cw(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 'ciwc_cond'
    CALL soft_check_key(key,readkey,nreadkey)
    ci(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 'rain_cond'
    CALL soft_check_key(key,readkey,nreadkey)
    rain(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 'snow_cond'
    CALL soft_check_key(key,readkey,nreadkey)
    snow(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 'grpl_cond'
    CALL soft_check_key(key,readkey,nreadkey)
    graupel(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 't'
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 'q'
    CALL soft_check_key(key,readkey,nreadkey)
    q(:,:,i) = allfld(:,:,key%pos)

 ENDDO

 do jk = lev2,lev1
    rho(:,:,jk) = p(:,:,jk)/(t(:,:,jk) * 287._jprb)
 enddo

 icingind(:,:) = 0._jprb

 t = t - tzero

 WHERE(cw      < 1.e-10_jprb ) cw = 0.0_jprb
 WHERE(ci      < 1.e-10_jprb ) ci = 0.0_jprb
 WHERE(rain    < 1.e-10_jprb ) rain = 0.0_jprb
 WHERE(snow    < 1.e-10_jprb ) snow = 0.0_jprb
 WHERE(graupel < 1.e-10_jprb ) graupel = 0.0_jprb

 Dstart = 0.15_jprb
 dt = 3600._jprb
 weps = 1.e-8_jprb
 ff = 92._jprb ! 175 knots

 numnull = 0

 DO jk = lev2,lev1
 
    DO jy = 1,geo%nlat

       DO jx = 1,geo%nlon

          pl = p(jx,jy,jk) *0.01_jprb

          IF (t(jx,jy,jk) < 0._jprb) THEN

             ice_start = 0._jprb
             rho_it_start = 100._jprb
             ice_diam = Dstart

             lwc = rho(jx,jy,jk)*1000._jprb*cw(jx,jy,jk)

             IF( lwc > 0._jprb)THEN
                
                !WRITE(*,'(f6.1,4f6.3)')t(jx,jy,jk),cw(jx,jy,jk)*1000.,ci(jx,jy,jk)*1000., &
                !        rain(jx,jy,jk)*1000.,snow(jx,jy,jk)*1000.
                Nd = 100._jprb
                lsnow = .FALSE.

                CALL icemass(lwc,t(jx,jy,jk),pl,ff,dt,Nd,Dstart,rho_it_start,ice_start, &
                     ice_diam,lsnow,numnull)

             ENDIF

             lwc = rho(jx,jy,jk)*1000._jprb*rain(jx,jy,jk)

             IF( lwc > 0._jprb)THEN
                
                CALL lamda_r(rain(jx,jy,jk),rho(jx,jy,jk),lamdar)
                Nd = xccr*lamdar**(-1)
                Nd = Nd * 1.e-6_jprb
                lsnow = .FALSE.

                CALL icemass(lwc,t(jx,jy,jk),pl,ff,dt,Nd,Dstart,rho_it_start,ice_start, &
                     ice_diam,lsnow,numnull)

             ENDIF

             lwc = rho(jx,jy,jk)*1000._jprb*ci(jx,jy,jk)

             IF( lwc > 0._jprb .AND. (cw(jx,jy,jk) > 0._jprb .OR. rain(jx,jy,jk) > 0._jprb) )THEN
                
                pcit = 0._jprb

                zcit = pcit

                zzw = EXP( xalpi - xbetai/(t(jx,jy,jk)+xtt) - xgami*LOG((t(jx,jy,jk)+xtt)) )
                zssi = q(jx,jy,jk)*( pl*100._jprb-zzw ) / ( (xmv/xmd) * zzw ) - 1._jprb
                zusw = EXP( xalpw - xbetaw/(t(jx,jy,jk)+xtt) - xgamw*LOG((t(jx,jy,jk)+xtt)) )
       
                zzw = 0._jprb
                zssi = MIN( zssi, zusw )

                IF( (t(jx,jy,jk) < -5.0_jprb) .AND. (zssi > 0._jprb) ) THEN      
                   zzw = xnu20*EXP( xalpha2*zssi-xbeta2 )
                END IF

                IF( (t(jx,jy,jk) <= -2.0_jprb) .AND. (t(jx,jy,jk) >= -5.0_jprb) &
                     .AND. (zssi > 0.0) ) THEN
                   zzw = MAX( xnu20*EXP(-xbeta2), xnu10*EXP(-xbeta1*(t(jx,jy,jk)) )* &
                        ( zssi/zusw )**xalpha1 )
                END IF

                zzw = zzw - zcit

                IF ( zzw > 0.0 ) THEN
                   zzw = MIN(zzw,50E3_jprb)
                   zzw = MAX( zzw + zcit, zcit )
                   pcit = zzw
                END IF

                Nd = pcit * 1.e-6_jprb
                Nd = MAX(Nd,1.e-4_jprb)
                IF(Nd == 0._jprb)Nd = 1.e-2_jprb

                lsnow = .TRUE.

                CALL icemass(lwc,t(jx,jy,jk),pl,ff,dt,Nd,Dstart,rho_it_start,ice_start, &
                     ice_diam,lsnow,numnull)

             ENDIF

             lwc = rho(jx,jy,jk)*1000._jprb*snow(jx,jy,jk)

             IF( lwc > 0._jprb .AND. (cw(jx,jy,jk) > 0._jprb .OR. rain(jx,jy,jk) > 0._jprb))THEN
                
                CALL lamda_s(snow(jx,jy,jk),rho(jx,jy,jk),lamdas)
                Nd = xccs*lamdas**xcxs
                Nd = Nd * 1.e-6_jprb
                Nd = MAX(Nd,5.e-2_jprb)
                lsnow = .TRUE.

                CALL icemass(lwc,t(jx,jy,jk),pl,ff,dt,Nd,Dstart,rho_it_start,ice_start, &
                     ice_diam,lsnow,numnull)

             ENDIF

             lwc = rho(jx,jy,jk)*1000._jprb*graupel(jx,jy,jk)

             IF( lwc > 0._jprb .AND. (cw(jx,jy,jk) > 0._jprb .OR. rain(jx,jy,jk) > 0._jprb) )THEN
                
                CALL lamda_g(graupel(jx,jy,jk),rho(jx,jy,jk),lamdag)
                Nd = xccg*lamdag**xcxg
                Nd = Nd * 1.e-6_jprb
                Nd = MAX(Nd,5.e-2_jprb)
                lsnow = .TRUE.

                CALL icemass(lwc,t(jx,jy,jk),pl,ff,dt,Nd,Dstart,rho_it_start,ice_start, &
                     ice_diam,lsnow,numnull)

             ENDIF

             ice_growth = ice_diam - Dstart

             IF (ice_growth > 0.001_jprb .AND. icingind(jx,jy).LT.0.5_jprb) THEN
                icingind(jx,jy) = 1._jprb
             ENDIF
             IF (ice_growth > 0.00625_jprb .AND. icingind(jx,jy).LT.1.5_jprb) THEN
                icingind(jx,jy) = 2._jprb
             ENDIF
             IF (ice_growth > 0.025_jprb .AND. icingind(jx,jy).LT.2.5_jprb) THEN
                icingind(jx,jy) = 3._jprb
             ENDIF
             IF (ice_growth > 0.075_jprb .AND. icingind(jx,jy).LT.3.5_jprb) THEN
                icingind(jx,jy) = 4._jprb
             ENDIF

          ENDIF

       ENDDO
       
    ENDDO

 ENDDO

 allfld(:,:,par_ind) = icingind(:,:)

 DEALLOCATE(rho,t,snow,graupel,rain,cw,ci,q)

 RETURN

END SUBROUTINE icing2
