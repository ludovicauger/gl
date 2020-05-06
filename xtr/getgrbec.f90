SUBROUTINE GETGRBEC(gid,nlev,toplev,nx,ny,                     &
                    fis,ps,t,q,u,v,ts,                         &
                    t2m,td2m,rh2m,u10m,v10m,accprt,tmin,tmax,  &
                    gust,gust1h,sn,pmslp,ntotal,mask,land_limit, &
                    lc,cb,vis,                                 &
                    fip,tp,qp,rhp,up,vp,                       &
                    pres_t,nlev_t,err_ind,                     &
                    found_any_plev,found_any_mlev)
!

      USE glkind,           ONLY : jpim,jprb
      USE typez,            ONLY : grib_api_key
      USE grib_api_list,    ONLY : glist, init_grib_api_key,soft_check_key
      USE namelist_control, ONLY : printlev
      USE grib_api, ONLY : grib_close_file,grib_index_release

      IMPLICIT NONE
!
!-------------------------------------------------------------------
!
!    0.1  INPUT AND OUTPUT PARAMETERS
!
      INTEGER(KIND=jpim), INTENT(INOUT) ::  gid
      INTEGER(KIND=jpim) nlev,nx,ny,nlev_t,toplev
      REAL(KIND=jprb) fis(nx*ny),         ps(nx*ny),         &
             t(nx*ny,toplev:nlev),     q(nx*ny,toplev:nlev), &
             u(nx*ny,toplev:nlev),     v(nx*ny,toplev:nlev), &
           fip(nx*ny,nlev_t),  tp(nx*ny,nlev_t),             &
            qp(nx*ny,nlev_t), rhp(nx*ny,nlev_t),             &
            up(nx*ny,nlev_t),  vp(nx*ny,nlev_t),             &
        pres_t(nlev_t),                                      &
            ts(nx*ny),                                       &
            lc(nx*ny),                                       &
            cb(nx*ny),                                       &
           vis(nx*ny),                                       &
           t2m(nx,ny),  td2m(nx,ny),  rh2m(nx,ny),           &
          u10m(nx*ny),       v10m(nx*ny),                    &
        accprt(nx*ny),     accprc(nx*ny),                    &
          tmin(nx*ny),    tmax(nx*ny),                       &
            sn(nx*ny),     gust(nx*ny),    gust1h(nx*ny),      &
            pmslp(nx*ny),     ntotal(nx*ny),fmask(nx*ny)        
      REAL(KIND=jprb) land_limit,err_ind

      INTEGER(KIND=jpim) ii,jj

      LOGICAL mask(nx*ny)
      LOGICAL found_any_plev, found_any_mlev


!-----------------------------------------------------------------------
!
!    0.3  LOCAL DECLARATIONS
!
      INTEGER(KIND=jpim) ilev
      REAL(KIND=jprb)    ZT2C, ZTD2C, ENUM, EDEN

      TYPE(grib_api_key)  :: key

!
!-----------------------------------------------------------------------

      CALL init_grib_api_key(key)

!
!
!*     5.0  Read fis and lnps first
!
!*             5.1  READ FIS
!

    IF ( ANY ( ABS (fis - err_ind) < 1.e-6_jprb) ) THEN
      key%levtype   = 'hybrid'
      key%shortname = 'z'
      key%level     = 1
      key%tri       = 0
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey,.FALSE.)
      IF ( key%pos == -1 ) THEN
        key%tri       = 1
        CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey,.FALSE.)
      ENDIF
      IF ( key%pos == -1 ) THEN
        key%levtype   = 'surface'
        key%shortname = 'z'
        key%level     = 0
        key%tri       = 0
        CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey,.FALSE.)
      ENDIF
      IF ( key%pos == -1 ) THEN
        key%tri       = 1
        CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey,.FALSE.)
        fis = err_ind
      ENDIF
 
      IF ( key%pos > 0 ) THEN
        key = glist(gid)%key(key%pos)
        CALL gread(gid,nx,ny,key,fis)
      ENDIF
    ENDIF

    key%tri = 0
!
!
!*             5.2  READ PS
!
    IF ( ANY ( ABS (ps - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'hybrid'
      key%shortname = 'lnsp'
      key%level     = 1
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      IF ( key%pos == -1 ) THEN
        ps = err_ind
      ELSE
        key = glist(gid)%key(key%pos)
        CALL gread(gid,nx,ny,key,ps)
        IF (MAXVAL(ps) < 100._jprb ) ps = EXP(ps)
      ENDIF
    ENDIF
!
!
! First try to read pressure level data if not already done
!

      IF ( .not. found_any_mlev .and. .not. found_any_plev ) THEN  

        key%levtype   = 'isobaricInhPa'
        DO ilev=1,nlev_t

          key%level = pres_t(ilev)

          !
          ! Temperature
          !

          key%shortname = 't'
          CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
          CALL gread(gid,nx,ny,key,tp(:,ilev))
          IF ( key%pos == -1 ) tp(:,ilev) = err_ind
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

          !
          ! Specific humidity
          !

          key%shortname = 'q'
          CALL gread(gid,nx,ny,key,qp(:,ilev))
          IF ( key%pos == -1 ) qp(:,ilev) = err_ind
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )


          !
          ! Relative humidity
          !

          key%shortname = 'r'
          CALL gread(gid,nx,ny,key,rhp(:,ilev))
          IF ( key%pos == -1 ) THEN 
            rhp(:,ilev) = err_ind
          ELSE
            rhp(:,ilev) = rhp(:,ilev)/100._jprb 
          ENDIF
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

          !
          ! U-component
          !

          key%shortname = 'u'
          CALL gread(gid,nx,ny,key,up(:,ilev))
          IF ( key%pos == -1 ) up(:,ilev) = err_ind
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

          !
          ! V-component
          !

          key%shortname = 'v'
          CALL gread(gid,nx,ny,key,vp(:,ilev))
          IF ( key%pos == -1 ) vp(:,ilev) = err_ind
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

          !
          ! Geopotential
          !

          key%shortname = 'z'
          CALL gread(gid,nx,ny,key,fip(:,ilev))
          IF ( key%pos == -1 ) fip(:,ilev) = err_ind
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

        ENDDO

      ENDIF

!
!
!*              5.3  Try to read model level fields
!
      IF ( .NOT. found_any_plev .and. .NOT. found_any_mlev) THEN

        key%levtype   = 'hybrid'
        DO ilev=toplev,nlev
           key%level = ilev
!
!
!*                5.3.3  TEMPERATURE
!
           key%shortname = 't'
           CALL gread(gid,nx,ny,key,T(:,ilev))
           IF ( key%pos == -1 ) T(:,ilev) = err_ind 
           found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
!
!
!*                5.3.4  HUMIDITY
!
           key%shortname = 'q'
           CALL gread(gid,nx,ny,key,Q(:,ilev))
           IF ( key%pos == -1 ) Q(:,ilev) = err_ind 
           found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
!
!
!*                5.3.3  U COMPONENT
!
           key%shortname = 'u'
           CALL gread(gid,nx,ny,key,U(:,ilev))
           IF ( key%pos == -1 ) U(:,ilev) = err_ind 
           found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
!
!
!*                5.3.4  V COMPONENT
!
           key%shortname = 'v'
           CALL gread(gid,nx,ny,key,V(:,ilev))
           IF ( key%pos == -1 ) V(:,ilev) = err_ind 
           found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
!

        ENDDO

      ENDIF

!
!     Read other surface parameters
!

!
!*             5.4  2 metre temperature
!
    IF ( ANY ( ABS (t2m - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = '2t'
      key%level     = 0
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      CALL gread(gid,nx,ny,key,t2m)
      IF ( key%pos == -1 ) t2m = err_ind
    ENDIF
!
!
!*             5.5  2 metre dew point temperature
!
    IF ( ANY ( ABS (td2m - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = '2d'
      key%level     = 0
      CALL gread(gid,nx,ny,key,TD2M)
      IF ( key%pos == -1 ) THEN
        td2m = err_ind
      ELSE

       ! Convert dewpoint to relative humidity (0 to 1)

       DO II=1,nx
        DO JJ=1,ny

         ZT2C  = T2M(II,JJ)  - 273.15_jprb
         ZTD2C = TD2M(II,JJ) - 273.15_jprb

         ENUM=610.78_jprb * exp((17.27_jprb*ZTD2C)/(237.3_jprb+ZTD2C))
         EDEN=6.112_jprb  * exp((17.67_jprb*ZT2C)/(243.5_jprb+ZT2C))

         RH2M(II,JJ) = ENUM/(EDEN*100._jprb)

        END DO
       END DO

      ENDIF
    ENDIF

!
!*             5.6  10 metre u wind component
!
    IF ( ANY ( ABS (u10m - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = '10u'
      key%level     = 0
      CALL gread(gid,nx,ny,key,U10M)
      IF ( key%pos == -1 ) u10m = err_ind
    ENDIF
!
!
!*             5.7  10 metre v wind component
!
    IF ( ANY ( ABS (v10m - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = '10v'
      key%level     = 0
      CALL gread(gid,nx,ny,key,v10m)
      IF ( key%pos == -1 ) v10m = err_ind
    ENDIF
!
!
!*             5.8  total precipitation
!
    IF ( ANY ( ABS (accprt - err_ind) < 1.e-6_jprb)) THEN

      key%levtype   = 'surface'
      key%shortname = 'tp'
      key%level     = 0
      CALL gread(gid,nx,ny,key,accprt)

      IF ( key%pos == -1 ) THEN
!
!        Try instead large scale + convective precipitation
!
         key%levtype   = 'surface'
         key%shortname = 'lsp'
         key%level     = 0
         CALL gread(gid,nx,ny,key,accprt)

         IF ( key%pos /= -1 ) THEN

           key%levtype   = 'surface'
           key%shortname = 'cp'
           key%level     = 0
           CALL gread(gid,nx,ny,key,accprc)
           IF ( key%pos /= -1 ) THEN
             accprt = accprt + accprc
           ELSE
             accprt = err_ind
           ENDIF
         ELSE
             accprt = err_ind
         ENDIF
      ENDIF

    ENDIF
!
!
!*             5.10  surface temperature
!
    IF ( ANY ( ABS (ts - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = 'skt'
      key%level     = 0
      CALL gread(gid,nx,ny,key,ts)
      IF ( key%pos == -1 ) ts = err_ind
    ENDIF

!*             5.11  MSLP
!
    IF ( ANY ( ABS (pmslp - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = 'msl'
      key%level     = 0
      CALL gread(gid,nx,ny,key,pmslp)
      IF ( key%pos == -1 ) pmslp = err_ind
    ENDIF

!     Snow

    IF ( ANY ( ABS (sn - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = 'sd'
      key%level     = 0
      CALL gread(gid,nx,ny,key,sn)
      IF ( key%pos == -1 ) sn = err_ind
    ENDIF

!     Total cloud cover

    IF ( ANY ( ABS (ntotal - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = 'tcc'
      key%level     = 0
      CALL gread(gid,nx,ny,key,ntotal)
      IF ( key%pos == -1 ) ntotal = err_ind
    ENDIF

!     Low cloud cover

    IF ( ANY ( ABS (lc - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = 'lcc'
      key%level     = 0
      CALL gread(gid,nx,ny,key,lc)
      IF ( key%pos == -1 ) lc = err_ind
    ENDIF

!     Cloud base ( aka ceiling )

    IF ( ALL ( ABS (cb - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = 'ceil'
      key%level     = 0
      key%tri       = -1
      key%pdtn      = -1
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      IF ( key%pos == -1 ) THEN
        cb = err_ind
      ELSE
        CALL gread(gid,nx,ny,key,cb)
      ENDIF
    ENDIF

!     Visibility

    IF ( ALL ( ABS (vis - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = 'vis'
      key%level     = 0
      key%tri       = -1
      key%pdtn      = -1
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      IF ( key%pos == -1 ) THEN
        vis = err_ind
      ELSE
        CALL gread(gid,nx,ny,key,vis)
      ENDIF
    ENDIF

!     READ LSM
!     LSM only available at analysis time

      key%levtype   = 'surface'
      key%shortname = 'lsm'
      key%level     = 0
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      IF ( key%pos == -1 ) then
         mask = .TRUE.
         print *,' LAND/SEA MASK NOT FOUND, set MASK .true.'
      ELSE
         CALL gread(gid,nx,ny,key,fmask)
         key = glist(gid)%key(key%pos)
         MASK = (fmask >= land_limit )
         print *,' DEFINED LAND LIMIT USED: ',land_limit
      ENDIF

!     Wind gust, last 10 min

    IF ( ANY ( ABS (gust - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = 'i10fg'
      key%level     = 0
      key%tri       = 0
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      IF ( key%pos /= -1 ) THEN
        key = glist(gid)%key(key%pos)
        CALL gread(gid,nx,ny,key,gust)
      ELSE
         gust = err_ind
      ENDIF
    ENDIF

!     Wind gust, last hour

    IF ( ANY ( ABS (gust1h - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = '10fg'
      key%level     = 0
      key%tri       = 2
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      IF ( key%pos /= -1 ) THEN
        key = glist(gid)%key(key%pos)
        CALL gread(gid,nx,ny,key,gust1h)
      ELSE
        gust1h = err_ind
      ENDIF
    ENDIF

!     Minimum temperature at 2 metres since last 3 hours

    IF ( ANY ( ABS (tmin - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = 'mn2t3'
      key%level     = 0
      key%tri       = 2
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      IF ( key%pos == -1 ) THEN
        key%shortname = 'mn2t'
        CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      ENDIF
      CALL gread(gid,nx,ny,key,tmax)
      IF ( key%pos /= -1 ) THEN
        key = glist(gid)%key(key%pos)
        CALL gread(gid,nx,ny,key,tmin)
      ELSE
        tmin = err_ind
      ENDIF
    ENDIF

!     Maximum temperature at 2 metres since last 3 hours

    IF ( ANY ( ABS (tmax - err_ind) < 1.e-6_jprb)) THEN
      key%levtype   = 'surface'
      key%shortname = 'mx2t3'
      key%level     = 0
      key%tri       = 2
      CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      IF ( key%pos == -1 ) THEN
        key%shortname = 'mx2t'
        CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
      ENDIF
      CALL gread(gid,nx,ny,key,tmax)
      IF ( key%pos /= -1 ) THEN
        key = glist(gid)%key(key%pos)
        CALL gread(gid,nx,ny,key,tmax)
      ELSE
        tmax = err_ind
      ENDIF
    ENDIF
!
!
!-----------------------------------------------------------------------
!
!*      6.0 CLOSE THE FIELD DATA BASE FILE
!
      CALL grib_close_file(glist(gid)%unit)
      CALL grib_index_release(glist(gid)%idx)
!
!-----------------------------------------------------------------------
!

      RETURN
END SUBROUTINE GETGRBEC
