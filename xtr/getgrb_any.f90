SUBROUTINE getgrb_any(gid,nlev,nlon,nlat, &
     toplev,                              &
     fis,ps,pmsl,                         &
     ts,ts_t,t2m,q2m,rh2m,                &
     u10m,v10m,                           &
     accprt,ntotal,vis,                   &
     tmin,tmax,gust,gus1,wmax,            &
     mask,land_limit,                     &
     grad,dni,lwavr,swavr,                &
     nswrs,nlwrs,csnsw,csnlw,               &
     t,q,u,v,                             &
     fip,tp,qp,rhp,up,vp,                 &
     pres_t,nlev_t,                       &
     err_ind,                             &
     found_any_plev,                      &
     found_any_mlev,                      &
     lprintrad)

  ! 
  ! Read pressure of model level data for verification
  ! Ulf Andrae, SMHI, 2007-2016
  !

  USE glkind,           ONLY : jpim,jprb
  USE typez,            ONLY : grib_api_key
  USE grib_api_list,    ONLY : glist,soft_check_key
  USE grib_api, ONLY : grib_close_file,grib_index_release

  IMPLICIT NONE

  !
  ! Input/output
  !

  INTEGER(KIND=jpim), INTENT(IN ) :: gid,nlev,nlon,nlat
  INTEGER(KIND=jpim), INTENT(IN) :: nlev_t,toplev

  REAL(KIND=jprb),    INTENT(OUT) ::                          &
       ! 2D
       fis(nlon,nlat),     &
       ps(nlon,nlat),     &
       pmsl(nlon,nlat),     &
       ts(nlon,nlat),     &
       ts_t(nlon,nlat),     &
       t2m(nlon,nlat),     &
       q2m(nlon,nlat),     &
       rh2m(nlon,nlat),     &
       u10m(nlon,nlat),     &
       v10m(nlon,nlat),     &
       accprt(nlon,nlat),     &
       vis(nlon,nlat),     &
       ntotal(nlon,nlat),     &
       tmin(nlon,nlat),     &
       tmax(nlon,nlat),     &
       gust(nlon,nlat),     &
       gus1(nlon,nlat),     &
       wmax(nlon,nlat),     &
       grad(nlon,nlat),     &
       dni(nlon,nlat),      &
       lwavr(nlon,nlat),    &
       swavr(nlon,nlat),    &
       nswrs(nlon,nlat),    &
       nlwrs(nlon,nlat),    &
       csnsw(nlon,nlat),     &
       csnlw(nlon,nlat)
  REAL(KIND=jprb), TARGET,    INTENT(OUT) :: &
       up(nlon,nlat,nlev_t),&
       vp(nlon,nlat,nlev_t),&
       tp(nlon,nlat,nlev_t),&
       qp(nlon,nlat,nlev_t),&
       fip(nlon,nlat,nlev_t),&
       rhp(nlon,nlat,nlev_t),&
       t(nlon,nlat,toplev:nlev),&
       q(nlon,nlat,toplev:nlev),&
       u(nlon,nlat,toplev:nlev),&
       v(nlon,nlat,toplev:nlev)
  REAL(KIND=jprb), TARGET :: tcc(nlon,nlat,toplev:nlev)

  REAL(KIND=jprb)   , INTENT(IN) :: pres_t(nlev_t)
  REAL(KIND=jprb)   , INTENT(IN) :: err_ind,land_limit
  REAL(KIND=jprb), POINTER :: fpoint(:,:) => NULL()
  LOGICAL, INTENT(OUT) :: found_any_plev
  LOGICAL, INTENT(OUT) :: mask(nlon,nlat)
  LOGICAL, INTENT(INOUT)  :: found_any_mlev
  LOGICAL :: lprintrad
 
  !
  ! Local
  !

  INTEGER(KIND=jpim),PARAMETER :: ntyp = 5

  INTEGER(KIND=jpim) :: ilev,ityp,ipar
  REAL(KIND=jprb) :: accprc(nlon,nlat),    &
       twork(nlon,nlat,ntyp),                  &
       fwork(nlon,nlat,ntyp),work(nlon,nlat)

  TYPE(grib_api_key)  :: key
  !
  ! -----------------------------------------------------------------------
  !

  !
  ! Copy time information from the first record
  !

  key = glist(gid)%key(2)
  key%pid = -1 
  key%tri = 0


  !
  ! First try to read pressure level data if not already done
  !

  found_any_plev = .FALSE.

  IF ( .not. found_any_mlev ) THEN  

    key%levtype = 'isobaricInhPa'
    DO ilev=1,nlev_t

      key%level = NINT(pres_t(ilev))
      DO ipar=1,6

        SELECT CASE(ipar)
          CASE(1)
           fpoint => tp(:,:,ilev)
           key%shortname = 't'
          CASE(2)
           key%shortname = 'q'
           fpoint => qp(:,:,ilev)
          CASE(3)
           key%shortname = 'u'
           fpoint => up(:,:,ilev)
          CASE(4)
           key%shortname = 'v'
           fpoint => vp(:,:,ilev)
          CASE(5)
           key%shortname = 'z'
           fpoint => fip(:,:,ilev)
          CASE(6)
           key%shortname = 'rh'
           fpoint => rhp(:,:,ilev)
        END SELECT

        CALL gread(gid,nlon,nlat,key,fpoint)
        IF ( key%pos == -1 ) fpoint(:,:) = err_ind
        found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

      ENDDO
    ENDDO

  END IF

  IF ( .NOT. found_any_plev .and. .NOT. found_any_mlev) THEN

     !
     ! Try to read model level data
     !

     found_any_plev = .FALSE.

     key%levtype = 'hybrid'
     LEV_LOOP : DO ilev=toplev,nlev

       key%level = ilev
       DO ipar=1,5
         SELECT CASE(ipar)
          CASE(1)
           fpoint => t(:,:,ilev)
           key%shortname = 't'
          CASE(2)
           key%shortname = 'q'
           fpoint => q(:,:,ilev)
          CASE(3)
           key%shortname = 'u'
           fpoint => u(:,:,ilev)
          CASE(4)
           key%shortname = 'v'
           fpoint => v(:,:,ilev)
          CASE(5)
           key%shortname = 'tcc'
           fpoint => tcc(:,:,ilev)
         END SELECT

         CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey,.TRUE.)
         CALL gread(gid,nlon,nlat,key,fpoint)
         IF ( key%pos == -1 ) THEN
          WRITE(6,*)'No model level data found in getfa'
          found_any_mlev = .FALSE.
          EXIT LEV_LOOP
         ENDIF
       ENDDO
     ENDDO LEV_LOOP
  ENDIF

  ! 
  ! Read the surface data 
  ! 

  !
  ! Orography
  ! 
  if ( any ( abs (fis(:,:) - err_ind) < 1.e-6_jprb)) then
     key%shortname = 'z'
     key%levtype   = 'heightAboveGround'
     key%level     = 0
     key%tri       = 0
     CALL gread(gid,nlon,nlat,key,fis)
     IF ( key%pos == -1 ) fis = err_ind
  end if
  !
  ! PMSL
  ! 
  if ( any ( abs (pmsl(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveSea'
     key%shortname = 'pres'
     key%level     = 0
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey) 
     CALL gread(gid,nlon,nlat,key,pmsl)
     IF ( key%pos == -1 ) pmsl = err_ind
  end if
  !
  ! Surface pressure
  ! 
  if ( any ( abs (ps(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'pres'
     key%level     = 0
     CALL gread(gid,nlon,nlat,key,ps)
     IF ( key%pos == -1 ) ps = err_ind
  end if
  !
  ! 2 metre temperature
  ! 
  if ( any ( abs (t2m(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'heightAboveGround'
     key%shortname = 'tland'
     key%level     = 2
     CALL gread(gid,nlon,nlat,key,t2m)
     IF ( key%pos == -1 ) THEN
        key%levtype   = 'heightAboveGround'
        key%shortname = 't'
        key%level     = 2
        CALL gread(gid,nlon,nlat,key,t2m)
     ENDIF
     IF ( key%pos == -1 ) THEN
        key%levtype   = 'heightAboveGround'
        key%shortname = '2t'
        key%level     = 2
        CALL gread(gid,nlon,nlat,key,t2m)
     ENDIF
     IF ( key%pos == -1 ) t2m = err_ind
  end if
  !
  ! 2 metre specific humidity, land tile
  ! 
  if ( any ( abs (q2m(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'qland'
     key%level     = 2
     CALL gread(gid,nlon,nlat,key,q2m)

     IF ( key%pos == -1 ) THEN
        key%levtype   = 'heightAboveGround'
        key%shortname = 'q'
        key%level     = 2
        CALL gread(gid,nlon,nlat,key,q2m)
     ENDIF
     IF ( key%pos == -1 ) q2m = err_ind
  end if
  !
  ! 2 metre relative humidity
  ! 
  if ( any ( abs (rh2m(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'heightAboveGround'
     key%shortname = 'r'
     key%level     = 2
     CALL gread(gid,nlon,nlat,key,rh2m)
     IF ( key%pos == -1 ) rh2m = err_ind
  end if
  !
  ! 10 metre U-component
  ! 
  if ( any ( abs (u10m(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'heightAboveGround'
     key%shortname = 'u'
     key%level = 010
     CALL gread(gid,nlon,nlat,key,u10m)
     IF ( key%pos == -1 ) u10m = err_ind
  end if
  !
  ! 10 metre V-component
  ! 
  if ( any ( abs (v10m(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'heightAboveGround'
     key%shortname = 'v'
     key%level = 010
     CALL gread(gid,nlon,nlat,key,v10m)
     IF ( key%pos == -1 ) v10m = err_ind
  end if
  !
  ! Total precipitation
  ! 
  IF ( any ( abs (accprt(:,:) - err_ind) < 1.e-6_jprb)) THEN
     key%levtype = 'heightAboveGround'
     key%shortname = 'tp'
     key%level     = 0
     key%tri       = 4
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,accprt)

     IF ( key%pos == -1 ) THEN

        !
        ! Large scale precipitation
        ! 

        key%levtype   = 'heightAboveGround'
        key%shortname = 'lsp'
        key%level     = 0
        CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
        CALL gread(gid,nlon,nlat,key,accprt)

        IF ( key%pos /= -1 ) THEN

           !
           ! Convective precipitation
           ! 

           key%levtype   = 'heightAboveGround'
           key%shortname = 'acpcp'
           key%level     = 0
           CALL gread(gid,nlon,nlat,key,accprc)

           IF ( key%pos == -1 ) THEN
              accprt = err_ind
           ELSE
              accprt = accprt + accprc
           ENDIF
        ELSE
           accprt = err_ind
        ENDIF

     ENDIF
  ENDIF  

  if ( lprintrad ) then
  !
  ! Global radiation flux
  !
  if ( any ( abs (grad(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'grad'
     key%level     = 0
     key%tri = 4
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,grad)

     IF ( key%pos == -1 ) grad = err_ind
  end if
  !
  ! Direct Normal Radiation
  !
  if ( any ( abs (dni(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'dni'
     key%level     = 0
     key%tri = 4
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,dni)

     IF ( key%pos == -1 ) dni = err_ind
  end if
  !
  ! Long wave radiation downwards
  !
  if ( any ( abs (lwavr(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'lwavr'
     key%level     = 0
     key%tri = 4
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,lwavr)

     IF ( key%pos == -1 ) lwavr = err_ind
  end if
  !
  ! Surf. direct (horizontal) downward SW irradiation
  !
  if ( any ( abs (swavr(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'swavr'
     key%level     = 0
     key%tri = 4
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,swavr)

     IF ( key%pos == -1 ) swavr = err_ind
  end if
  !
  ! Surf. net SW irradiation
  !
  if ( any ( abs (nswrs(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'nswrs'
     key%level     = 0
     key%tri = 4
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,nswrs)

     IF ( key%pos == -1 ) nswrs = err_ind
  end if
  !
  ! Surf. net LW irradiation
  !
  if ( any ( abs (nlwrs(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'nlwrs'
     key%level     = 0
     key%tri = 4
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,nlwrs)

     IF ( key%pos == -1 ) nlwrs = err_ind
  end if
  !
  ! Surf. net clear sky SW irradiation
  !
  if ( any ( abs (csnsw(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'csnsw'
     key%level     = 0
     key%tri = 4
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,csnsw)

     IF ( key%pos == -1 ) csnsw = err_ind
  end if
  !
  ! Surf. net clear sky LW irradiation
  !
  if ( any ( abs (csnlw(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'csnlw'
     key%level     = 0
     key%tri = 4
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,csnlw)

     IF ( key%pos == -1 ) csnlw = err_ind
  end if
  end if
  !
  ! Total cloud cover
  ! 
  key%tri = 0
  if ( any ( abs (ntotal(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'tcc'
     key%level     = 0
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,ntotal)

     IF ( key%pos == -1 ) ntotal = err_ind
  end if
  !
  ! Visibility
  !
  if ( any ( abs (vis(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'vis'
     key%level     = 0
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,vis)

     IF ( key%pos == -1 ) vis = err_ind
  end if
  !
  ! LSM
  !
  if ( all (mask(:,:))) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'lsm'
     key%level     = 0
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,work)

     IF ( key%pos /= -1 )  THEN
        mask = ( work >= land_limit )
     ELSE
        mask = .TRUE.
     ENDIF
  end if

  !
  ! Surface temperature
  ! 
  if ( any ( abs (ts(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 't'
     key%level     = 0
     CALL gread(gid,nlon,nlat,key,ts)

     ! Surface temperature used for TEMP calculations
     ts_t = ts

     IF ( key%pos == -1 ) THEN

        !
        ! Surface temperature
        ! 

        DO ityp=1,ntyp
           key%levtype   = 'heightAboveGround'
           key%shortname = 'lsm'
           key%level     = 900 + ityp
           CALL gread(gid,nlon,nlat,key,fwork(:,:,ityp))

           IF ( key%pos == -1 ) EXIT
        ENDDO

        IF ( key%pos /= -1 ) THEN
           DO ityp=1,ntyp
              key%levtype   = 'heightAboveGround'
              key%shortname = 't'
              key%level     = 900 + ityp
              CALL gread(gid,nlon,nlat,key,twork(:,:,ityp))

             IF ( key%pos == -1 ) EXIT
           ENDDO

           IF ( key%pos /= -1 ) THEN
              CALL grweight(nlon,nlat,ntyp,0,0,1,1,1,99._jprb,     &
                   twork,ts,fwork,work)
              CALL grweight(nlon,nlat,ntyp,1,1,1,1,1,99._jprb,     &
                   twork,ts_t,fwork,work)
           ELSE
              ts   = err_ind
              ts_t = err_ind
           ENDIF
        ELSE
           ts   = err_ind
           ts_t = err_ind
        ENDIF

     ENDIF
  end if
  !
  ! Tmax
  ! 
  if ( any ( abs (tmax(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'tmax'
     key%level     = 002
     CALL gread(gid,nlon,nlat,key,tmax)

     IF ( key%pos == -1 ) tmax = err_ind
  end if
  !
  ! Tmin
  ! 
  if ( any ( abs (tmin(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'tmin'
     key%level     = 002
     CALL gread(gid,nlon,nlat,key,tmin)

     IF ( key%pos == -1 ) tmin = err_ind
  end if
  !
  ! Gust
  ! 
  if ( any ( abs (gust(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'gust'
     key%level     = 10
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,gust)

     IF ( key%pos == -1 ) gust = err_ind
  end if
  !
  ! Gust last hour
  ! 
  if ( any ( abs (gus1(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'gust'
     key%level     = 011
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,gus1)

     IF ( key%pos == -1 ) gus1 = err_ind
  end if

  ! Max mean wind speed
  ! Note the error in Sanders description)
  ! 
  if ( any ( abs (wmax(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype   = 'heightAboveGround'
     key%shortname = 'maxgust'
     key%level     = 10
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
     CALL gread(gid,nlon,nlat,key,wmax)

     IF ( key%pos == -1 ) wmax = err_ind
  end if

  !
  ! Close grib file
  !

  CALL grib_close_file(glist(gid)%unit)
  CALL grib_index_release(glist(gid)%idx)
 
  RETURN

END SUBROUTINE getgrb_any
