#ifdef NOTYETFIXED
SUBROUTINE getgrb_any(lunarc,nlev,nlon,nlat,               &
     fis,ps,pmsl,                         &
     ts,ts_t,t2m,q2m,rh2m,                &
     u10m,v10m,                           &
     accprt,ntotal,vis,                   &
     
     tmin,tmax,gust,gus6,wmax,            &
     
     mask,land_limit,                     &
     t,q,u,v,                             &
     fip,tp,qp,rhp,up,vp,                 &
     pres_t,nlev_t,                       &
     err_ind,                             &
     found_any_plev,                      &
     found_any_mlev)

  ! 
  ! Read pressure of model level data for verification
  ! Ulf Andrae, SMHI, 2007
  !

  USE glkind, ONLY: jpim,jprb
  USE typez
  USE grib_api_list

  IMPLICIT NONE

  !
  ! Input/output
  !

  INTEGER(KIND=jpim), INTENT(IN ) :: lunarc,nlev,nlon,nlat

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
       gus6(nlon,nlat),     &
       wmax(nlon,nlat),     &
       
                                ! 3D
       t(nlon,nlat,nlev),&
       q(nlon,nlat,nlev),&
       u(nlon,nlat,nlev),&
       v(nlon,nlat,nlev),&
       fip(nlon,nlat,nlev_t),&
       tp(nlon,nlat,nlev_t),&
       qp(nlon,nlat,nlev_t),&
       rhp(nlon,nlat,nlev_t),&
       up(nlon,nlat,nlev_t),&
       vp(nlon,nlat,nlev_t)

  INTEGER(KIND=jpim), INTENT(IN) :: nlev_t
  REAL(KIND=jprb)   , INTENT(IN) :: pres_t(nlev_t)
  REAL(KIND=jprb)   , INTENT(IN) :: err_ind,land_limit

  LOGICAL, INTENT(OUT) :: found_any_plev
  LOGICAL, INTENT(OUT) :: mask(nlon,nlat)
  LOGICAL, INTENT(INOUT)  :: found_any_mlev


  !
  ! Local
  !

  INTEGER(KIND=jpim),PARAMETER :: ntyp = 5

  INTEGER(KIND=jpim) :: ierr,ilev,ityp
  REAL(KIND=jprb) :: accprl(nlon,nlat),accprc(nlon,nlat),    &
       twork(nlon,nlat,ntyp),                  &
       fwork(nlon,nlat,ntyp),work(nlon,nlat)

  TYPE(grib_api_key)  :: key
  !
  ! -----------------------------------------------------------------------
  !

  !
  ! Copy time information from the second record
  !

  key = glist%key(2)


  !
  ! First try to read pressure level data if not already get
  !

  found_any_plev = .FALSE.

  IF ( .not. found_any_mlev ) THEN  

     key%levtype = 100
     DO ilev=1,nlev_t

        key%level = pres_t(ilev)

        !
        ! Temperature
        !

        key%shortname = 011
        CALL gread(lunarc,nlon,nlat,key,tp(:,:,ilev))
        IF ( key%pos == -1 ) tp(:,:,ilev) = err_ind
        found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

        !
        ! Relative humidity
        !

        key%shortname = 052
        CALL gread(lunarc,nlon,nlat,key,rhp(:,:,ilev))
        IF ( key%pos == -1 ) rhp(:,:,ilev) = err_ind
        found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

        !
        ! Specific humidity
        !

        key%shortname = 051
        CALL gread(lunarc,nlon,nlat,key,qp(:,:,ilev))
        IF ( key%pos == -1 ) qp(:,:,ilev) = err_ind
        found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

        !
        ! U-component
        !

        key%shortname = 033
        CALL gread(lunarc,nlon,nlat,key,up(:,:,ilev))
        IF ( key%pos == -1 ) up(:,:,ilev) = err_ind
        found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

        !
        ! V-component
        !

        key%shortname = 034
        CALL gread(lunarc,nlon,nlat,key,vp(:,:,ilev))
        IF ( key%pos == -1 ) vp(:,:,ilev) = err_ind
        found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )


        !
        ! Geopotential
        !

        key%shortname = 006
        CALL gread(lunarc,nlon,nlat,key,fip(:,:,ilev))
        IF ( key%pos == -1 ) fip(:,:,ilev) = err_ind
        found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

     ENDDO

  END IF

  IF ( .NOT. found_any_plev .and. .NOT. found_any_mlev) THEN

     !
     ! Try to read model level data
     !

     found_any_plev = .FALSE.

     key%levtype = 'hybrid'
     DO ilev=1,nlev

        key%level = ilev

        !
        ! Temperature
        !

        key%shortname = 011
        CALL gread(lunarc,nlon,nlat,key,t(:,:,ilev))
        IF ( key%pos == -1 ) t(:,:,ilev) = err_ind 
        found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
        !
        ! Specific humidity
        !

        key%shortname = 051
        CALL gread(lunarc,nlon,nlat,key,q(:,:,ilev))
        IF ( key%pos == -1 ) q = err_ind
        found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
        !
        ! U-component
        !

        key%shortname = 033
        CALL gread(lunarc,nlon,nlat,key,u(:,:,ilev))
        IF ( key%pos == -1 ) u = err_ind
        found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
        !
        ! V-component
        !

        key%shortname = 034
        CALL gread(lunarc,nlon,nlat,key,v(:,:,ilev))
        IF ( key%pos == -1 ) v = err_ind
        found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
     ENDDO
  ENDIF

  ! 
  ! Read the surface data 
  ! 

  !
  ! Orography
  ! 
  if ( any ( abs (fis(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 006
     key%level = 000
     CALL gread(lunarc,nlon,nlat,key,fis)
     IF ( key%pos == -1 ) fis = err_ind
     write(6,*) key%levtype,key%shortname,key%level,key%pos
  end if
  !
  ! PMSL
  ! 
  if ( any ( abs (pmsl(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 103
     key%shortname = 001
     key%level = 000
     CALL gread(lunarc,nlon,nlat,key,pmsl)
     IF ( key%pos == -1 ) pmsl = err_ind
     write(6,*) key%levtype,key%shortname,key%level,key%pos
  end if
  !
  ! Surface pressure
  ! 
  if ( any ( abs (ps(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 001
     key%level = 000
     CALL gread(lunarc,nlon,nlat,key,ps)
     IF ( key%pos == -1 ) ps = err_ind
     write(6,*) key%levtype,key%shortname,key%level,key%pos
  end if
  !
  ! 2 metre temperature
  ! 
  if ( any ( abs (t2m(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 140
     key%level = 002
     CALL gread(lunarc,nlon,nlat,key,t2m)
     write(6,*) key%levtype,key%shortname,key%level,key%pos
     IF ( key%pos == -1 ) THEN
        key%levtype = 'surface'
        key%shortname = 011
        key%level = 002
        CALL gread(lunarc,nlon,nlat,key,t2m)
        write(6,*) key%levtype,key%shortname,key%level,key%pos
     ENDIF
     IF ( key%pos == -1 ) t2m = err_ind
  end if
  !
  ! 2 metre specific humidity
  ! 
  if ( any ( abs (q2m(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 141
     key%level = 002
     CALL gread(lunarc,nlon,nlat,key,q2m)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     IF ( key%pos == -1 ) THEN
        key%levtype = 'surface'
        key%shortname = 051
        key%level = 002
        CALL gread(lunarc,nlon,nlat,key,q2m)
        write(6,*) key%levtype,key%shortname,key%level,key%pos
     ENDIF
     IF ( key%pos == -1 ) q2m = err_ind
  end if
  !
  ! 2 metre relative humidity
  ! 
  if ( any ( abs (rh2m(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 052
     key%level = 002
     CALL gread(lunarc,nlon,nlat,key,rh2m)
     write(6,*) key%levtype,key%shortname,key%level,key%pos
     IF ( key%pos == -1 ) rh2m = err_ind
  end if
  !
  ! 10 metre U-component
  ! 
  if ( any ( abs (u10m(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 033
     key%level = 010
     CALL gread(lunarc,nlon,nlat,key,u10m)
     write(6,*) key%levtype,key%shortname,key%level,key%pos
     IF ( key%pos == -1 ) u10m = err_ind
  end if
  !
  ! 10 metre V-component
  ! 
  if ( any ( abs (v10m(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 034
     key%level = 010
     CALL gread(lunarc,nlon,nlat,key,v10m)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     IF ( key%pos == -1 ) v10m = err_ind
  end if
  !
  ! Total precipitation
  ! 
  if ( any ( abs (accprt(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 061
     key%level = 000
     CALL gread(lunarc,nlon,nlat,key,accprt)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     IF ( key%pos == -1 ) THEN

        !
        ! Large scale precipitation
        ! 

        key%levtype = 'surface'
        key%shortname = 062
        key%level = 000
        CALL gread(lunarc,nlon,nlat,key,accprl)
        write(6,*) key%levtype,key%shortname,key%level,key%pos

        IF ( key%pos /= -1 ) THEN

           !
           ! Convective precipitation
           ! 

           key%levtype = 'surface'
           key%shortname = 063
           key%level = 000
           CALL gread(lunarc,nlon,nlat,key,accprc)
           write(6,*) key%levtype,key%shortname,key%level,key%pos

           IF ( key%pos == -1 ) THEN
              accprt = err_ind
           ELSE
              accprt = accprl + accprc
           ENDIF
        ENDIF

     ENDIF
  end if
  !
  ! Total cloud cover
  ! 
  if ( any ( abs (ntotal(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 071
     key%level = 000
     CALL gread(lunarc,nlon,nlat,key,ntotal)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     IF ( key%pos == -1 ) ntotal = err_ind
  end if
  !
  ! Visibility
  !
  if ( any ( abs (vis(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 020
     key%level = 000
     CALL gread(lunarc,nlon,nlat,key,vis)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     IF ( key%pos == -1 ) vis = err_ind
  end if
  !
  ! LSM
  !
  if ( any ( mask(:,:))) then
     key%levtype = 'surface'
     key%shortname = 081
     key%level = 000
     CALL gread(lunarc,nlon,nlat,key,work)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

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
     key%levtype = 'surface'
     key%shortname = 011
     key%level = 000
     CALL gread(lunarc,nlon,nlat,key,ts)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     ! Surface temperature used for TEMP calculations
     ts_t = ts

     IF ( key%pos == -1 ) THEN

        !
        ! Surface temperature
        ! 

        DO ityp=1,ntyp
           key%levtype = 'surface'
           key%shortname = 081
           key%level = 900 + ityp
           CALL gread(lunarc,nlon,nlat,key,fwork(:,:,ityp))
           write(6,*) key%levtype,key%shortname,key%level,key%pos

           IF ( key%pos == -1 ) EXIT
        ENDDO

        IF ( key%pos /= -1 ) THEN
           DO ityp=1,ntyp
              key%levtype = 'surface'
              key%shortname = 011
              key%level = 900 + ityp
              CALL gread(lunarc,nlon,nlat,key,twork(:,:,ityp))
              write(6,*) key%levtype,key%shortname,key%level,key%pos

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
     key%levtype = 'surface'
     key%shortname = 015
     key%level = 002
     CALL gread(lunarc,nlon,nlat,key,tmax)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     IF ( key%pos == -1 ) tmax = err_ind
  end if
  !
  ! Tmin
  ! 
  if ( any ( abs (tmin(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 016
     key%level = 002
     CALL gread(lunarc,nlon,nlat,key,tmin)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     IF ( key%pos == -1 ) tmin = err_ind
  end if
  !
  ! Gust
  ! 
  if ( any ( abs (gust(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 228
     key%level = 010
     CALL gread(lunarc,nlon,nlat,key,gust)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     IF ( key%pos == -1 ) gust = err_ind
  end if
  !
  ! Gust latest 6 hours
  ! 
  if ( any ( abs (gus6(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 228
     key%level = 011
     CALL gread(lunarc,nlon,nlat,key,gus6)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     IF ( key%pos == -1 ) gus6 = err_ind
  end if

  ! Max mean wind speed
  ! Note the error in Sanders description)
  ! 
  if ( any ( abs (wmax(:,:) - err_ind) < 1.e-6_jprb)) then
     key%levtype = 'surface'
     key%shortname = 135
     key%level = 010
     CALL gread(lunarc,nlon,nlat,key,wmax)
     write(6,*) key%levtype,key%shortname,key%level,key%pos

     IF ( key%pos == -1 ) wmax = err_ind
  end if

  !
  ! Close grib file
  !

  CALL pbclose(lunarc,ierr)
 
  RETURN

END SUBROUTINE getgrb_any
#endif
