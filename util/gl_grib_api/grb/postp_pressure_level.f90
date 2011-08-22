#ifdef NOTYETFIXED
SUBROUTINE postp_pressure_level(nreadkey,readkey,geo,  &
                                ah,bh,af,bf,allfld)
 ! 
 ! Interpolate model level fields to
 ! pressure levels + mslp
 !
 ! Ulf Andrae, SMHI, 2007
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : soft_check_key
 USE konstants,        ONLY : tzero,gravit
 USE namelist_control, ONLY : vint_z_order,misval,do_shp,sfis

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),        INTENT(IN   ) :: nreadkey
 TYPE(grib_api_key),  INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry), INTENT(IN   ) :: geo
 REAL(KIND=jprb),           INTENT(IN   ) :: ah(geo%nlev+1),bh(geo%nlev+1),   &
                                  af(geo%nlev  ),bf(geo%nlev  )
 REAL(KIND=jprb),TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,ii,npar,ntyp,     &
            parpos(999),        &
            parind(999),        &
            mslp_ind

 INTEGER(KIND=jpim), ALLOCATABLE :: zindex(:,:,:)

 REAL(KIND=jprb), ALLOCATABLE ::    &
  mslp(:,:),             &
   fis(:,:),             &
   shp(:,:),             &
    ps(:,:),             &
   t2m(:,:),             &
  work(:,:),             &
     t(:,:,:),           &
     q(:,:,:),           &
    rh(:,:,:),           &
    td(:,:,:),           &
    fi(:,:,:),           &
   fif(:,:,:),           &
    ph(:,:,:),           &
    pf(:,:,:),           &
 twork(:,:,:),           &
 fwork(:,:,:),           &
 zweights(:,:,:),        &
    xx(:,:,:,:)

 REAL(KIND=jprb) :: zh(1)

 LOGICAL :: do_t,do_q,do_fi,do_rh,do_mslp,   &
            do_z,do_p,do_td,input_is_ecmwf,  &
            do_fif
 

 TYPE(grib_api_key)  :: key
 
 ! ---------------------------------------------------------------------------

 !
 ! Init
 !

 do_fi   = .FALSE.
 do_t    = .FALSE.
 do_q    = .FALSE.
 do_rh   = .FALSE.
 do_mslp = .FALSE.
 do_z    = .FALSE.
 do_p    = .FALSE.
 do_td   = .FALSE.
 do_fif  = .FALSE.

 parpos = -1
 parind = -1
 npar   = 0

 input_is_ecmwf =.FALSE.

 !
 ! Find which parameters to postprocess
 !

 DO i=1,nreadkey
 
    ! Check for mslp
    IF ( readkey(i)%shortname == 'ps'     .AND. &
         readkey(i)%level == 000          .AND. &  
         readkey(i)%levtype ==  'meanSea' .AND. &
         readkey(i)%pos == -1  ) THEN
          do_mslp = .TRUE.
          do_t    = .TRUE.
          do_q    = .TRUE.
          mslp_ind = i
    ENDIF

    IF ( readkey(i)%levtype /= 'isobaricInhPa'     .AND. &
         readkey(i)%levtype /= 'heightAboveGround' .AND. &
         readkey(i)%levtype /= 'hybrid' ) CYCLE

    IF ( readkey(i)%levtype == 'heightAboveGround' ) THEN
       ! If a height is expected we need this:
       do_fi = .TRUE.
       do_t  = .TRUE.
       do_q  = .TRUE.
       do_z  = .TRUE.
       do_fif= .TRUE.
    ENDIF

    SELECT CASE(readkey(i)%shortname)
    CASE('ps')
       IF ( readkey(i)%levtype == 'heightAboveGround' ) do_p  = .TRUE.
    CASE('z')
       do_fi = .TRUE.
       do_t  = .TRUE.
       do_q  = .TRUE.
    CASE('t')
       do_t  = .TRUE.
    CASE('td')
       do_td  = .TRUE.
       do_t   = .TRUE.
       do_q   = .TRUE.
    CASE('q')
       do_q  = .TRUE.
    CASE('rh')
       do_rh  = .TRUE.
       do_t   = .TRUE.
       do_q   = .TRUE.
    CASE DEFAULT
!      IF ( parpos(readkey(i)%shortname) == '#' ) THEN

!         ! 
!         ! Only add if we have any model levels for this parameter
!         ! 

!         key     = readkey(i)
!         key%levtype = 'hybrid'
!         CALL soft_check_key(key,readkey,nreadkey)

!         IF (key%pos /= -1 ) THEN
!            npar = npar + 1 
!            parpos(readkey(i)%shortname) = npar
!            parind(npar) = readkey(i)%shortname
!         ENDIF
!      ENDIF
    END SELECT

 ENDDO


 IF ( npar > 0 ) ALLOCATE(xx(geo%nlon,geo%nlat,geo%nlev,npar))

 !
 ! Find ps, fis and t2m 
 !

 ALLOCATE(ps(geo%nlon,geo%nlat))

 key%shortname = 'ps'
 key%level = 000
 key%levtype = 'surface'
 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
    key%shortname = 'lnps'
    key%level = 001
    key%levtype = 'hybrid'
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
       WRITE(6,*)'Could not find PS'
       CALL abort
    ENDIF
 ENDIF

 ps(:,:) = allfld(:,:,key%pos)
 IF ( MAXVAL(ps) < 100._jprb ) ps = EXP(ps)

 ALLOCATE(fis(geo%nlon,geo%nlat))
 key%shortname = 'z'
 key%level = 000
 key%levtype = 'surface'
 CALL soft_check_key(key,readkey,nreadkey)
 fis(:,:) = allfld(:,:,key%pos)

 ALLOCATE(t2m(geo%nlon,geo%nlat))

 key%shortname = 't2m'
 key%level = 002
 key%levtype = 'surface'
 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
    key%shortname = 'ts'
    key%level = 000
    key%levtype = 'surface'
    CALL soft_check_key(key,readkey,nreadkey)
 ENDIF 

 IF ( key%pos == -1 ) THEN
    WRITE(6,*)'Could not find T2M or TS'
    CALL abort
 ENDIF

 t2m(:,:) = allfld(:,:,key%pos)

 !
 ! Find appropriate atmospheric fields
 !

 key%levtype = 'hybrid'

 DO i=1,geo%nlev

    key%level = i

    IF ( do_t ) THEN
       IF ( .NOT. ALLOCATED(t)) ALLOCATE(t(geo%nlon,geo%nlat,geo%nlev))
       key%shortname = 't'
       CALL soft_check_key(key,readkey,nreadkey)
       IF ( key%pos == -1 ) THEN
          CALL print_grib_api_key('Missing:',key)
          t(:,:,i) = misval
       ENDIF
       t(:,:,i) = allfld(:,:,key%pos)
    ENDIF

    IF ( do_q ) THEN
       IF ( .NOT. ALLOCATED(q)) ALLOCATE(q(geo%nlon,geo%nlat,geo%nlev))
       key%shortname = 'q'
       CALL soft_check_key(key,readkey,nreadkey)
       IF ( key%pos == -1 ) THEN
          CALL print_grib_api_key('Missing:',key)
          q(:,:,i) = misval
       ELSE
          q(:,:,i) = allfld(:,:,key%pos)
       ENDIF
    ENDIF

    ! Extract the rest of the variables
    DO ii=1,npar
!      key%shortname = parind(ii)
       CALL soft_check_key(key,readkey,nreadkey)
       IF ( key%pos == -1 ) THEN
          CALL print_grib_api_key('Missing:',key)
!          xx(:,:,i,parpos(key%shortname)) = misval
       ELSE
!          xx(:,:,i,parpos(key%shortname)) = allfld(:,:,key%pos)
       ENDIF
    ENDDO

 ENDDO

 !
 ! Start the calculations
 !
 IF ( do_mslp .OR. do_p ) THEN

    ALLOCATE(ph(geo%nlon,geo%nlat,geo%nlev+1),   &
             pf(geo%nlon,geo%nlat,geo%nlev  ))

    ph(:,:,geo%nlev+1) = ps
    DO i=geo%nlev,1,-1
      ph(:,:,i) = ah(i) + bh(i) * ps
      pf(:,:,i) = af(i) + bf(i) * ps
    ENDDO

 ENDIF

 IF ( do_mslp ) THEN

    ALLOCATE(mslp(geo%nlon,geo%nlat))

    CALL pmslcom(ps,fis,t2m,mslp,               &
                 geo%nlon,geo%nlat)
    CALL mslphor(geo%nlon,geo%nlat,geo%nlev,     &
                 fis,pf,ph,t,q,mslp)

    allfld(:,:,mslp_ind) = mslp(:,:)

    DEALLOCATE(mslp)

 ENDIF

 IF ( do_rh .OR. do_td ) THEN

    !
    ! Calculate rh and td
    !

    CALL tabdef

    IF ( do_rh ) THEN
       ALLOCATE(rh(geo%nlon,geo%nlat,geo%nlev))
       CALL qtorh(q,rh,t,ps,af,bf,geo%nlon,geo%nlat,geo%nlev)
    ENDIF

    IF ( do_td ) THEN
       ALLOCATE(td(geo%nlon,geo%nlat,geo%nlev))
       CALL qtotd(q,td,ps,af,bf,geo%nlon,geo%nlat,geo%nlev)
    ENDIF
  
 ENDIF

 IF ( do_fi ) THEN 

    ALLOCATE(fi(geo%nlon,geo%nlat,geo%nlev+1))

    !
    ! Calculate geopotential
    !

    CALL gpocom(fis,ps,t,q,fi,ah,bh,geo%nlon,geo%nlat,geo%nlev)
 
 ENDIF

 IF ( do_fif ) THEN 

    ALLOCATE(fif(geo%nlon,geo%nlat,geo%nlev+1))
    fif(:,:,geo%nlev+1) = fi(:,:,geo%nlev+1)
    DO ii=geo%nlev,1,-1
       fif(:,:,ii) = 0.5 * (fi(:,:,ii) + fi(:,:,ii+1))
    ENDDO

 ENDIF

 IF ( do_shp ) THEN

    ALLOCATE(shp(geo%nlon,geo%nlat))

    !
    ! Correct pressure to station height
    !

    CALL shpcom(geo%nlon*geo%nlat,geo%nlev,     &
                sfis(1:geo%nlon),fis,t2m,ps,     &
                fif,pf,shp)

    ph(:,:,geo%nlev+1) = shp
    DO i=geo%nlev,1,-1
      ph(:,:,i) = ah(i) + bh(i) * shp
      pf(:,:,i) = af(i) + bf(i) * shp
    ENDDO

 ENDIF

 
 !
 ! Loop through all variables and interpolate 
 ! to pressure levels
 !

 IF ( do_z ) THEN
    ALLOCATE(  zindex(geo%nlon,geo%nlat,1),   &
             zweights(geo%nlon,geo%nlat,1))
 ENDIF

 DO i=1,nreadkey

    LEVEL_TYPE : IF ( readkey(i)%levtype == 'heightAboveGround' ) THEN

       !
       ! Do the z interpolations
       ! readkey(i)%level is in cm
       !

       IF ( .NOT. ALLOCATED(fif) ) THEN
          ALLOCATE(fif(geo%nlon,geo%nlat,geo%nlev+1))
          fif(:,:,geo%nlev+1) = fi(:,:,geo%nlev+1)
          DO ii=geo%nlev,1,-1
             fif(:,:,ii) = 0.5_jprb * (fi(:,:,ii) + fi(:,:,ii+1))
          ENDDO
       ENDIF

       zh = 0.01_jprb*readkey(i)%level*gravit
       
       SELECT CASE(readkey(i)%shortname)
       CASE('z')
          ! Half level variables
          CALL get_zweights(geo%nlon,geo%nlat,geo%nlev+1,    &
                            fi,zh,1,                         &
                            zweights,zindex,vint_z_order)
       CASE DEFAULT
          ! Full level variables
          CALL get_zweights(geo%nlon,geo%nlat,geo%nlev+1,    &
                            fif,zh,1,                        &
                            zweights,zindex,vint_z_order)
       END SELECT
       
       SELECT CASE(readkey(i)%shortname)
       CASE('ps')
          ALLOCATE(fwork(geo%nlon,geo%nlat,geo%nlev+1))
          fwork(:,:,1:geo%nlev) = pf
          IF ( do_shp ) THEN
             fwork(:,:,geo%nlev+1) = shp
          ELSE
             fwork(:,:,geo%nlev+1) = ps
          ENDIF
          CALL zint(geo%nlon,geo%nlat,geo%nlev+1,    &
                    zweights,zindex,1,               &
                    fwork,allfld(:,:,i))
          DEALLOCATE(fwork)
       CASE('z')
          CALL zint(geo%nlon,geo%nlat,geo%nlev+1,    &
                    zweights,zindex,1,               &
                    fi,allfld(:,:,i))
          allfld(:,:,i)=(allfld(:,:,i)-fis(:,:))
       CASE('height')
          CALL zint(geo%nlon,geo%nlat,geo%nlev+1,    &
                    zweights,zindex,1,               &
                    fif,allfld(:,:,i))
          allfld(:,:,i)=(allfld(:,:,i)-fis(:,:))/gravit
       CASE('t')
          ALLOCATE(fwork(geo%nlon,geo%nlat,geo%nlev+1))
          fwork(:,:,1:geo%nlev) = t
          fwork(:,:,geo%nlev+1) = t2m
          CALL zint(geo%nlon,geo%nlat,geo%nlev+1,    &
                    zweights,zindex,1,               &
                    fwork,allfld(:,:,i))
          DEALLOCATE(fwork)
       CASE('td')
          CALL zint(geo%nlon,geo%nlat,geo%nlev,      &
                    zweights,zindex,1,               &
                    td,allfld(:,:,i))
       CASE('q')
          CALL zint(geo%nlon,geo%nlat,geo%nlev,      &
                    zweights,zindex,1,               &
                    q,allfld(:,:,i))
       CASE('rh')
          CALL zint(geo%nlon,geo%nlat,geo%nlev,      &
                    zweights,zindex,1,               &
                    rh,allfld(:,:,i))
       CASE DEFAULT

!         IF ( parpos(readkey(i)%shortname ) == -1 ) THEN
!            allfld(:,:,i) = misval
!         ELSE
!            CALL zint(geo%nlon,geo%nlat,geo%nlev,    &
!                   zweights,zindex,1,                &
!                   xx(:,:,:,parpos(readkey(i)%shortname)), &
!                   allfld(:,:,i))
!         ENDIF

       END SELECT

    ELSEIF ( readkey(i)%levtype == 'hybrid' ) THEN

       SELECT CASE(readkey(i)%shortname)
       CASE('z')
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%level ) allfld(:,:,i) = fi(:,:,ii)
             ENDDO
          ENDIF
       CASE('td')
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%level ) allfld(:,:,i) = td(:,:,ii)
             ENDDO
          ENDIF
       CASE('rh')
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%level ) allfld(:,:,i) = rh(:,:,ii)
             ENDDO
          ENDIF
       END SELECT

    ELSEIF ( readkey(i)%levtype == 'isobaricInhPa' ) THEN

    !
    ! Do not reinterpolate variables found in file
    !
    IF ( readkey(i)%pos /= -1  ) CYCLE

    SELECT CASE(readkey(i)%shortname)

    CASE('z')

       CALL fipint(fi,ps,fis,t2m,t,                    &
                   geo%nlon,geo%nlat,geo%nlev,         &
                   100._jprb*readkey(i)%level,           &
                   allfld(:,:,i),ah,bh,bf)
 
    CASE('t')

       CALL tpint(t,ps,t2m,fis,                        &
                  geo%nlon,geo%nlat,geo%nlev,          &
                  100._jprb*readkey(i)%level,            &
                  allfld(:,:,i),af,bf)
 
    CASE('td')

       CALL xpint(ps,td,geo%nlon,geo%nlat,geo%nlev,    &
                  100._jprb*readkey(i)%level,            &
                  allfld(:,:,i),1.0_jprb,af,bf)
 
    CASE('q')

       CALL xpint(ps,q,geo%nlon,geo%nlat,geo%nlev,     &
                  100._jprb*readkey(i)%level,            &
                  allfld(:,:,i),1.0_jprb,af,bf)
 
    CASE('rh')

       CALL xpint(ps,rh,geo%nlon,geo%nlat,geo%nlev,    &
                  100._jprb*readkey(i)%level,            &
                  allfld(:,:,i),1.0_jprb,af,bf)
 
    CASE DEFAULT

       ! All other variables
!      CALL xpint(ps,xx(:,:,:,parpos(readkey(i)%shortname)), &
!                 geo%nlon,geo%nlat,geo%nlev,          &
!                 100._jprb*readkey(i)%level,            &
!                 allfld(:,:,i),1.0_jprb,af,bf)
 
    END SELECT

    ENDIF LEVEL_TYPE

 ENDDO

 !
 ! Clear memory
 !

 IF (ALLOCATED(q)   ) DEALLOCATE(q)
 IF (ALLOCATED(t)   ) DEALLOCATE(t)
 IF (ALLOCATED(ph)  ) DEALLOCATE(ph)
 IF (ALLOCATED(pf)  ) DEALLOCATE(pf)
 IF (ALLOCATED(rh)  ) DEALLOCATE(rh)
 IF (ALLOCATED(td)  ) DEALLOCATE(td)
 IF (ALLOCATED(fi)  ) DEALLOCATE(fi)
 IF (ALLOCATED(ps)  ) DEALLOCATE(ps)
 IF (ALLOCATED(xx)  ) DEALLOCATE(xx)
 IF (ALLOCATED(shp) ) DEALLOCATE(shp)
 IF (ALLOCATED(fis) ) DEALLOCATE(fis)
 IF (ALLOCATED(fif) ) DEALLOCATE(fif)
 IF (ALLOCATED(zindex) ) DEALLOCATE(zindex)
 IF (ALLOCATED(zweights) ) DEALLOCATE(zweights)

 RETURN

END SUBROUTINE postp_pressure_level
#endif
