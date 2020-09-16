SUBROUTINE postp_pressure_level(nreadkey,npppkey,readkey,geo,  &
                                ah,bh,af,bf,allfld)
 ! 
 ! Interpolate model level fields to
 ! pressure levels + mslp
 !
 ! Ulf Andrae, SMHI, 2007, 2017
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : soft_check_key,init_grib_api_key,print_grib_api_key
 USE konstants,        ONLY : gravit
 USE namelist_control, ONLY : vint_z_order,misval,do_shp,sfis,printlev,rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),     INTENT(IN   ) :: nreadkey,npppkey
 TYPE(grib_api_key),     INTENT(INOUT) :: readkey(nreadkey)
 TYPE(geometry),         INTENT(IN   ) :: geo
 REAL(KIND=jprb),        INTENT(IN   ) :: ah(geo%nlev+1),bh(geo%nlev+1),   &
                                          af(geo%nlev  ),bf(geo%nlev  )
 REAL(KIND=jprb),TARGET, INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,j,ii,npar,     &
            parpos(nreadkey),           &
            mslp_ind,vd_ind,u_ind,      &
            v_ind,gp_ind,               &
            nreadkey_orig

 INTEGER(KIND=jpim), ALLOCATABLE :: zindex(:,:,:)

 REAL(KIND=jprb), ALLOCATABLE ::    &
  mslp(:,:),             &
   fis(:,:),             &
   shp(:,:),             &
    ps(:,:),             &
    w1(:,:),             &
    w2(:,:),             &
  dzdx(:,:),             &
  dzdy(:,:),             &
   t2m(:,:),             &
     t(:,:,:),           &
     w(:,:,:),           &
     q(:,:,:),           &
    rh(:,:,:),           &
    td(:,:,:),           &
    fi(:,:,:),           &
   fif(:,:,:),           &
    ph(:,:,:),           &
    pf(:,:,:),           &
 fwork(:,:,:),           &
 zweights(:,:,:),        &
    xx(:,:,:,:),         &
   ahl(:)

 REAL(KIND=jprb) :: zh(1),sca

 LOGICAL :: do_t,do_q,do_fi,do_rh,do_mslp,   &
            do_z,do_p,do_td,input_is_ecmwf,  &
            do_fif,do_w
 

 TYPE(grib_api_key)  :: key
 CHARACTER(LEN=30)   :: parname(nreadkey)
 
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
 do_w    = .FALSE.

 parpos  = -1
 parname = '#'
 npar    = 0

 nreadkey_orig = nreadkey-npppkey

 input_is_ecmwf =.FALSE.

 CALL init_grib_api_key(key)

 !
 ! Find which parameters to postprocess
 !

 DO i=nreadkey-npppkey+1,nreadkey
 
    ! Check for mslp
    IF ( readkey(i)%shortname == 'pres'           .AND. &
         readkey(i)%level     == 0                .AND. &  
         readkey(i)%levtype   == 'heightAboveSea' .AND. &
         readkey(i)%pos == -1  ) THEN
          do_mslp = .TRUE.
          do_t    = .TRUE.
          do_q    = .TRUE.
          mslp_ind = i
    ENDIF

    IF ( readkey(i)%levtype /= 'isobaricInhPa'                  .AND. &
         readkey(i)%levtype /= 'heightAboveGround'              .AND. &
         readkey(i)%levtype /= 'heightAboveSea'                 .AND. &
         readkey(i)%levtype /= 'heightAboveGroundHighPrecision' .AND. &
         readkey(i)%levtype /= 'hybrid' ) CYCLE

    IF ( readkey(i)%levtype == 'heightAboveGroundHighPrecision' .OR.  & 
         readkey(i)%levtype == 'heightAboveSea'                 .OR.  &
         readkey(i)%levtype == 'heightAboveGround' ) THEN
       ! If a height is expected we need this:
       do_fi = .TRUE.
       do_t  = .TRUE.
       do_q  = .TRUE.
       do_z  = .TRUE.
       do_fif= .TRUE.
    ENDIF

    SELECT CASE(readkey(i)%shortname)
    CASE('pres')
       IF ( readkey(i)%levtype == 'heightAboveGround' .OR. &
            readkey(i)%levtype == 'heightAboveSea'    .OR. &
            readkey(i)%levtype == 'heightAboveGroundHighPrecision') do_p  = .TRUE.
    CASE('z','gh','h')
       do_fif= .TRUE.
       do_fi = .TRUE.
       do_t  = .TRUE.
       do_q  = .TRUE.
    CASE('t')
       do_t  = .TRUE.
    CASE('w')
       do_w  = .TRUE.
    CASE('td')
       do_td  = .TRUE.
       do_t   = .TRUE.
       do_q   = .TRUE.
    CASE('q')
       do_q  = .TRUE.
    CASE('r')
       do_rh  = .TRUE.
       do_t   = .TRUE.
       do_q   = .TRUE.
    CASE DEFAULT

      ! 
      ! Only add if we have any model levels for this parameter
      ! 

      key           = readkey(i)
      key%levtype   = 'hybrid'
      key%level     = geo%nlev
      key%tri       = -1
      key%pdtn      = -1
      key%endstep   = -1

      CALL soft_check_key(key,readkey,nreadkey_orig)

      IF (key%pos /= -1 ) THEN
        DO ii=1,npar
         IF ( parname(ii) == readkey(i)%shortname ) THEN
           parpos(i) = ii
           EXIT
         ENDIF
        ENDDO
        IF ( parpos(i) == -1 ) THEN
          npar = npar + 1 
          parpos(i) = npar
          parname(npar) = readkey(i)%shortname
        ENDIF
      ENDIF

    END SELECT

 ENDDO

 IF ( npar > 0 ) THEN
  IF ( printlev > 0 ) WRITE(6,*)'Added:',parname(1:npar)
  ALLOCATE(xx(geo%nlon,geo%nlat,geo%nlev,npar))
 ENDIF

 !
 ! Find ps, fis and t2m 
 !

 CALL init_grib_api_key(key)

 key%shortname = 'pres'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 CALL soft_check_key(key,readkey,nreadkey_orig)
 IF ( key%pos == -1 ) THEN
   key%shortname = 'lnsp'
   key%level     = 1
   key%levtype   = 'hybrid'
   CALL soft_check_key(key,readkey,nreadkey_orig,.TRUE.)
 ENDIF

 ALLOCATE(ps(geo%nlon,geo%nlat))

 ps(:,:) = allfld(:,:,key%pos)
 IF ( MAXVAL(ps) < 100._jprb ) ps = EXP(ps)

 ALLOCATE(fis(geo%nlon,geo%nlat))
 key%tri       = -1
 key%pdtn      = -1
 key%endstep   = -1
 key%shortname = 'z'
 key%level     = 0
 key%levtype   = 'heightAboveGround'

 CALL soft_check_key(key,readkey,nreadkey_orig,.FALSE.)
 IF ( key%pos == -1 ) THEN
  key%level     = 1
  key%levtype   = 'hybrid'
  CALL soft_check_key(key,readkey,nreadkey_orig,.FALSE.)
 ENDIF
 IF ( key%pos == -1 ) THEN
  key%level     = 0
  key%levtype   = 'surface'
  CALL soft_check_key(key,readkey,nreadkey_orig,.TRUE.)
 ENDIF

 gp_ind=key%pos
 fis(:,:) = allfld(:,:,key%pos)

 ALLOCATE(t2m(geo%nlon,geo%nlat))

 key%tri       = -1
 key%pdtn      = -1
 key%endstep   = -1
 key%shortname = 't'
 key%level     = 2
 key%levtype   = 'heightAboveGround'

 CALL soft_check_key(key,readkey,nreadkey_orig)
 IF ( key%pos == -1 ) THEN
    key%shortname = 't'
    key%level     = 0
    key%levtype   = 'heightAboveGround'
    CALL soft_check_key(key,readkey,nreadkey_orig,.FALSE.)
 ENDIF 
 IF ( key%pos == -1 ) THEN
    key%shortname = 't'
    key%level     = geo%nlev
    key%levtype   = 'hybrid'
    CALL soft_check_key(key,readkey,nreadkey_orig,.TRUE.)
 ENDIF 

 t2m(:,:) = allfld(:,:,key%pos)

 ! Compute grad(zs) (should have been done in spectral space ...)
 IF ( do_w ) THEN
   ! SPECSURFGEOPOTEN
   key%shortname = 'z'
   key%level     = 0
   key%levtype   = 'heightAboveGround'

   CALL soft_check_key(key,readkey,nreadkey_orig)
   gp_ind=-1
   IF (key%pos /= -1 ) THEN
     gp_ind=key%pos
   ELSE
     CALL print_grib_api_key('Missing:',key)
   ENDIF

   ! Check if all fields are found
   IF ( gp_ind /= -1 ) THEN

     ALLOCATE(dzdx(geo%nlon,geo%nlat))
     ALLOCATE(dzdy(geo%nlon,geo%nlat))
     ALLOCATE(w1(geo%nlon,geo%nlat))
     ALLOCATE(w2(geo%nlon,geo%nlat))

     dzdx = 0.0_jprb
     dzdy = 0.0_jprb

     DO i=2,geo%nlon-1
       DO j=2,geo%nlat-1
         dzdx(i,j) = 0.5_jprb*(allfld(i+1,j,gp_ind)-allfld(i-1,j,gp_ind))/(gravit*geo%dlon)
         dzdy(i,j) = 0.5_jprb*(allfld(i,j+1,gp_ind)-allfld(i,j-1,gp_ind))/(gravit*geo%dlat)
       ENDDO
     ENDDO
   ENDIF
 ENDIF

 !
 ! Find appropriate atmospheric fields
 !

 key%levtype = 'hybrid'

 DO i=geo%nlev,1,-1

    key%level = i

    IF ( do_t ) THEN
       IF ( .NOT. ALLOCATED(t)) ALLOCATE(t(geo%nlon,geo%nlat,geo%nlev))
       key%shortname = 't'
       CALL soft_check_key(key,readkey,nreadkey_orig)
       IF ( key%pos == -1 ) THEN
          IF ( printlev > 0 ) CALL print_grib_api_key('Missing:',key)
          t(:,:,i) = misval
       ELSE 
          t(:,:,i) = allfld(:,:,key%pos)
       ENDIF
    ENDIF

    IF ( do_q ) THEN
       IF ( .NOT. ALLOCATED(q)) ALLOCATE(q(geo%nlon,geo%nlat,geo%nlev))
       key%shortname = 'q'
       CALL soft_check_key(key,readkey,nreadkey_orig)
       IF ( key%pos == -1 ) THEN
          IF ( printlev > 0 ) CALL print_grib_api_key('Missing:',key)
          q(:,:,i) = misval
       ELSE
          q(:,:,i) = allfld(:,:,key%pos)
       ENDIF
    ENDIF

    IF ( do_w ) THEN
      IF ( .NOT. ALLOCATED(w)) ALLOCATE(w(geo%nlon,geo%nlat,geo%nlev))
      IF (( i == geo%nlev ) .AND. ( printlev > 1 )) WRITE(*,*) 'Calculating w from vertical divergence'

      ! U
      u_ind=-1
      key%shortname = 'u'
      CALL soft_check_key(key,readkey,nreadkey_orig)
      IF (key%pos /= -1 ) THEN
        u_ind=key%pos
      ENDIF

      ! V
      v_ind=-1
      key%shortname = 'v'
      CALL soft_check_key(key,readkey,nreadkey_orig)
      IF (key%pos /= -1 ) THEN
        v_ind=key%pos
      ENDIF

      ! Vertical divergence
      vd_ind=-1
      key%shortname = 'vdiv'
      CALL soft_check_key(key,readkey,nreadkey_orig)
      IF (key%pos /= -1 ) THEN
        vd_ind=key%pos
      ENDIF

      ! Check if all fields are found
      IF (( u_ind /= -1 ) .AND. (v_ind /= -1) .AND. (vd_ind /= -1) .AND. (gp_ind /= -1) ) THEN

        ! convert "vertical divergence" ( -G(dw) ) to w
        IF ( i == geo%nlev ) THEN
          ! compute "surface" vertical velocity, w = u*dzdx + v*dzdy
          w1=allfld(:,:,u_ind)*dzdx(:,:) + allfld(:,:,v_ind)*dzdy(:,:)
        ENDIF
        w2=w1+allfld(:,:,vd_ind)/gravit
        w(:,:,i)=0.5_JPRB*(w1+w2)
        IF ( printlev > 2 ) THEN
          WRITE(*,*) 'w1 Level ',i,minval(w1(:,:)),maxval(w1(:,:)),sum(w1(:,:))/size(w1(:,:))
          WRITE(*,*) 'w2 Level ',i,minval(w2(:,:)),maxval(w2(:,:)),sum(w2(:,:))/size(w2(:,:))
        ENDIF
        IF ( printlev > 1 ) WRITE(*,*) '   Level ',i,minval(w(:,:,i)),maxval(w(:,:,i)),sum(w(:,:,i))/size(w(:,:,i))
        w1=w2

        ! Don't need working arrays anymore
        IF ( i == 1 ) THEN
          DEALLOCATE(dzdx)
          DEALLOCATE(dzdy)
          DEALLOCATE(w1)
          DEALLOCATE(w2)
        ENDIF
      ELSE
        w(:,:,i)=misval
      ENDIF
    ENDIF

    !
    ! Extract the rest of the variables
    !

    DO ii=1,npar
       key%shortname = parname(ii)
       CALL soft_check_key(key,readkey,nreadkey_orig)
       IF ( key%pos == -1 ) THEN
         IF ( printlev > 0 ) CALL print_grib_api_key('Missing:',key)
         xx(:,:,i,ii) = misval
       ELSE
         xx(:,:,i,ii) = allfld(:,:,key%pos)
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
    CALL mslphor(geo%nlon,geo%nlat,geo%nlev,1,   &
                 fis,pf,ph,t,q,mslp)

    allfld(:,:,mslp_ind) = mslp(:,:)

    DEALLOCATE(mslp)
    readkey(mslp_ind)%pos = mslp_ind

 ENDIF

 IF ( do_rh .OR. do_td ) THEN

    !
    ! Calculate rh and td
    !

    CALL tabdef

    IF ( do_rh ) THEN
       ALLOCATE(rh(geo%nlon,geo%nlat,geo%nlev))
       CALL qtorh(q,rh,t,ps,af,bf,geo%nlon,geo%nlat,geo%nlev,1)
    ENDIF

    IF ( do_td ) THEN
       ALLOCATE(td(geo%nlon,geo%nlat,geo%nlev))
       CALL qtotd(q,td,ps,af,bf,geo%nlon,geo%nlat,geo%nlev)
    ENDIF
  
 ENDIF

 IF ( do_fi ) THEN 

    ALLOCATE(fi(geo%nlon,geo%nlat,geo%nlev+1))

    !
    ! Calculate geopotential and make sure the top is well defined
    !

    ALLOCATE(ahl(geo%nlev+1)) 
    ahl = ah
    ahl(1) = ah(2)/4._JPRB
    CALL gpocom(fis,ps,t,q,fi,ahl,bh,geo%nlon,geo%nlat,geo%nlev,1)
    DEALLOCATE(ahl)
 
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

    CALL shpcom(geo%nlon*geo%nlat,geo%nlev,      &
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
 ! to given levels and level types
 !

 IF ( do_z ) THEN
    ALLOCATE(  zindex(geo%nlon,geo%nlat,1),   &
             zweights(geo%nlon,geo%nlat,1))
 ENDIF

 DO i=nreadkey-npppkey+1,nreadkey

   SELECT CASE(TRIM(readkey(i)%levtype))

    CASE('heightAboveGroundHighPrecision','heightAboveGround','heightAboveSea')

     IF ( readkey(i)%pos /= -1 .OR.                        &
          ( readkey(i)%level     == 0                .AND. &
            readkey(i)%levtype   /= 'heightAboveSea' .AND. &
            readkey(i)%shortname /= 'h' )) CYCLE
       !
       ! Do the z interpolations
       !
       IF (TRIM(readkey(i)%levtype) == 'heightAboveGroundHighPrecision' ) THEN
        ! readkey(i)%level is in cm
        sca = 0.01_jprb
       ELSE
        ! readkey(i)%level is in  m
        sca = 1._jprb
       ENDIF

       zh = sca*readkey(i)%level*gravit
       
       SELECT CASE(readkey(i)%shortname)
       CASE('z')
          ! Half level variables
          CALL get_zweights(geo%nlon,geo%nlat,geo%nlev+1,    &
                            fi,zh,1,                         &
                            zweights,zindex,vint_z_order,    &
                            (readkey(i)%levtype /= 'heightAboveSea'))
       CASE DEFAULT
          ! Full level variables
          CALL get_zweights(geo%nlon,geo%nlat,geo%nlev+1,    &
                            fif,zh,1,                        &
                            zweights,zindex,vint_z_order,    &
                            (readkey(i)%levtype /= 'heightAboveSea'))
       END SELECT
       
       SELECT CASE(readkey(i)%shortname)
       CASE('bvf','icei2','cb38')
          ! Fields that shouln't be done here

       CASE('pres')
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
          IF ( readkey(i)%levtype == 'heightAboveSea' ) THEN
            allfld(:,:,i)=allfld(:,:,i)
          ELSE
          allfld(:,:,i)=(allfld(:,:,i)-fis(:,:))
          ENDIF
       CASE('h')
          CALL zint(geo%nlon,geo%nlat,geo%nlev+1,    &
                    zweights,zindex,1,               &
                    fif,allfld(:,:,i))
          IF ( readkey(i)%levtype == 'heightAboveSea' .OR. &
               readkey(i)%level   == 0 ) THEN
            allfld(:,:,i)=allfld(:,:,i)/gravit
          ELSE
          allfld(:,:,i)=(allfld(:,:,i)-fis(:,:))/gravit
          ENDIF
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
       CASE('w')
          CALL zint(geo%nlon,geo%nlat,geo%nlev,      &
                    zweights,zindex,1,               &
                    w,allfld(:,:,i))
       CASE('q')
          CALL zint(geo%nlon,geo%nlat,geo%nlev,      &
                    zweights,zindex,1,               &
                    q,allfld(:,:,i))
       CASE('r')
          CALL zint(geo%nlon,geo%nlat,geo%nlev,      &
                    zweights,zindex,1,               &
                    rh,allfld(:,:,i))
       CASE('tcc')

            IF ( readkey(i)%level == 2 .OR.          &
                 readkey(i)%level == 75 ) CYCLE

            CALL zint(geo%nlon,geo%nlat,geo%nlev,    &
                    zweights,zindex,1,               &
                    xx(:,:,:,parpos(i)),             &
                    allfld(:,:,i))
       CASE DEFAULT

          IF ( ALL(parname == '#') ) THEN
            allfld(:,:,i) = misval
          ELSE
            CALL zint(geo%nlon,geo%nlat,geo%nlev,    &
                    zweights,zindex,1,               &
                    xx(:,:,:,parpos(i)),             &
                    allfld(:,:,i))
          ENDIF

       END SELECT

       IF ( readkey(i)%levtype == 'heightAboveSea' ) THEN
         WHERE(fis>zh(1)) allfld(:,:,i) = rmisval
       ENDIF

    CASE ('hybrid')

       SELECT CASE(readkey(i)%shortname)
       CASE('pres')
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%level ) allfld(:,:,i) = pf(:,:,ii)
             ENDDO
          ENDIF
       CASE('z')
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%level ) allfld(:,:,i) = &
                fif(:,:,ii) - fis(:,:)
             ENDDO
          ENDIF
       CASE('h')
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%level ) allfld(:,:,i) = &
                (fif(:,:,ii) - fis(:,:)) / gravit
             ENDDO
          ENDIF
       CASE('td')
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%level ) allfld(:,:,i) = td(:,:,ii)
             ENDDO
          ENDIF
       CASE('w')
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%level ) allfld(:,:,i) = w(:,:,ii)
             ENDDO
          ENDIF
       CASE('q')
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%level ) allfld(:,:,i) = q(:,:,ii)
             ENDDO
          ENDIF
       CASE('r')
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%level ) allfld(:,:,i) = rh(:,:,ii)
             ENDDO
          ENDIF
       END SELECT

    CASE ('isobaricInhPa')

    !
    ! Do not reinterpolate variables found in file
    !

    IF ( readkey(i)%pos /= -1  ) CYCLE

    SELECT CASE(readkey(i)%shortname)

    CASE('z','gh')
       !
       ! Calculate geopotential and make sure the top is well defined
       !
       ALLOCATE(ahl(geo%nlev+1))
       ahl = ah
       ahl(1) = ah(2)/4._JPRB
       CALL fipint(fi,ps,fis,t2m,                     &
                   geo%nlon,geo%nlat,geo%nlev,1,      &
                   100._jprb*readkey(i)%level,        &
                   allfld(:,:,i),ahl,bh)
 
       ! Geopotential height
       SELECT CASE(readkey(i)%shortname)
         CASE('gh')
           allfld(:,:,i)=allfld(:,:,i)/gravit
       END SELECT
       DEALLOCATE(ahl)
 
    CASE('t')

       CALL tpint(t,ps,t2m,fis,                        &
                  geo%nlon,geo%nlat,geo%nlev,1,        &
                  100._jprb*readkey(i)%level,          &
                  allfld(:,:,i),af,bf)
 
    CASE('td')

       CALL xpint(ps,td,geo%nlon,geo%nlat,geo%nlev,1,  &
                  100._jprb*readkey(i)%level,          &
                  allfld(:,:,i),1.0_jprb,af,bf)

     CASE('w')


       CALL xpint(ps,w,geo%nlon,geo%nlat,geo%nlev,1,   &
                  100._jprb*readkey(i)%level,          &
                  allfld(:,:,i),1.0_jprb,af,bf)

    CASE('q')
       CALL xpint(ps,q,geo%nlon,geo%nlat,geo%nlev,1,   &
                  100._jprb*readkey(i)%level,          &
                  allfld(:,:,i),1.0_jprb,af,bf)
 
    CASE('r')

       CALL xpint(ps,rh,geo%nlon,geo%nlat,geo%nlev,1,  &
                  100._jprb*readkey(i)%level,          &
                  allfld(:,:,i),1.0_jprb,af,bf)

    CASE('pres')

       CALL xpint(ps,pf,geo%nlon,geo%nlat,geo%nlev,1,  &
                  100._jprb*readkey(i)%level,          &
                  allfld(:,:,i),1.0_jprb,af,bf)

    CASE DEFAULT

       ! All other variables
       CALL xpint(ps,xx(:,:,:,parpos(i)), &
                  geo%nlon,geo%nlat,geo%nlev,1,          &
                  100._jprb*readkey(i)%level,            &
                  allfld(:,:,i),1.0_jprb,af,bf)
 
    END SELECT

    END SELECT

 ENDDO

 !
 ! Clear memory
 !

 IF (ALLOCATED(q)   ) DEALLOCATE(q)
 IF (ALLOCATED(t)   ) DEALLOCATE(t)
 IF (ALLOCATED(w)   ) DEALLOCATE(w)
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
 IF (ALLOCATED(t2m) ) DEALLOCATE(t2m)
 IF (ALLOCATED(zindex) ) DEALLOCATE(zindex)
 IF (ALLOCATED(zweights) ) DEALLOCATE(zweights)

 RETURN

END SUBROUTINE postp_pressure_level
