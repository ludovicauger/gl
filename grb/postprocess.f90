SUBROUTINE postprocess(nreadkey,npppkey,do_plev,allfld,fid)
 
 ! 
 ! Post process variables from a HARMONIE model state file
 ! or a HIRLAM grib file. The identificaion of parameters are
 ! done throught their shortName.
 ! 
 ! Ulf Andrae, SMHI, Jan 2012
 !

 USE glkind,           ONLY: jpim,jprb
 USE typez,            ONLY: grib_api_key,geometry
 USE konstants,        ONLY: radi,gconv,clear_helpers, &
                             lprep_helpers
 USE grib_api_list,    ONLY: glist,soft_check_key,init_grib_api_key,print_grib_api_key
 USE namelist_control, ONLY: readkey,outgeo,rmisval, &
                             printlev,iforce,cape_version, &
                             uvrelativetogrid
 USE rotations,        ONLY: do_prepare_rotation, clear_rotation, &
                             rotate_a_field,rotate_winds

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN   ) :: fid,nreadkey,npppkey
 LOGICAL,            INTENT(INOUT) :: do_plev
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local variable

 INTEGER(KIND=jpim) :: i,j,u_ind,v_ind,nreadkey_orig
 REAL(KIND=jprb), ALLOCATABLE :: tmp1(:,:),tmp2(:,:)
 LOGICAL            :: just_copy
 CHARACTER(LEN=30)  :: shortname

 TYPE(grib_api_key) :: inkey,climkey
 TYPE(geometry) :: rotgeo

 !------------------------------------------------------------------------------
 
 !
 ! Init
 !

 CALL init_grib_api_key(inkey)
 CALL init_grib_api_key(climkey)

 !        
 ! Loop over all postprocessing variables.
 ! I.e. the ones that have been defined in the pppkey.
 ! Restore the old nreadkey for usage further down
 !

 nreadkey_orig = nreadkey-npppkey

 DO j=nreadkey_orig+1,nreadkey

   IF (readkey(j)%pos == -1 ) THEN

     IF ( printlev > 1 ) WRITE(6,*)'Process:',&
     TRIM(readkey(j)%shortname),readkey(j)%level,TRIM(readkey(j)%levtype)

     inkey%tri = 0
     just_copy = .FALSE.

     SELECT CASE(readkey(j)%shortname)

     CASE('tcc')

        IF ( readkey(j)%level   == 2     .AND.   &
             readkey(j)%levtype == 'heightAboveGround') THEN

           !
           ! Fog
           !

           inkey%shortname = readkey(j)%shortname
           inkey%level     = outgeo%nlev
           inkey%levtype   = 'hybrid'

           CALL soft_check_key(inkey,readkey,nreadkey_orig)
           IF ( inkey%pos /= -1 ) allfld(:,:,j) = allfld(:,:,inkey%pos)

        ELSEIF ( readkey(j)%level   == 75     .AND.   &
                 readkey(j)%levtype == 'heightAboveGround') THEN

           !
           ! Clouds below 7500m
           !

           IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
           CALL prep_cloud_base_top(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

        ELSE
         just_copy = .TRUE.
        END IF

     CASE('ws','wdir')

        !
        ! Wind speed or direction
        !

        inkey%shortname = 'u'
        inkey%level     = readkey(j)%level
        inkey%levtype   = readkey(j)%levtype
        CALL soft_check_key(inkey,readkey,nreadkey_orig,.TRUE.)
        u_ind=inkey%pos

        inkey%shortname = 'v'
        inkey%level     = readkey(j)%level
        inkey%levtype   = readkey(j)%levtype
        CALL soft_check_key(inkey,readkey,nreadkey_orig,.TRUE.)
        v_ind=inkey%pos

        IF ( u_ind /= -1 .AND. v_ind /= -1 ) THEN
           IF ( readkey(j)%shortname == 'wdir' ) THEN

            IF ( readkey(u_ind)%uvrelativetogrid == 1 .AND. &
                 readkey(v_ind)%uvrelativetogrid == 1 .AND. &
                 uvrelativetogrid == 1 ) THEN
             ! Rotate winds to geographical components
             ! The is done by the -gridtype setting
             ! If the global uvrelativetogrid = 0, then u and v have been
             ! rotated already

             do_prepare_rotation = .TRUE.
             rotate_a_field      = .TRUE.
             rotgeo = outgeo
             rotgeo%gridtype = '-'//TRIM(rotgeo%gridtype)

             ALLOCATE(tmp1(outgeo%nlon,outgeo%nlat), &
                      tmp2(outgeo%nlon,outgeo%nlat))
  
             CALL rotate_winds(outgeo,rotgeo,        &
                allfld(:,:,u_ind),allfld(:,:,v_ind), &
                tmp1,tmp2)

             allfld(:,:,j) = ATAN2(tmp1,tmp2)/radi + 180._jprb
             CALL clear_rotation
             DEALLOCATE(tmp1,tmp2)

            ELSE

             allfld(:,:,j) = ATAN2(allfld(:,:,u_ind), &
                                   allfld(:,:,v_ind))/radi + 180._jprb

            ENDIF

           ELSE
              allfld(:,:,j) = SQRT(allfld(:,:,u_ind)**2 + allfld(:,:,v_ind)**2)
           END IF
        ELSE
          allfld(:,:,j) = rmisval
          WRITE(6,*)'Missing U or V for wind speed',u_ind,v_ind
        ENDIF

     CASE('fg')

        !
        ! Wind gust
        !

        inkey%shortname = 'ugst'
        inkey%level     = readkey(j)%level
        inkey%levtype   = readkey(j)%levtype
        inkey%tri       = readkey(j)%tri
        CALL soft_check_key(inkey,readkey,nreadkey_orig)
        u_ind=inkey%pos

        inkey%shortname = 'vgst'
        inkey%level     = readkey(j)%level
        inkey%levtype   = readkey(j)%levtype
        inkey%tri       = readkey(j)%tri
        CALL soft_check_key(inkey,readkey,nreadkey_orig)
        v_ind=inkey%pos
        IF ( u_ind /= -1 .AND. v_ind /= -1 ) THEN
           allfld(:,:,j) = SQRT(allfld(:,:,u_ind)**2 + allfld(:,:,v_ind)**2)
        ELSE
           allfld(:,:,j) = rmisval
           WRITE(6,*)'Missing U or V for wind gust',u_ind,v_ind
        ENDIF

     CASE('sf')

        !
        ! Snow depth
        ! Rescale kg/m2 -> m3/m3
        ! This is only done if we are doing postprocessing!
        !

        inkey = readkey(j)
        CALL soft_check_key(inkey,readkey,nreadkey_orig)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,j)  = allfld(:,:,inkey%pos) / gconv
           IF (printlev > 1 ) CALL print_grib_api_key('Rescale:',inkey)
        ENDIF

     CASE('psct','pstb','pstbc','pscw')

        !
        ! Create pseudo satellite variables
        !

        CALL pre_pseudo_sat(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('cb','ct','cb38','msca')

        !
        ! Calculate cloud base or cloud top
        !

        IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
        CALL prep_cloud_base_top(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('lhf')

        !
        ! Calculate net latent heat flux
        !

        i=0
        inkey%shortname = 'lhe'
        inkey%level     = 000
        inkey%levtype   = 'heightAboveGround'
        inkey%tri       = 004 
        CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,j) = allfld(:,:,inkey%pos)
           i = i + 1
        ENDIF

        inkey%shortname = 'lhsub'
        CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
           i = i + 1
        ENDIF

        IF ( i /= 2 ) allfld(:,:,j) = rmisval


     CASE('tp','tpsolid')

        !
        ! Total liquid or solid precipitation
        !

        IF ( readkey(j)%level /= 0 ) THEN
           inkey = readkey(j)
           CALL soft_check_key(inkey,readkey,nreadkey_orig)
           IF ( inkey%pos /= -1 .AND. inkey%pos /= j) THEN
              allfld(:,:,j) = allfld(:,:,inkey%pos)
           ENDIF
           CYCLE
        ENDIF

        ! Set time range indicator 
        readkey(j)%tri = 4

        allfld(:,:,j)=0._jprb

        ! Accumulated snow
        inkey%shortname = 'snow'
        inkey%level     = 0
        inkey%levtype   = 'heightAboveGround'
        inkey%tri       = 4 
        CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)

        IF ( inkey%pos /= -1 ) THEN

           !
           ! AROME 
           ! Calculate total precipitation 
           !

           IF ( printlev > 1 ) THEN
             IF ( readkey(j)%shortname == 'tp' ) THEN
               WRITE(6,*) ' Calculate total precip. from rain+snow+graupel+hail for AROME '
             ELSE
               WRITE(6,*) ' Calculate total solid precip. from snow+graupel+hail for AROME '
             ENDIF
           ENDIF

           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated graupel
           inkey%shortname = 'grpl'
           inkey%level     = 0
           inkey%levtype   = 'heightAboveGround'
           inkey%tri       = 4 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated hail
           inkey%shortname = 'hail'
           inkey%level     = 0
           inkey%levtype   = 'heightAboveGround'
           inkey%tri       = 4 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
           ENDIF
           IF ( readkey(j)%shortname == 'tp' ) THEN
             ! Accumulated rain
             inkey%shortname = 'rain'
             inkey%level     = 0
             inkey%levtype   = 'heightAboveGround'
             inkey%tri       = 4 
             CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
             IF ( inkey%pos /= -1 ) THEN
               allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
             ENDIF
           ENDIF

        ELSE

           !
           ! ALARO or ALADIN?
           ! Calculate total precipitation from
           ! 
           ! SURFPREC.NEI.CON:csf   Accumulated convective snow
           ! SURFPREC.NEI.GEC:lsf   Accumulated stratiform Snow
           ! SURFPREC.EAU.GEC:srain Accumulated stratiform rain
           ! SURFPREC.EAU.CON:crain Accumulated convective rain
           !

           IF ( printlev > 1 ) THEN
             IF ( readkey(j)%shortname == 'tp' ) THEN
               WRITE(6,*) ' Calculate total precip. for ALARO'
             ELSE
               WRITE(6,*) ' Calculate total solid precip. for ALARO'
             ENDIF
           ENDIF

           ! Accumulated convective snow
           inkey%shortname = 'csf'
           inkey%level     = 0
           inkey%levtype   = 'heightAboveGround'
           inkey%tri       = 4 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated large scale snow
           inkey%shortname = 'lsf'
           inkey%level     = 0
           inkey%levtype   = 'heightAboveGround'
           inkey%tri       = 4 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
           ENDIF

           IF ( readkey(j)%shortname == 'tp' ) THEN

             ! Accumulated stratiform rain
             inkey%shortname = 'srain'
             inkey%level     = 0
             inkey%levtype   = 'heightAboveGround'
             inkey%tri       = 4 
             CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
             IF ( inkey%pos /= -1 ) THEN
                allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
             ENDIF
  
             ! Accumulated convective rain
             inkey%shortname = 'crain'
             inkey%level     = 0
             inkey%levtype   = 'heightAboveGround'
             inkey%tri       = 4 
             CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
             IF ( inkey%pos /= -1 ) THEN
                allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
             ENDIF

           ENDIF

        ENDIF

     CASE('snow')

         !
         ! Total snow
         !

         ! Set time range indicator 

         ! Accumulated snow
         inkey%shortname = 'snow'
         inkey%level     = 0
         inkey%levtype   = 'heightAboveGround'
         inkey%tri       = 4 
         CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)

         IF ( inkey%pos /= -1 ) THEN

           !
           ! AROME 
           ! Total snow is already available, just make a copy
           !
           allfld(:,:,j)=allfld(:,:,inkey%pos)

         ELSE

           readkey(j)%tri = 4
           allfld(:,:,j)=0._jprb

            !
            ! ALARO or ALADIN?
            ! Calculate total precipitation from
            ! 
            ! SURFPREC.NEI.CON:078 Accumulated convective snow
            ! SURFPREC.NEI.GEC:079 Accumulated stratiform Snow
            !
 
            ! Accumulated convective snow
            inkey%shortname = 'csf'
            inkey%level     = 0
            inkey%levtype   = 'heightAboveGround'
            inkey%tri       = 4 
            CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
            IF ( inkey%pos /= -1 ) THEN
               allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
            ENDIF

            ! Accumulated large scale snow
            inkey%shortname = 'lsf'
            inkey%level     = 0
            inkey%levtype   = 'heightAboveGround'
            inkey%tri       = 4 
            CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
            IF ( inkey%pos /= -1 ) THEN
               allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
            ENDIF

         ENDIF

     CASE('td')

          !
          ! Calculate 2m dewpoint
          !

          IF ( readkey(j)%level   == 2     .AND.          &
               readkey(j)%levtype == 'heightAboveGround') THEN
            CALL dewpoint(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)
          ENDIF

     CASE('hti')
          !
          ! Calculate Helicopter Triggered lightning Index
          !

          IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
          CALL hti(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)
      
     CASE('transmit')
          !
          ! Calculate Transmittance
          !
          
          IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
          CALL transmittance(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('prtp')

          !
          ! Calculate precipitation type
          !

          IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
          CALL prectype(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('lgt')

          IF ( readkey(j)%levtype == 'entireAtmosphere' ) THEN

            !
            ! Calculate lightning intensity
            !

            CALL lightning(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

          ENDIF

     CASE('vis')

          !
          ! Calculate visibility
          !

          CALL prep_visibility(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('probfr')

          !
          ! Calculate probability of freezing rain
          !

          CALL probfz(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('probth')

          !
          ! Calculate probability of thunder
          !

          CALL probts(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)


     CASE('mld')
   
          !
          ! Calculate boundary layer height
          !

          IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
          CALL boundary_layer_height(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('icei2')
 
          !
          ! Calculate new icing index for different height intervalls
          !

          IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
          CALL icing2(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('icei')
 
          IF ( readkey(j)%levtype == 'heightAboveGround' ) THEN

            !
            ! Calculate icing index
            !

            CALL icing(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

          ELSE

            WRITE(6,*)'This level type not allowed for icing index',readkey(j)%levtype 
            CALL abort

          ENDIF
     CASE('lmxice','mxicegr','blice','tlice')

          !
          ! Calculate level for max icing index whole column. Max index and
          ! and base/top are also stored
          !

          IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
          CALL icing3(j,nreadkey,17,readkey(1:nreadkey),outgeo,allfld)

     CASE('lmxws','maxucol','maxvcol')

          !
          ! Calculate height of max wind speed and also u- and v-components at
          ! that height

          IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
          CALL maxwind(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('cat')

          !
          ! Calculate index for clear air turbulence (Ellrod2 index)
          !

          IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
          CALL cat(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('cat_maxlev','cat_max','cat_b','cat_t')

          !
          ! Calculate level for max cat with Ellrod2 index. Max index and
          ! and base/top are also stored
          !

          IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
          CALL maxcat(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('bvf')

          !
          ! Calculate Brunt-Vaisala frequency
          !

          IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
          CALL bvf(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)


     CASE('cwat_vint','ciwc_vint','rain_vint','grpl_vint','snow_vint')

          !
          ! Calculate column integral of cloud condensates
          !

          ALLOCATE(tmp1(outgeo%nlon,outgeo%nlat))
          shortname = readkey(j)%shortname(1:4)//'_cond'
          CALL get_column_integral(fid,shortname,nreadkey,readkey(1:nreadkey), &
                                   outgeo,allfld,tmp1)
          allfld(:,:,j) = tmp1 
          DEALLOCATE(tmp1)

     CASE('wvint')

          !
          ! Calculate column integral of total water vapour
          !

          ALLOCATE(tmp1(outgeo%nlon,outgeo%nlat))
          shortname = 'q'
          CALL get_column_integral(fid,shortname,nreadkey,readkey(1:nreadkey), &
                                   outgeo,allfld,tmp1)
          allfld(:,:,j) = tmp1 
          DEALLOCATE(tmp1)

     CASE('cape')

       !
       ! Calculate CAPE
       !
       ! Check first if CAPE is already read from file

       inkey = readkey(j)
       CALL soft_check_key(inkey,readkey(1:nreadkey),nreadkey)
       
       IF ( inkey%pos /= -1 .AND. inkey%pos /= j ) THEN
         IF ( printlev > 0 ) WRITE(*,*) 'CAPE found in file'
         allfld(:,:,j)=allfld(:,:,inkey%pos)
       ELSE
         ! Calculate CAPE
         IF ( printlev > 0 ) WRITE(*,*) &
         'Enabling CAPE computation cape_version:',cape_version

         SELECT CASE(cape_version)
         CASE(0)
          CALL cape(j,nreadkey,readkey(1:nreadkey),outgeo, &
                 glist(fid)%afull,glist(fid)%bfull,allfld)
         CASE(1)
           IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
           CALL convec_ec('CAPE',j,nreadkey,readkey(1:nreadkey),outgeo, &
                          glist(fid)%afull,glist(fid)%bfull, &
                          glist(fid)%ahalf,glist(fid)%bhalf,allfld)
         CASE DEFAULT
           CALL ABORT
         END SELECT
       ENDIF

     CASE('cin')
       ! Calculate CIN
       inkey = readkey(j)
       CALL soft_check_key(inkey,readkey(1:nreadkey),nreadkey)
       IF ( inkey%pos /= -1 .AND. inkey%pos /= j ) THEN
         IF ( printlev > 0 ) WRITE(*,*) '*CIN found in file'
         allfld(:,:,j)=allfld(:,:,inkey%pos)
       ELSE

         IF ( printlev > 0 ) WRITE(*,*) 'Enabling CIN computation'

         IF (lprep_helpers) CALL prep_pressure(fid,nreadkey,allfld)
         CALL convec_ec('CIN',j,nreadkey,readkey(1:nreadkey),outgeo, &
                        glist(fid)%afull,glist(fid)%bfull, &
                        glist(fid)%ahalf,glist(fid)%bhalf,allfld)

       ENDIF

     CASE DEFAULT

        just_copy = .TRUE.

     END SELECT

     IF ( just_copy ) THEN

        !
        ! If nothing special requested for this variable
        ! copy from a previous position. This allows us to extract 
        ! a subset of data from a file using pppkey only
        ! with lwrite_pponly = T
        !

        inkey = readkey(j)
        CALL soft_check_key(inkey,readkey,nreadkey_orig)
        IF ( inkey%pos /= -1 .AND. inkey%pos /= j) THEN
           allfld(:,:,j) = allfld(:,:,inkey%pos)
        ENDIF

     ENDIF

     !
     ! Interpolate to pressure or z levels
     ! We loop over all variables inside
     ! the routine so this has to be called 
     ! only once
     !

     IF (  do_plev ) THEN

         CALL postp_pressure_level(nreadkey,npppkey,readkey(1:nreadkey),      &
                                   outgeo,                            &
                                   glist(fid)%ahalf,glist(fid)%bhalf, &
                                   glist(fid)%afull,glist(fid)%bfull, &
                                   allfld)
         do_plev = .FALSE.

     ENDIF

     !
     ! Fill MUSC forcing fields by coupling them with
     ! their corresponding parameter
     !

     IF ( readkey(j)%faname(5:8) == 'FORC' ) THEN
       READ(readkey(j)%faname(9:11),'(I3.3)')i

       IF ( iforce(i) /= -1 ) THEN
         inkey = readkey(j)
         inkey%pid = iforce(i)
         CALL soft_check_key(inkey,readkey,nreadkey,.TRUE.)
         IF ( inkey%pos /= -1 ) THEN
            allfld(:,:,j) = allfld(:,:,inkey%pos)
         ELSE
            CALL print_grib_api_key('Could not find:',inkey)
            CALL abort
         ENDIF
       ENDIF
     ENDIF

   ENDIF !  IF (readkey(j)%pos == -1 ) THEN

 ENDDO

 ! Clear helper memory
 CALL clear_helpers

 RETURN

END SUBROUTINE postprocess
