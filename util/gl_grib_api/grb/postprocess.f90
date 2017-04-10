SUBROUTINE postprocess(nreadkey,npppkey,do_plev,allfld,fid)
 
 ! 
 ! Post process variables from a HARMONIE model state file
 ! or a HIRLAM grib file. The identificaion of paramters are
 ! done throught their GRIB1 paramID.
 ! 
 ! Ulf Andrae, SMHI, Jan 2012
 !

 USE typez,            ONLY: grib_api_key,geometry
 USE konstants,        ONLY: radi,gconv
 USE glkind,           ONLY: jpim,jprb
 USE grib_api_list,    ONLY: glist,soft_check_key
 USE namelist_control, ONLY: readkey,outgeo,rmisval, &
                             printlev,iforce
 USE rotations

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN   ) :: fid,nreadkey,npppkey
 LOGICAL,            INTENT(INOUT) :: do_plev
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local variable

 INTEGER(KIND=jpim) :: ikey,i,j,u_ind,v_ind,nreadkey_orig
 REAL(KIND=jprb), ALLOCATABLE :: ugeo(:,:),vgeo(:,:)
 LOGICAL            :: just_copy

 TYPE(grib_api_key) :: inkey,climkey
 TYPE(geometry) :: rotgeo

 !------------------------------------------------------------------------------
 
 !
 ! Init
 !

 CALL init_grib_api_key(1,inkey)
 CALL init_grib_api_key(1,climkey)

 !        
 ! Loop over all postprocessing variables.
 ! I.e. the ones that have been defined in the pppkey.
 ! Restore the old nreadkey for usage further down
 !

 nreadkey_orig = nreadkey-npppkey

 DO j=nreadkey_orig+1,nreadkey

   IF (readkey(j)%pos == -1 ) THEN

     inkey%tri = 0
     just_copy = .FALSE.

     SELECT CASE(readkey(j)%shortname)

     CASE('tcc')

        !
        ! Fog
        !

        IF ( readkey(j)%level   == 2     .AND.   &
             readkey(j)%levtype == 'heightAboveGround') THEN

           inkey%shortname = readkey(j)%shortname
           inkey%level     = outgeo%nlev
           inkey%levtype   = 'hybrid'

           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 ) allfld(:,:,j) = allfld(:,:,inkey%pos)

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
        CALL soft_check_key(inkey,readkey,nreadkey,.TRUE.)
        u_ind=inkey%pos

        inkey%shortname = 'v'
        inkey%level     = readkey(j)%level
        inkey%levtype   = readkey(j)%levtype
        CALL soft_check_key(inkey,readkey,nreadkey,.TRUE.)
        v_ind=inkey%pos

        IF ( u_ind /= -1 .AND. v_ind /= -1 ) THEN
           IF ( readkey(j)%shortname == 'wdir' ) THEN

             ! First rotate winds to geographical components
             ! The is done by the -gridtype setting

             do_prepare_rotation = .TRUE.
             rotate_a_field      = .TRUE.
             rotgeo = outgeo
             rotgeo%gridtype = '-'//TRIM(rotgeo%gridtype)

             ALLOCATE(ugeo(outgeo%nlon,outgeo%nlat), &
                      vgeo(outgeo%nlon,outgeo%nlat))
  
             CALL rotate_winds(outgeo,rotgeo,        &
                allfld(:,:,u_ind),allfld(:,:,v_ind), &
                ugeo,vgeo)

             allfld(:,:,j) = ATAN2(ugeo,vgeo)/radi + 180._jprb

             CALL clear_rotation
             DEALLOCATE(ugeo,vgeo)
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
        CALL soft_check_key(inkey,readkey,nreadkey)
        u_ind=inkey%pos

        inkey%shortname = 'vgst'
        inkey%level     = readkey(j)%level
        inkey%levtype   = readkey(j)%levtype
        inkey%tri       = readkey(j)%tri
        CALL soft_check_key(inkey,readkey,nreadkey)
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
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,j)  = allfld(:,:,inkey%pos) / gconv
           IF (printlev > 1 ) CALL print_grib_api_key('Rescale:',inkey)
        ENDIF

     CASE('psct','pstb','pstbc','pscw')

        !
        ! Create pseudo satellite variables
        !

        CALL pre_pseudo_sat(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('cb','ct')

        !
        ! Calculate cloud base or cloud top
        !

        CALL prep_cloud_base_top(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('msca')

        !
        ! Calculate mask of significant cloud amount
        !

        CALL prep_cloud_base_top(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE('tp','tpsolid')

        !
        ! Total liquid or solid precipitation
        !

        IF ( readkey(j)%level /= 0 ) THEN
           inkey = readkey(j)
           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 .AND. inkey%pos /= j) THEN
              allfld(:,:,j) = allfld(:,:,inkey%pos)
           ENDIF
           CYCLE
        ENDIF

        ! Set time range indicator 
        readkey(j)%tri = 4

        IF ( readkey(j)%shortname == 'tp' ) THEN
          inkey%shortname = 'tp'
        ELSE
          inkey%shortname = 'tpsolid'
        ENDIF

        inkey%level   = 0
        inkey%levtype = 'heightAboveGround'
        inkey%tri     = 4 
        CALL soft_check_key(inkey,readkey,nreadkey)
        ikey = inkey%pos
        allfld(:,:,ikey)=0._jprb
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
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF
           ! Accumulated graupel
           inkey%shortname = 'grpl'
           inkey%level     = 0
           inkey%levtype   = 'heightAboveGround'
           inkey%tri       = 4 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF
           ! Accumulated hail
           inkey%shortname = 'hail'
           inkey%level     = 0
           inkey%levtype   = 'heightAboveGround'
           inkey%tri       = 4 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF
           IF ( readkey(j)%shortname == 'tp' ) THEN
             ! Accumulated rain
             inkey%shortname = 'rain'
             inkey%level     = 0
             inkey%levtype   = 'heightAboveGround'
             inkey%tri       = 4 
             CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
             IF ( inkey%pos /= -1 ) THEN
               allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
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
           ! SURFPREC.EAU.CON:cf    Accumulated convective rain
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
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated large scale snow
           inkey%shortname = 'lsf'
           inkey%level     = 0
           inkey%levtype   = 'heightAboveGround'
           inkey%tri       = 4 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           IF ( readkey(j)%shortname == 'tp' ) THEN

             ! Accumulated stratiform rain
             inkey%shortname = 'srain'
             inkey%level     = 0
             inkey%levtype   = 'heightAboveGround'
             inkey%tri       = 4 
             CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
             IF ( inkey%pos /= -1 ) THEN
                allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
             ENDIF
  
             ! Accumulated convective rain
             inkey%shortname = 'cr'
             inkey%level     = 0
             inkey%levtype   = 'heightAboveGround'
             inkey%tri       = 4 
             CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
             IF ( inkey%pos /= -1 ) THEN
                allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
             ENDIF

           ENDIF

        ENDIF

     CASE('snow')

        IF ( readkey(j)%levtype == 'entireAtmosphere' ) THEN 

         !
         ! Vertical integral of snow
         !

         CALL column_integral(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

        ELSEIF ( readkey(j)%levtype == 'hybrid' .OR. readkey(j)%levtype == 'heightAboveGroundHighPrecision' ) THEN 
          just_copy = .TRUE.
        ELSE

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

        ENDIF

     CASE('prtp')

          !
          ! Calculate precipitation type
          !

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

     CASE('mld')
   
          !
          ! Calculate boundary layer height
          !

          CALL boundary_layer_height(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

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

     CASE('cwat','ciwc','rain','grpl')

          !
          ! Calculate column integral of cloud water, cloud ice, rain 
          ! or graupel. (Snow is calculated in 184 branch)
          !

          IF ( readkey(j)%levtype == 'entireAtmosphere' ) THEN
           CALL column_integral(fid,j,nreadkey,readkey(1:nreadkey),outgeo,allfld)
          ELSE
           just_copy = .TRUE.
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
        CALL soft_check_key(inkey,readkey,nreadkey)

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

 RETURN

END SUBROUTINE postprocess
