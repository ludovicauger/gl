SUBROUTINE any2any(infile,outfile)
 
 !
 ! This subroutine can:
 !
 ! Interpolate  from projection (0,3,5,10) to (0,3,5,10)
 ! Rotate winds from projection (0,3,5,10) to (0,3,5,10)
 ! Project on spectral space
 ! Output as GRIB, FA, lfi or single ascii grindpoint file
 !
 ! Ulf Andrae, 2004-2008, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb

 USE typez,     ONLY : geometry,grib_api_key,trans

 USE konstants, ONLY : refpres,degm,radi

 USE grib_api_list, ONLY : glist,lgribprint,lgribinfo,                  &
                           soft_check_key,lmakemean

 USE fa_and_grib,  ONLY : find_fa

 USE interpol,  ONLY : clear_interpol,setup_interpol,setup_weights,     &
                       interpolate,resample, is_a_field,demand_inside,  &
                       gp_lat,gp_lon,lat_ind,lon_ind,int_print,         &
                       missing_data

 USE rotations, ONLY : rotate_winds,rotate_a_field,rp_lat,rp_lon,       &
                       clear_rotation 

 USE namelist_control, ONLY : outgeo,readkey,pppkey,                    &
                              order,                                    &
                              input_format,output_format,               &
                              gplat,gplon,linterp_field,                &
                              lphys_area,printlev,lpp_2d,               &
                              write_gmt,ldemand_inside,lresample,       &
                              rmisval

 USE konstants, ONLY : gconv,rd1

 USE output_control, ONLY : setup_output

 USE uv_buffer

#ifdef ALADIN
 USE cadre, ONLY : xundef
#endif

 IMPLICIT NONE


 ! Input

 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile


 ! Local

 INTEGER(KIND=jpim) :: i,j,jj,iret, &
            fid,ounit,              &
            nreadkey,npppkey,       &
            u_ind,v_ind,            &
            uv_rot_cnt

 INTEGER(KIND=jpim), ALLOCATABLE :: uv_rot_ind(:)

 REAL(KIND=jprb)    :: insize,outsize

 REAL(KIND=jprb),    ALLOCATABLE :: infld(:,:),uout(:,:),vout(:,:), &
                         allfld(:,:,:),tmpfld(:,:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:),ltmp_resample(:,:)

 TYPE (grib_api_key)  :: inkey
 TYPE (geometry)      :: ingeo,filegeo

 ! Function

 LOGICAL :: geo_diff,rot_diff
 
 LOGICAL :: lmakemean_local,lwrap,do_plev,low_mem

 ! ----------------------------------------------------------------
 ounit = 31

 low_mem = .FALSE.

 !
 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.
 lmakemean_local = lmakemean

 lmakemean = .FALSE.
 SELECT CASE(TRIM(input_format))

 CASE('GRIB','grib')
    CALL gropen(fid,infile)
#ifdef ALADIN
 CASE('FA','fa','LFI','lfi')
    CALL fa_or_lfi(infile,fid)
#endif
 CASE DEFAULT
    WRITE(6,*)'This should not happen in any2any'
    CALL abort
 END SELECT 

 lmakemean = lmakemean_local

 ingeo   = glist(fid)%geo
 filegeo = glist(fid)%geo

 !
 ! We cannot yet write to rotated Mercator in GRIB
 !

 IF ( ingeo%gridtype == 'rotated_mercator' .AND. TRIM(output_format) == 'GRIB' ) THEN
    WRITE(6,*)
    WRITE(6,*)'GRIB output of rotated Mercator projection not yet implemented'
    WRITE(6,*)
    CALL abort
 ENDIF

 !
 ! Adjust output domain according to namelist choices
 !

 lwrap = .FALSE.
 CALL adjust_area(ingeo,outgeo,lwrap)
 CALL same_geo(ingeo,outgeo,geo_diff,rot_diff)

 !
 ! Setup read list according to readkey
 ! Copy date and time to the inkey
 !

 CALL setup_readkey(fid,nreadkey,npppkey,do_plev)

 inkey = readkey(1)

 !
 ! Check if we can do this cheap
 ! low_mem = T means we write every field 
 ! once it's read
 ! low_mem = F means we first read everything
 ! possibly does some postprocessing 
 ! and finally write the result
 !

 low_mem = (                                          &
             ( linterp_field ) .AND.                  &
             ( .NOT. do_plev ) .AND.                  &
             ( npppkey == 0  ) .AND.                  &
             ( TRIM(output_format) == 'GRIB' ) .AND.  &
             ( TRIM(input_format ) /= 'LFI' )         &
           )

 IF ( low_mem ) THEN
    CALL setup_output(outgeo,glist(fid)%geo%nlev,glist(fid)%ahalf,glist(fid)%bhalf,  &
                      outfile,infile,output_format,ounit)
    IF ( rot_diff ) CALL setup_uv_buffer(outgeo%nlon,outgeo%nlat,nreadkey,readkey)
 ENDIF

 !
 ! Setup interpolation
 !

 IF (geo_diff) THEN

    int_print = printlev
    WRITE(6,*)
    WRITE(6,*)'Prepare for interpolation'
    WRITE(6,*)

    ! Setup the interpolation weights
    CALL clear_interpol
    missing_data = rmisval

    ALLOCATE(ltmp(ingeo%nlon,ingeo%nlat))
    ltmp = .TRUE.

    IF (.NOT. linterp_field) THEN

       ! This is gridpoint interpolations
       is_a_field = linterp_field
       ALLOCATE(gp_lat(outgeo%nlon),gp_lon(outgeo%nlon))
       gp_lat = gplat(1:outgeo%nlon)
       gp_lon = gplon(1:outgeo%nlon)

       !
       ! Unless user has selected else force output to GP_ASCII
       ! GRIB is not an option for geo point output (yet)
       !

       IF ( TRIM(output_format) == 'GRIB' ) output_format = 'GP_ASCII'

    ENDIF

    IF ( lresample ) THEN

       demand_inside = .FALSE.

       ! Make resolution comparison in meters
       insize  =  ingeo%dlat
       outsize = outgeo%dlat

       IF ( insize  < 5._jprb ) insize  = insize * 110000._jprb
       IF ( outsize < 5._jprb ) outsize = outsize * 110000._jprb

       IF ( insize > outsize ) THEN

          !
          ! Interpolation
          !

          CALL setup_interpol(ingeo,outgeo)
          CALL setup_weights(0,outgeo,ingeo,ltmp)
          IF ( printlev > 1 ) WRITE(6,*)'Output is interpolated'

       ELSE

          !
          ! Average
          !

          ALLOCATE(ltmp_resample(outgeo%nlon,outgeo%nlat))
          ltmp_resample = .TRUE.
          CALL setup_interpol(outgeo,ingeo)
          CALL setup_weights(0,ingeo,outgeo,ltmp_resample)
          DEALLOCATE(ltmp_resample)
          IF ( printlev > 1 ) WRITE(6,*)'Output is averaged'

       ENDIF

    ELSE

       !
       ! Normal interpolation
       !

       demand_inside = ldemand_inside
       CALL setup_interpol(ingeo,outgeo)
       CALL setup_weights(order,outgeo,ingeo,ltmp)

    ENDIF

 ENDIF

 ! Allocate fields
 ALLOCATE( infld( ingeo%nlon, ingeo%nlat))

 IF ( low_mem ) THEN
    ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,1))
 ELSE
    ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))
 ENDIF

 !
 ! Loop over all fields in the infile 
 ! and interpolate or copy them
 !

 
 j=1

 READ_LOOP : DO 

    infld = 0._jprb

    inkey%pos  = 0
    inkey%shortname  = readkey(j)%shortname
    inkey%levtype  = readkey(j)%levtype
    inkey%level  = readkey(j)%level
    inkey%endstep   = readkey(j)%endstep 
    inkey%faname = readkey(j)%faname

    SELECT CASE(TRIM(input_format))

    CASE('GRIB')
       CALL gread(fid,filegeo%nlon,filegeo%nlat,inkey,infld(1:filegeo%nlon,:))
#ifdef ALADIN
    CASE('FA')
       CALL fread(fid,filegeo%nlon,filegeo%nlat,inkey,infld(1:filegeo%nlon,:))

       IF (inkey%shortname == 'ps' .AND.      &
           inkey%level == 000 .AND.      &
           inkey%levtype == 'surface' ) THEN
           IF ( MAXVAL(infld) < 100._jprb ) infld = EXP(infld)
       ENDIF
    CASE('LFI')
       CALL lfiread(fid,filegeo%nlon,filegeo%nlat,inkey,infld(1:filegeo%nlon,:))
       ! Set missing field indicator
       WHERE(ABS(infld(1:filegeo%nlon,:)-xundef)<1.e-4_jprb) infld(1:filegeo%nlon,:) = rmisval
#endif
    CASE DEFAULT
       WRITE(6,*)'This should not happen when reading in any2any'
       CALL abort
    END SELECT 

    !
    ! Wrap around field, ie add one exta column at both ends
    ! see adjust_geo.f90 for details
    !

    IF ( lwrap ) THEN
       infld(2:filegeo%nlon+1,:) = infld(1:filegeo%nlon  ,:)
       infld(1               ,:) = infld(  filegeo%nlon+1,:)
       infld(ingeo%nlon      ,:) = infld(2               ,:)
    ENDIF
    
       !
       ! Destag wind components if needed
       !

       IF ( (readkey(j)%shortname == 'u'  .OR. readkey(j)%shortname == 'v' ) .AND. &
            (readkey(j)%levtype == 'hybrid' .OR. readkey(j)%levtype == 'Pressure' ) .AND. &
            (ingeo%arakawa /= outgeo%arakawa )                      ) THEN

            IF (printlev > 1 ) CALL print_grib_api_key('Restag:',inkey)
             
             CALL restag(infld,                    &
                  ingeo%nlon,ingeo%nlat,           &
                  ingeo%arakawa,outgeo%arakawa,    &
                  readkey(j)%shortname)

       ENDIF


       !
       ! Do the horizontal interpolation
       !

       IF ( low_mem ) THEN
        jj = 1
       ELSE 
        jj = j
       ENDIF

       IF (geo_diff) THEN
          IF ( lresample ) THEN
             IF (printlev > 1 ) CALL print_grib_api_key('Resample:',inkey)
             CALL resample(ingeo,outgeo,infld,allfld(:,:,jj),ltmp)
          ELSE
             IF (printlev > 1 ) CALL print_grib_api_key('Interpolate:',inkey)
             CALL interpolate(order,                  &
                ingeo%nlon, ingeo%nlat, infld,        &
               outgeo%nlon,outgeo%nlat,allfld(:,:,jj))
          ENDIF
       ELSE
          allfld(:,:,jj) = infld
          IF (printlev > 1 ) CALL print_grib_api_key('Copy:',readkey(j))
       ENDIF

       IF ( low_mem ) THEN

         IF ( ((readkey(j)%shortname == 'u')  .OR.                   &
               (readkey(j)%shortname == 'v')) .AND.                  &
                rot_diff  )                                    &
         CALL check_uv_buffer(ounit,output_format,             &
                              ingeo,outgeo,                    &
                              readkey(j),allfld)

         CALL general_output(ounit,readkey(j),allfld,output_format)

       ENDIF

       j = j + 1
       IF ( j > nreadkey ) EXIT READ_LOOP

 ENDDO READ_LOOP

 IF ( low_mem ) THEN

    !
    ! Close files and clear memory
    !

    DO i=1,nuvkey
       IF ( .NOT. uvkey(i)%lwrite ) THEN
          WRITE(6,*)'Values left in U/V bufr'
          CALL print_grib_api_key('Left:',readkey(jj))
          CALL abort
       ENDIF
    ENDDO

    CALL aclose(fid,input_format ,'READ' ,iret)
    CALL aclose(fid,output_format,'WRITE',iret)
    CALL clear_interpol
    IF ( ALLOCATED(ltmp)) DEALLOCATE(ltmp)
    IF (rot_diff) CALL clear_uv_buffer
    IF (rot_diff) CALL clear_rotation

    RETURN

 ENDIF

 !
 ! Do not deallocate interpolation data yet 
 ! if we are dealing with geopoint output
 !

 IF (linterp_field) CALL clear_interpol

 !
 ! Close GRIB/FA/lfi files
 !
 CALL aclose(fid,input_format,'READ',iret)

#ifdef ALADIN

 !
 ! First rotate SURFEX surface winds from geographical grid to model grid
 !
 IF ( TRIM(input_format) == 'LFI' )         &
 CALL rotate_surfex_winds(nreadkey,npppkey, &
                          outgeo,readkey,allfld)

#endif

 !
 ! Find corresponding u and v and rotate them 
 !

 IF (rot_diff) THEN

    ALLOCATE(uout(outgeo%nlon,outgeo%nlat),    &
             vout(outgeo%nlon,outgeo%nlat),    &
             uv_rot_ind(outgeo%nlev))

    uv_rot_ind = -1
    uv_rot_cnt = 0
    
 
    !
    ! Special care if we are dealing with geopoint output
    !

    IF (.NOT. linterp_field) THEN
       rotate_a_field = .FALSE.
       ALLOCATE(rp_lat(outgeo%nlon),rp_lon(outgeo%nlon))
       rp_lat = gplat(1:outgeo%nlon)
       rp_lon = gplon(1:outgeo%nlon)
    ENDIF

    !
    ! Loop over all fields
    !

    J_LOOP : DO j=1,nreadkey

       IF ( readkey(j)%shortname /= 'u' .AND. &
            readkey(j)%shortname /= 'v'      ) CYCLE J_LOOP

       u_ind = 0
       v_ind = 0

       DO jj=1,outgeo%nlev

          ! Nothing found, go ahead and rotate
          IF ( uv_rot_ind(jj) == -1 ) EXIT

          ! This is already done, go for next pair
          IF ( uv_rot_ind(jj) == readkey(j)%level ) CYCLE J_LOOP

       ENDDO

       CALL print_grib_api_key('Checking',readkey(j))

       IF ( readkey(j)%shortname == 'u' ) THEN
            u_ind = j
            DO jj=1,nreadkey
               IF ( readkey(jj)%shortname == 'v'             .AND.  &
                    readkey(jj)%levtype == readkey(j)%levtype .AND.  &
                    readkey(jj)%level == readkey(j)%level       ) THEN

                    v_ind = jj
                    uv_rot_cnt = uv_rot_cnt + 1
                    uv_rot_ind(uv_rot_cnt) = readkey(jj)%level

                    EXIT 
               ENDIF
            ENDDO
       ENDIF

       IF ( u_ind == 0 ) THEN
          IF ( readkey(j)%shortname == 'v' ) THEN
            v_ind = j
            DO jj=1,nreadkey
               IF ( readkey(jj)%shortname == 'u'             .AND.  &
                    readkey(jj)%levtype == readkey(j)%levtype .AND.  &
                    readkey(jj)%level == readkey(j)%level       ) THEN
                    u_ind = jj
                    uv_rot_cnt = uv_rot_cnt + 1
                    uv_rot_ind(uv_rot_cnt) = readkey(jj)%level
                    EXIT
               ENDIF
            ENDDO
          ENDIF
       ENDIF

       IF ( u_ind /= 0 .AND. v_ind /= 0 ) THEN

          CALL rotate_winds(ingeo,outgeo,            &
               allfld(:,:,u_ind),allfld(:,:,v_ind),  &
               uout,vout)

          WHERE( ABS(allfld(:,:,u_ind)-rmisval)>1.e-6_jprb )
             allfld(:,:,u_ind) = uout
             allfld(:,:,v_ind) = vout
          END WHERE

          IF (printlev > 1 ) WRITE(6,*)
          IF (printlev > 1 ) CALL print_grib_api_key('Rotate:',readkey( j))
          IF (printlev > 1 ) CALL print_grib_api_key('Rotate:',readkey(jj))

       ELSEIF ( u_ind == 0 .AND. v_ind == 0 ) THEN

          CYCLE J_LOOP

       ELSE

            WRITE(6,*)'Missing U or V for rotation',u_ind,v_ind
            CALL abort

       ENDIF

    ENDDO J_LOOP

    DEALLOCATE(uout,vout,uv_rot_ind)

 ENDIF

#ifdef NOTYETFIXED
 !        
 ! Derived quantities
 !

 IF ( npppkey /= 0 ) THEN

    nreadkey = nreadkey + npppkey

    DO j=1,nreadkey

     IF (readkey(j)%pos == -1 ) THEN

     SELECT CASE(readkey(j)%shortname)

     CASE(61)

        !
        ! AROME and ALARO
        ! Calculate total precipitation from 
        ! rain + snow + graupel + hail
        ! We add both convective and stratiform since ALARO
        ! splits the output
        !

        inkey%shortname = 061
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        ikey = inkey%pos
        allfld(:,:,ikey)=0._jprb

        inkey%shortname = 062
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,inkey%pos) 
        ENDIF

        inkey%shortname = 063
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
        ENDIF

        inkey%shortname = 079
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
        ENDIF

        inkey%shortname = 078
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
        ENDIF

        inkey%shortname = 201
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
        ENDIF

        inkey%shortname = 204
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
        ENDIF
     CASE(65)

        !
        ! AROME and ALARO
        ! Calculate total snow precipitation from 
        ! snow + graupel + hail
        ! We add both convective and stratiform since ALARO
        ! splits the output
        !

        inkey%shortname = 065
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        ikey = inkey%pos
        allfld(:,:,ikey)=0.

        inkey%shortname = 079
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
        ENDIF

        inkey%shortname = 078
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
        ENDIF

        inkey%shortname = 201
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
        ENDIF

        inkey%shortname = 204
        inkey%level = 000
        inkey%levtype = 'surface'
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
        ENDIF
   
     CASE(66)

        ! Snow
        ! Rescale kg/m2 -> m3/m3

        inkey = readkey(j)
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,inkey%pos)  = allfld(:,:,inkey%pos) / gconv
           allfld(:,:,j) = allfld(:,:,inkey%pos)
           IF (printlev > 1 ) CALL print_grib_api_key('Rescale:',inkey)
        ENDIF

     CASE(86,193)

        !
        ! Rescale the surface soil wetness and ice
        ! Scale kg/m2 -> m3/m3
        !
        !

        inkey = readkey(j)

        IF ( inkey%level == 000 ) THEN

           !
           ! Upper layer water and ice
           !
           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,inkey%pos)  = allfld(:,:,inkey%pos) /(rd1 * gconv)
              allfld(:,:,j) = allfld(:,:,inkey%pos)
              IF (printlev > 1 ) CALL print_grib_api_key('Rescale:',inkey)
           ENDIF

        ELSE IF ( inkey%level == 999 ) THEN

           !
           ! Bottom layer water and ice
           !
           ! First find the soil depth
           climkey%shortname = 237
           climkey%level = 000
           climkey%levtype = 'surface'
           CALL soft_check_key(climkey,readkey,nreadkey)
          
           IF ( climkey%pos /= -1 ) THEN
             CALL soft_check_key(inkey,readkey,nreadkey)
             IF ( inkey%pos /= -1 ) THEN
                allfld(:,:,inkey%pos)  = allfld(:,:,inkey%pos) /( allfld(:,:,climkey%pos) * gconv)
                allfld(:,:,j) = allfld(:,:,inkey%pos)
                IF (printlev > 1 ) CALL print_grib_api_key('Rescale:',inkey)
             ENDIF
           ELSE
             CALL print_grib_api_key('Missing:',climkey)
           ENDIF

        ENDIF

     CASE(131:1'v')

        !
        ! Create pseudo satellite variables
        !

        CALL pre_pseudo_sat(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(235:236)

        !
        ! Calculate cloud base or cloud top
        !
        CALL cloud_base_top(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(77)

        !
        ! Calculate mask of significant cloud amount
        !

        CALL cloud_base_top(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE DEFAULT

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
   
     END SELECT

      !
      ! Interpolate to pressure or z levels
      ! We loop over all variables inside
      ! the routine so this has to be called 
      ! only once
      !

      IF (  do_plev ) THEN

         CALL postp_pressure_level(nreadkey,readkey(1:nreadkey),   &
                                   outgeo,                         &
                                   glist(fid)%ahalf,glist(fid)%bhalf,        &
                                   glist(fid)%afull,glist(fid)%bfull,        &
                                   allfld)
         do_plev = .FALSE.

      ENDIF

      IF ( readkey(j)%shortname == 220 .AND.   &
           readkey(j)%level == 1   .AND.   &
           readkey(j)%levtype == 'hybrid'      ) THEN

           !
           ! Create log(ps)
           !

           inkey%shortname = 001
           inkey%level = 000
           inkey%levtype = 'surface'

           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 ) allfld(:,:,j) = LOG(allfld(:,:,inkey%pos))

     ENDIF

     !
     ! wind speed or direction
     !

     IF ( readkey(j)%shortname == 32 .OR. readkey(j)%shortname == 31 ) THEN
        inkey%shortname = 'u'
        inkey%level = readkey(j)%level
        inkey%levtype = readkey(j)%levtype
        CALL soft_check_key(inkey,readkey,nreadkey)
        u_ind=inkey%pos
        PRINT *,' u_ind  ',u_ind

        inkey%shortname = 'v'
        inkey%level = readkey(j)%level
        inkey%levtype = readkey(j)%levtype
        CALL soft_check_key(inkey,readkey,nreadkey)
        v_ind=inkey%pos
        PRINT *,' v_ind  ',v_ind
        IF ( u_ind /= -1 .AND. v_ind /= -1 ) THEN
           IF ( readkey(j)%shortname == 31 ) THEN
              allfld(:,:,j) = ATAN2(allfld(:,:,u_ind),allfld(:,:,v_ind))/radi + 180._jprb
           ELSE
              allfld(:,:,j) = SQRT(allfld(:,:,u_ind)**2 + allfld(:,:,v_ind)**2)
           END IF
        ELSE
           allfld(:,:,j) = rmisval
           WRITE(6,*)'Missing U or V for wind speed',u_ind,v_ind
        ENDIF

     END IF

     ENDIF ! npppkey /= 0

    ENDDO

 ENDIF

#endif

 !        
 ! Output to GRIB,FA,SCUM,ASCII or gridpoint file
 !

#ifdef ALADIN
 IF (ingeo%nlon == 1 .AND. ingeo%nlat == 4 .AND. ingeo%gridtype == 'regular_ll') THEN

    !
    ! This is a SCUM input
    ! Prescribe geographical values
    ! 

    nreadkey = nreadkey + npppkey

    outgeo = ingeo

    outgeo%nlat       = 1
    outgeo%gridtype   = 'regular_ll'
    outgeo%south      = 0._jprb
    outgeo%north      = 0._jprb
    outgeo%east       = 0._jprb
    outgeo%west       = 0._jprb
    outgeo%dlon       = ingeo%dlon / degm
    outgeo%dlat       = ingeo%dlat / degm
    outgeo%polat      = -90._jprb
    outgeo%polon      = 0._jprb

    !
    ! We only need to ouput one gridpoint
    !

    IF ( ALLOCATED(tmpfld) ) DEALLOCATE(tmpfld)
    ALLOCATE(tmpfld(1,1,nreadkey))
    tmpfld(1,1,1:nreadkey)  = allfld(1,1,1:nreadkey)

    DEALLOCATE(allfld)
    ALLOCATE(allfld(1,1,nreadkey))

    allfld = tmpfld

    DEALLOCATE(tmpfld)
  
#ifdef FLUX
 ELSEIF (ingeo%nlon == 1) THEN

    !
    ! This is a 2D input from ALADIN 
    ! Prescribe geographical values
    ! 

    nreadkey = nreadkey + npppkey

    ! 
    ! Postprocess to get vertical velocity and other quantities
    ! 

    IF ( lpp_2d ) CALL mflux(ingeo,glist(fid)%ahalf,glist(fid)%bhalf,refpres,   &
                             allfld,readkey(1:nreadkey),nreadkey,write_gmt)

    outgeo = ingeo

    outgeo%gridtype = 0
    outgeo%south      = 0._jprb
    outgeo%north      = ( ingeo%nlat -1 ) * ingeo%dlat /degm
    outgeo%east       = 0._jprb
    outgeo%west       = 0._jprb
    outgeo%dlon       = ingeo%dlon / degm
    outgeo%dlat       = ingeo%dlat / degm
    outgeo%polat      = -90._jprb
    outgeo%polon      = 0._jprb

#endif
 ENDIF
#endif


 SELECT CASE(TRIM(output_format))

    CASE('GRIB')

       IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.grib'
!      CALL  output_2_grib(inkey,         &
!                          nreadkey,      &
!                          outfile,       &
!                          allfld)
 
    CASE('SCUM')

       !
       ! SCUM output
       !

       IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.scum'
       CALL  scum_2_ascii(nreadkey,      &
                          outfile,       &
                          allfld)

    CASE('ASCII')

       !
       ! General ASCII output
       !

       IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.scum'
       CALL  output_2_ascii(nreadkey,      &
                            outfile,       &
                            allfld)

#ifdef ALADIN
    CASE('FA')
    IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.fa'
    CALL  output_2_fa(inkey,         &
                      nreadkey,      &
                      outfile,       &
                      allfld)
#endif
    CASE('GP_ASCII')

       CALL output_2_gp(allfld,nreadkey,outfile)

    CASE DEFAULT

       WRITE(6,*)'Can not handle output format ',TRIM(output_format)
       CALL abort

    END SELECT

 !
 ! Clear memory 
 !

 CALL clear_interpol
 IF (rot_diff) CALL clear_rotation
 IF ( ALLOCATED(ltmp)) DEALLOCATE(ltmp)
   
 RETURN

END SUBROUTINE any2any
