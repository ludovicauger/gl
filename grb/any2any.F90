SUBROUTINE any2any(infile,outfile)


 !
 ! This subroutine can:
 !
 ! Interpolate  from projection (0,3,5,10) to (0,3,5,10)
 ! Rotate winds from projection (0,3,5,10) to (0,3,5,10)
 ! Project on spectral space
 ! Output as GRIB, FA, lfi or single ascii grindpoint file
 ! and much more...
 !
 ! Ulf Andrae, 2004-2017, SMHI
 !

 ! Modules

 USE glkind,    ONLY : jpim,jprb
 USE output_control,  ONLY : clear_output
#ifdef ALADIN
 USE glspectral,ONLY : clear_spectral,do_spectral,setup_spectral, &
                       sp_oro,nspec
 USE cadre,     ONLY : clear_cadre,clear_falfi,lxundef_is_set, &
                       xundef
#endif
 USE typez,     ONLY : geometry,grib_api_key,trans

 USE konstants, ONLY : degm,gravit

 USE grib_api_list, ONLY : glist,lgribprint,lgribinfo,                  &
                           soft_check_key,lmakemean,                    &
                           clear_grib_api_head,memid,                   &
                           soft_check_key_name,print_grib_api_key

 USE fa_and_grib,  ONLY : find_fa

 USE interpol,  ONLY : clear_interpol,setup_interpol,setup_weights,     &
                       interpolate,resample, is_a_field,demand_inside,  &
                       gp_lat,gp_lon,int_print,                         &
                       set_interpol_misval

 USE rotations, ONLY : rotate_winds,rotate_a_field,rp_lat,rp_lon,       &
                       clear_rotation,do_prepare_rotation 

 USE namelist_control, ONLY : outkey,outgeo,readkey,pppkey,             &
                              order,use_saved_cadre,                    &
                              input_format,output_format,               &
                              output_type,lincr_to_bg,                  &
                              gplat,gplon,linterp_field,                &
                              lphys_area,printlev,lpp_2d,               &
                              ldemand_inside,lresample,                 &
                              rmisval,lcheck_misval,modify_lakes,       &
#ifdef ALADIN
                              climate_file,outgeo_from_file,            &
#endif
                              lclear_mem,lpgdfile,lbiper,maxkey,        &
                              lmassage

 USE output_control, ONLY : setup_output

 USE uv_buffer, ONLY : nuvkey,uvkey, clear_uv_buffer,setup_uv_buffer

 IMPLICIT NONE


 ! Input

 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile


 ! Local

 INTEGER(KIND=jpim) :: i,j,jj,iret, &
            fid,oid,                &
            nreadkey,npppkey,       &
            u_ind,v_ind,            &
            uv_rot_cnt,nlev,        &
            ibari,ibari2,           &
            nlon_save,nlat_save

 INTEGER(KIND=jpim), ALLOCATABLE :: uv_rot_lll(:)
 CHARACTER(LEN=35), ALLOCATABLE  :: uv_rot_ttt(:)

 REAL(KIND=jprb)    :: insize,outsize

 REAL(KIND=jprb), TARGET, ALLOCATABLE :: infld(:,:)

 REAL(KIND=jprb), ALLOCATABLE :: uout(:,:),vout(:,:), &
                         allfld(:,:,:),zsp_oro(:)
#ifdef ALADIN
 INTEGER(KIND=jpim) :: faunit,knrec,hnrec
 REAL(KIND=jprb), ALLOCATABLE :: tmpfld(:,:,:)
#endif

 REAL(KIND=jprb), POINTER :: infldp(:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:),ltmp_resample(:,:)

 TYPE (grib_api_key)  :: inkey,climkey
 TYPE (geometry)      :: ingeo,filegeo,climgeo

 ! Function

 LOGICAL :: geo_diff,rot_diff,keep_rotate
 
 LOGICAL :: lmakemean_local,lwrap,do_plev,low_mem, &
            has_surfex_winds

 ! ----------------------------------------------------------------

 low_mem = .FALSE.
 keep_rotate = .TRUE.

 !
 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.
 lmakemean_local = lmakemean

 lmakemean = .FALSE.
 fid       = -1
 SELECT CASE(TRIM(input_format))

 CASE('MEMORY')
    CALL mopen(fid)
 CASE('GRIB','grib','GRIB1','GRIB2')
    CALL gropen(fid,infile)
#ifdef ALADIN
 CASE('MUSC_ATM_ASCII')
    CALL open_musc_atm_ascii(fid,infile)
 CASE('FA','fa','LFI','lfi')
    CALL fa_or_lfi(fid,infile)
    lcheck_misval = ( lcheck_misval .OR. lxundef_is_set )
#endif
 CASE DEFAULT
    WRITE(6,*)'This should not happen in any2any'
    CALL abort
 END SELECT 

 lmakemean = lmakemean_local

#ifdef ALADIN

 IF ( outgeo_from_file ) THEN
  !
  ! Open and close the climate file to get the output geometry
  ! and determine if extension zone exists
  !
  use_saved_cadre = .TRUE.
  faunit = 23
  CALL clear_spectral
  CALL glopenfa(faunit,climate_file,climgeo,climkey,knrec,hnrec)

  CALL faitou(iret,faunit,.TRUE.,climate_file,'OLD',.true.,.true.,0,ibari,ibari2,'CLIMATE')
  CALL lfinim(iret,faunit,0)
  CALL lfimst(iret,faunit,.FALSE.)


  CALL setup_spectral(climgeo)
  ALLOCATE(zsp_oro(nspec))
  WRITE(6,*)'Read spectral orography'
  CALL facile(iret,faunit,'SPECSURF'    ,0,'GEOPOTEN',zsp_oro,.TRUE.)

  CALL clear_spectral

  outgeo = climgeo
  outgeo%nlon = outgeo%nlon - outgeo%nlon_e
  outgeo%nlat = outgeo%nlat - outgeo%nlat_e
  nlon_save = outgeo%nlon
  nlat_save = outgeo%nlat
 ENDIF
#endif

 ingeo   = glist(fid)%geo
 filegeo = glist(fid)%geo

 !
 ! Adjust output domain according to namelist choices
 !

 lwrap = .FALSE.
 CALL adjust_area(fid,outgeo,lwrap)
 CALL same_geo(ingeo,outgeo,1.e-6_jprb,geo_diff,rot_diff)

 IF ( output_format == 'MUSC' ) THEN
   geo_diff=.FALSE.
   rot_diff=.FALSE.
 ENDIF

 !
 ! We cannot yet write to rotated Mercator in GRIB
 !

 IF ( ingeo%gridtype == 'rotated_mercator' .AND. output_format(1:4) == 'GRIB' ) THEN
    WRITE(6,*)
    WRITE(6,*)'GRIB output of rotated Mercator projection not yet implemented'
    WRITE(6,*)
    CALL abort
 ENDIF

 !
 ! Setup read list according to readkey
 !

 CALL setup_readkey(fid,nreadkey,npppkey,do_plev)

 !
 ! Check if we can do this cheap
 ! low_mem = T means we write every field 
 ! once it's read
 ! low_mem = F means we first read everything
 ! possibly does some postprocessing 
 ! and finally write the result
 !

 has_surfex_winds = .FALSE.
 DO j=1,nreadkey
   IF ( ( readkey(j)%faname(5:10) == 'ZON10M'   .OR.  &
          readkey(j)%faname(5:10) == 'MER10M'   .OR.  &
          readkey(j)%faname(1:6 ) == 'ZON10M'   .OR.  &
          readkey(j)%faname(1:6 ) == 'MER10M' ) .AND. &
          output_format /= 'MEMORY'           .AND. &
          output_format /= 'MUSC'             .AND. &
          output_format /= 'MUSC_FORCING_FA'  .AND. &
          output_format /= 'LFI' ) THEN
        has_surfex_winds = .TRUE.
        EXIT
   ENDIF
 ENDDO

 low_mem = (                                          &
             ( linterp_field ) .AND.                  &
             ( .NOT. do_plev ) .AND.                  &
             ( npppkey == 0  ) .AND.                  &
             ( output_format(1:4) == 'GRIB' ) .AND.   &
             ( .NOT. has_surfex_winds )               &
           )

 IF ( low_mem ) THEN
    CALL setup_output(outfile,infile,output_format,oid,outgeo)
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
    CALL set_interpol_misval(rmisval)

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

       IF ( output_format(1:4) == 'GRIB' ) output_format = 'GP_ASCII'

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
 ALLOCATE(infld(ingeo%nlon,ingeo%nlat))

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

    IF ( j > nreadkey ) EXIT READ_LOOP

    ! Copy key information
    inkey     = readkey(j)
    inkey%pos = 0

    ! Init read field
    infld = 0._jprb

    infldp => infld(1:filegeo%nlon,1:filegeo%nlat)

    SELECT CASE(TRIM(input_format))

    CASE('MEMORY')
       CALL mread(filegeo%nlon,filegeo%nlat,inkey,infldp)
    CASE('GRIB','GRIB1','GRIB2')
       CALL gread(fid,filegeo%nlon,filegeo%nlat,inkey,infldp)
    CASE('MUSC_ATM_ASCII')
       CALL read_musc_atm_ascii(fid,filegeo%nlon,filegeo%nlat, &
                                inkey,infldp)
#ifdef ALADIN
    CASE('FA')
       CALL fread(fid,filegeo%nlon,filegeo%nlat,inkey,infld(1:filegeo%nlon,:))
       SELECT CASE(inkey%faname)
       CASE ('SURFPRESSION')
         IF ( MAXVAL(infld) < 100._jprb ) infld = EXP(infld)
       CASE('KT273ISOT_ALTIT','KB273ISOT_ALTIT')
         WHERE(infld < -999._JPRB ) infld = rmisval
       END SELECT
    CASE('LFI')
       CALL lfiread(glist(fid)%unit,filegeo%nlon,filegeo%nlat,inkey,infld(1:filegeo%nlon,:))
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

    IF ( lwrap ) CALL wrap_field(filegeo,ingeo,1,1,infld)
    
       !
       ! Destag wind components if needed
       !

       IF ( (readkey(j)%shortname == 'u'  .OR.        &
             readkey(j)%shortname == 'v' ) .AND.      &
            (readkey(j)%levtype == 'hybrid' .OR.      &
             readkey(j)%levtype == 'Pressure' ) .AND. &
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

             IF ( lcheck_misval ) THEN
               CALL clear_interpol

               is_a_field = linterp_field

               IF ( .NOT. linterp_field ) THEN
                 IF (.NOT. ALLOCATED(gp_lat)) &
                 ALLOCATE(gp_lat(outgeo%nlon),gp_lon(outgeo%nlon))
                 gp_lat = gplat(1:outgeo%nlon)
                 gp_lon = gplon(1:outgeo%nlon)
               ENDIF

               CALL set_interpol_misval(rmisval)
               CALL setup_interpol(ingeo,outgeo)
               ltmp = .TRUE.
               WHERE(ABS(infld-rmisval)<1.e-6_jprb) ltmp = .FALSE.
               CALL setup_weights(order,outgeo,ingeo,ltmp)
             ENDIF

             CALL interpolate(order,                  &
                ingeo%nlon, ingeo%nlat, infld,        &
               outgeo%nlon,outgeo%nlat,allfld(:,:,jj))
          ENDIF
       ELSE
          allfld(:,:,jj) = infld
          IF (printlev > 1 ) CALL print_grib_api_key('Copy:',readkey(j))
       ENDIF

       IF ( low_mem ) THEN

         IF ( ((readkey(j)%shortname == 'u')  .OR.             &
               (readkey(j)%shortname == 'v')) .AND.            &
                readkey(j)%levtype /= 'surface' .AND.          &
                rot_diff  )                                    &
         CALL check_uv_buffer(glist(oid)%unit,output_format, &
                              ingeo,outgeo,                    &
                              readkey(j),allfld(:,:,1))

         CALL general_output(glist(oid)%unit,readkey(j), &
              glist(oid)%geo,allfld(:,:,1),output_format)

       ENDIF

       j = j + 1

 ENDDO READ_LOOP

 IF (lclear_mem .AND. memid /=-1) CALL clear_grib_api_head(glist(memid),memid)

 LOW_MEM_CHECK : IF ( low_mem ) THEN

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
    CALL aclose(oid,output_format,'WRITE',iret)

    ! Cleanup
    CALL clear_interpol
    IF ( ALLOCATED(ltmp)) DEALLOCATE(ltmp)
    IF (rot_diff) CALL clear_uv_buffer
    IF (rot_diff) CALL clear_rotation

#ifdef ALADIN
    CALL clear_cadre
    CALL clear_falfi
    CALL clear_spectral
#endif
    CALL clear_output
    CALL clear_grib_api_head(glist(fid))
   
    RETURN

 ENDIF LOW_MEM_CHECK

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
 IF ( keep_rotate  &
      .AND. has_surfex_winds &
      .AND. output_format /= 'LFI' &
      .AND. output_type /= 'APPEND' ) THEN
    CALL rotate_surfex_winds(nreadkey,npppkey,maxkey, &
                             outgeo,readkey,allfld)
    keep_rotate=.FALSE.
 ENDIF
#endif

 !
 ! Find corresponding u and v and rotate them 
 !

 IF (rot_diff .AND. keep_rotate .AND. .NOT. lpgdfile) THEN

    
    !
    ! Make sure the rotation book keeping 
    ! can store all possible input levels
    !

    i = 0
    DO j=1,nreadkey
       IF ( readkey(j)%shortname == 'u' ) i=i+1
    ENDDO

    ALLOCATE(uout(outgeo%nlon,outgeo%nlat),    &
             vout(outgeo%nlon,outgeo%nlat),    &
             uv_rot_lll(i),uv_rot_ttt(i))

    uv_rot_lll = -1
    uv_rot_ttt = '#'
    uv_rot_cnt = 0
    
 
    !
    ! Special care if we are dealing with geopoint output
    !

    IF (.NOT. linterp_field .AND. do_prepare_rotation) THEN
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

       DO jj=1,i

          ! Nothing found, go ahead and rotate
          IF ( uv_rot_lll(jj) == -1 ) EXIT

          ! This is already done, go for next pair
          IF ( uv_rot_lll(jj) == readkey(j)%level .AND. &
               uv_rot_ttt(jj) == readkey(j)%levtype       ) CYCLE J_LOOP

       ENDDO

       IF ( printlev > 1 ) CALL print_grib_api_key('Checking',readkey(j))

       IF ( readkey(j)%shortname == 'u' ) THEN
            u_ind = j
            DO jj=1,nreadkey
               IF ( readkey(jj)%shortname == 'v'                .AND. &
                    readkey(jj)%levtype   == readkey(j)%levtype .AND. &
                    readkey(jj)%level     == readkey(j)%level        ) THEN

                    v_ind = jj
                    uv_rot_cnt = uv_rot_cnt + 1
                    uv_rot_lll(uv_rot_cnt) = readkey(jj)%level
                    uv_rot_ttt(uv_rot_cnt) = readkey(jj)%levtype
                    EXIT 

               ENDIF
            ENDDO
       ENDIF

       IF ( u_ind == 0 ) THEN
          IF ( readkey(j)%shortname == 'v' ) THEN
            v_ind = j
            DO jj=1,nreadkey
               IF ( readkey(jj)%shortname == 'u'                .AND. &
                    readkey(jj)%levtype   == readkey(j)%levtype .AND. &
                    readkey(jj)%level     == readkey(j)%level        ) THEN
                    u_ind = jj
                    uv_rot_cnt = uv_rot_cnt + 1
                    uv_rot_lll(uv_rot_cnt) = readkey(jj)%level
                    uv_rot_ttt(uv_rot_cnt) = readkey(jj)%levtype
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

    DEALLOCATE(uout,vout,uv_rot_lll,uv_rot_ttt)

 ENDIF

 !        
 ! Calculate derived quantities
 !

 IF ( npppkey /= 0 ) THEN

    nreadkey = nreadkey + npppkey
    CALL postprocess(nreadkey,npppkey,do_plev,allfld,fid)

 ENDIF

 IF ( lmassage ) CALL massage(nreadkey,allfld)

 IF ( lincr_to_bg) &
 CALL incr_to_bg(nreadkey,npppkey,outgeo,allfld)

 !        
 ! Output to GRIB,FA,MUSC,ASCII or gridpoint file
 !

#ifdef ALADIN
 IF (ingeo%nlon == 1 .AND. ingeo%nlat == 4 .AND. &
     ingeo%gridtype == 'regular_ll'        .AND. &
     .NOT. TRIM(output_format) == 'MUSC_ATM_ASCII' ) THEN

    !
    ! This is a MUSC input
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
  
 ENDIF
#endif

 SELECT CASE(TRIM(output_format))

    CASE('GRIB','GRIB1')

       IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.grib'
       CALL  output_2_grib1(inkey,         &
                            nreadkey,      &
                            outfile,       &
                            allfld)
 
    CASE('GRIB2')

       IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.grib2'
       CALL  output_2_grib2(inkey,        &
                           nreadkey,      &
                           outfile,       &
                           allfld)
 
    CASE('MUSC')

       !
       ! MUSC output
       !

       IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.musc'
       CALL  musc_2_ascii(nreadkey,      &
                          outfile,       &
                          allfld)

    CASE('ASCII')

       !
       ! General ASCII output
       !

       IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.musc'
       CALL  output_2_ascii(nreadkey,      &
                            outfile,       &
                            allfld)

#ifdef ALADIN
    CASE('LFI')

       IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.lfi'
       CALL  output_2_lfi(fid,inkey,    &
                          nreadkey,     &
                          outfile,      &
                          allfld)

    CASE('MUSC_FORCING_LFI')
       outgeo%gridtype   = '#'
       outgeo%latc       = gplat(1)
       outgeo%lonc       = gplon(1)
       outgeo%south      = gplat(1)
       outgeo%west       = gplon(1)
       outgeo%north      = gplat(1)
       outgeo%east       = gplon(1)
       outgeo%projlat    = gplat(1)
       outgeo%projlon    = gplon(1)

       IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.lfi'
       CALL  output_2_lfi(fid,inkey,    &
                          nreadkey,     &
                          outfile,      &
                          allfld)
    CASE('FA')
       IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.fa'

       IF ( outgeo_from_file ) THEN
          CALL clear_spectral
          ALLOCATE(sp_oro(SIZE(zsp_oro)))
          sp_oro = zsp_oro
          DEALLOCATE(zsp_oro)
          outgeo = climgeo
          outgeo%nlev = ingeo%nlev
       ELSE
          nlon_save=outgeo%nlon
          nlat_save=outgeo%nlat
       ENDIF

       CALL  output_2_fa(outkey,        &
                         nreadkey,      &
                         outfile,       &
                         lbiper,        &
                         allfld,        &
                         nlon_save,nlat_save,fid)

    CASE('FORCING')
       CALL  output_2_surfex_forcing(nreadkey,      &
                                     allfld)

    CASE('MUSC_FORCING_FA','MUSC_ATM_ASCII')

      !
      ! Set the geometry parameters for MUSC
      !

      IF ( geo_diff .OR. rot_diff ) THEN
       outgeo%gridtype   = 'MUSC'
       outgeo%truncx     = 0
       outgeo%truncy     = 1
       outgeo%latc       = gplat(1)
       outgeo%lonc       = gplon(1)
       outgeo%south      = gplat(1)
       outgeo%west       = gplon(1)
       outgeo%north      = gplat(1)
       outgeo%east       = gplon(1)
       outgeo%projlat    = gplat(1)
       outgeo%projlon    = gplon(1)
      ENDIF

      IF ( TRIM(output_format) == 'MUSC_FORCING_FA' ) THEN

       IF (LEN(TRIM(outfile)) == 0 ) &
       outfile = TRIM(infile)//'.fa'
       CALL  output_2_fa(outkey,        &
                         nreadkey,      &
                         outfile,       &
                         .FALSE.,       &
                         allfld,        &
                         outgeo%nlon,outgeo%nlat,fid)
      ELSE

       IF (LEN(TRIM(outfile)) == 0 ) &
       outfile = TRIM(infile)//'.musc_atm_ascii'
       CALL output_2_musc_atm_ascii(allfld,nreadkey,outfile)

      ENDIF

#endif
#ifdef USE_NETCDF
    CASE('NETCDF')
       CALL output_2_netcdf(fid,inkey,&
                            nreadkey, &
                            outfile,  &
                            allfld)
#endif
    CASE('GP_ASCII')

       CALL output_2_gp(allfld,nreadkey,outfile)

    CASE('MEMORY','FIXZS')

       IF ( TRIM(output_format) == 'FIXZS' ) THEN
         IF ( TRIM(input_format) == 'lfi' .OR. TRIM(input_format) == 'LFI' ) THEN
           inkey%faname='ZS'
         ELSE
           inkey%faname='SFX.ZS'
         ENDIF
         CALL soft_check_key_name(inkey,readkey,nreadkey)
         allfld(:,:,inkey%pos) = glist(memid)%fld(:,:,1)/gravit

         ! Convert Vänern/Vättern to open sea
         IF ( modify_lakes ) &
         CALL modify_sea2lake(nreadkey,outgeo,readkey(1:nreadkey),allfld) 

       ENDIF

       CALL output_2_memory(fid,nreadkey,npppkey,outgeo,allfld)

    CASE DEFAULT

       WRITE(6,*)'Can not handle output format ',TRIM(output_format)
       CALL abort

    END SELECT

 !
 ! Clear memory 
 !

 NULLIFY(infldp)

 CALL clear_interpol
 IF (rot_diff) CALL clear_rotation
 IF ( ALLOCATED(ltmp))   DEALLOCATE(ltmp)
 IF ( ALLOCATED(infld))  DEALLOCATE(infld)
 IF ( ALLOCATED(allfld)) DEALLOCATE(allfld)
 IF ( ALLOCATED(rp_lat)) DEALLOCATE(rp_lat,rp_lon)
 IF ( ALLOCATED(gp_lat)) DEALLOCATE(gp_lat,gp_lon)

 ! Cleanup
#ifdef ALADIN
 CALL clear_cadre
 CALL clear_spectral
#endif
 CALL clear_output
 CALL clear_grib_api_head(glist(fid),fid)
   
 RETURN

END SUBROUTINE any2any
