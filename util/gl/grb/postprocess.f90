SUBROUTINE postprocess(nreadkey,npppkey,do_plev,allfld)
 
 ! 
 ! Post process variables from a HARMONIE model state file
 ! or a HIRLAM grib file. The identificaion of parameters are
 ! done throught their GRIB indicatorOfParameter.
 ! 
 ! Ulf Andrae, SMHI, Jan 2012
 !

 USE typez,            ONLY: gribkey
 USE konstants,        ONLY: radi,gconv,rd1,pfull, &
                             clear_helpers,lprep_helpers
 USE glkind,           ONLY: jpim,jprb
 USE griblist,         ONLY: glist,soft_check_key,print_gribkey
 USE namelist_control, ONLY: readkey,outgeo,rmisval, &
                             printlev,iforce,cape_version
 USE rotations

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey,npppkey
 LOGICAL,            INTENT(INOUT) :: do_plev
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local variable

 INTEGER(KIND=jpim) :: ikey,i,j,u_ind,v_ind,nreadkey_orig
 REAL(KIND=jprb), ALLOCATABLE :: ugeo(:,:),vgeo(:,:)

 TYPE(gribkey) :: inkey,climkey
 TYPE(geometry) :: rotgeo
 
 !------------------------------------------------------------------------------
 !        
 ! Loop over all postprocessing variables.
 ! I.e. the ones that have been defined in the pppkey.
 ! Restore the old nreadkey for usage further down
 !

 nreadkey_orig = nreadkey-npppkey

 DO j=nreadkey_orig+1,nreadkey

   IF (readkey(j)%pos == -1 ) THEN

     SELECT CASE(readkey(j)%ppp)

     CASE(17)

        !
        ! Dew point temperature
        !
        IF ( readkey(j)%ttt == 105 .AND. &
             readkey(j)%lll ==   2 ) THEN

          CALL prep_rh2m_to_td2m(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

        ENDIF 

     CASE(65)

        !
        ! Snow depth
        ! Rescale kg/m2 -> m3/m3
        ! This is only done if we are doing postprocessing!
        !

        inkey = readkey(j)
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,j)  = allfld(:,:,inkey%pos) / gconv
           IF (printlev > 1 ) CALL print_gribkey('Rescale:',inkey)
        ENDIF

     CASE(86,193)

        !
        ! Rescale the surface soil wetness and ice
        ! Scale kg/m2 -> m3/m3
        ! This is only done if we are doing postprocessing!
        !

        inkey = readkey(j)

        IF ( inkey%lll == 000 ) THEN

           !
           ! Upper layer water and ice
           !
           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,j)  = allfld(:,:,inkey%pos) /(rd1 * gconv)
              IF (printlev > 1 ) CALL print_gribkey('Rescale:',inkey)
           ENDIF

        ELSE IF ( inkey%lll == 999 ) THEN

           !
           ! Bottom layer water and ice
           !
           ! First find the soil depth
           climkey%ppp = 237
           climkey%lll = 000
           climkey%ttt = 105
           CALL soft_check_key(climkey,readkey(1:nreadkey),nreadkey)
          
           IF ( climkey%pos /= -1 ) THEN
             CALL soft_check_key(inkey,readkey,nreadkey)
             IF ( inkey%pos /= -1 ) THEN
                allfld(:,:,j)  = allfld(:,:,inkey%pos) /( allfld(:,:,climkey%pos) * gconv)
                IF (printlev > 1 ) CALL print_gribkey('Rescale:',inkey)
             ENDIF
           ELSE
             CALL print_gribkey('Missing:',climkey)
           ENDIF

        ENDIF

     CASE(136:139)

        !
        ! Create pseudo satellite variables
        !

        CALL pre_pseudo_sat(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(186:187)

        !
        ! Calculate cloud base or cloud top
        !
        CALL cloud_base_top(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(133)

        !
        ! Calculate mask of significant cloud amount
        !

        CALL cloud_base_top(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(121)

        !
        ! Calculate net latent heat flux
        !

        inkey%ppp = 121
        inkey%lll = 000
        inkey%ttt = 105
        inkey%tri = 004 
        CALL soft_check_key(inkey,readkey,nreadkey)
        ikey = inkey%pos

        i=0
        inkey%ppp = 132
        CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           i = i + 1
        ENDIF

        inkey%ppp = 244
        CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           i = i + 1
        ENDIF

        IF ( i /= 2 ) allfld(:,:,ikey) = rmisval

     CASE(61,185)

        !
        ! Total liquid or solid precipitation
        !

        IF ( readkey(j)%lll /= 0 ) THEN
           inkey = readkey(j)
           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 .AND. inkey%pos /= j) THEN
              allfld(:,:,j) = allfld(:,:,inkey%pos)
           ENDIF
           CYCLE
        ENDIF

        ! Set time range indicator 
        readkey(j)%tri = 4

        IF ( readkey(j)%ppp == 061 ) THEN
          inkey%ppp = 61
        ELSE
          inkey%ppp = 185
        ENDIF

        inkey%lll = 000
        inkey%ttt = 105
        inkey%tri = 004 
        CALL soft_check_key(inkey,readkey,nreadkey)
        ikey = inkey%pos
        allfld(:,:,ikey)=0._jprb

        ! Accumulated snow
        inkey%ppp = 184
        inkey%lll = 000
        inkey%ttt = 105
        inkey%tri = 004 
        CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)

        IF ( inkey%pos /= -1 ) THEN

           !
           ! AROME 
           ! Calculate total precipitation 
           !

           IF ( printlev > 1 ) THEN
             IF ( readkey(j)%ppp == 061 ) THEN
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
           inkey%ppp = 201
           inkey%lll = 000
           inkey%ttt = 105
           inkey%tri = 004 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated hail
           inkey%ppp = 204
           inkey%lll = 000
           inkey%ttt = 105
           inkey%tri = 004 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           IF ( readkey(j)%ppp == 061 ) THEN
             ! Accumulated rain
             inkey%ppp = 181
             inkey%lll = 000
             inkey%ttt = 105
             inkey%tri = 004 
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
           ! SURFPREC.NEI.CON:078 Accumulated convective snow
           ! SURFPREC.NEI.GEC:079 Accumulated stratiform Snow
           ! SURFPREC.EAU.GEC:182 Accumulated stratiform rain
           ! SURFPREC.EAU.CON:183 Accumulated convective rain
           !

           IF ( printlev > 1 ) THEN
             IF ( readkey(j)%ppp == 061 ) THEN
               WRITE(6,*) ' Calculate total precip. for ALARO'
             ELSE
               WRITE(6,*) ' Calculate total solid precip. for ALARO'
             ENDIF
           ENDIF

           ! Accumulated convective snow
           inkey%ppp = 078
           inkey%lll = 000
           inkey%ttt = 105
           inkey%tri = 004 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated convective snow
           inkey%ppp = 079
           inkey%lll = 000
           inkey%ttt = 105
           inkey%tri = 004 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           IF ( readkey(j)%ppp == 061 ) THEN

             ! Accumulated stratiform rain
             inkey%ppp = 182
             inkey%lll = 000
             inkey%ttt = 105
             inkey%tri = 004 
             CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
             IF ( inkey%pos /= -1 ) THEN
                allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
             ENDIF
  
             ! Accumulated convective rain
             inkey%ppp = 183
             inkey%lll = 000
             inkey%ttt = 105
             inkey%tri = 004 
             CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
             IF ( inkey%pos /= -1 ) THEN
                allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
             ENDIF

           ENDIF

        ENDIF

     CASE(184)

        IF ( readkey(j)%ttt == 200 ) THEN 

          !
          ! Vertical integral of snow
          !

          CALL column_integral(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

        ELSEIF  ( readkey(j)%ttt == 109 .OR. readkey(j)%ttt == 125 ) THEN

          ! Just make a copy

          inkey = readkey(j)
          CALL soft_check_key(inkey,readkey,nreadkey)
          IF ( inkey%pos /= -1 .AND. inkey%pos /= j) THEN
            allfld(:,:,j) = allfld(:,:,inkey%pos)
          ENDIF

        ELSE

          !
          ! Total snow
          !

          ! Set time range indicator 

          ! Accumulated snow
          inkey%ppp = 184
          inkey%lll = 000
          inkey%ttt = 105
          inkey%tri = 004 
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
            inkey%ppp = 078
            inkey%lll = 000
            inkey%ttt = 105
            inkey%tri = 004 
            CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
            IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
            ENDIF

            ! Accumulated large scale snow
            inkey%ppp = 079
            inkey%lll = 000
            inkey%ttt = 105
            inkey%tri = 004 
            CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
            IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,j) = allfld(:,:,j) + allfld(:,:,inkey%pos)
            ENDIF

          ENDIF

       ENDIF

     CASE(144)

          !
          ! Calculate precipitation type
          !

          CALL prectype(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(208)

          !
          ! Calculate lfa lightning intensity
          !

          CALL lightning_lfa(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(209)

          IF ( readkey(j)%ttt == 200 ) THEN

            !
            ! Calculate lightning intensity
            !

            CALL lightning(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

          ENDIF

     CASE(20)

          !
          ! Calculate visibility
          !

          CALL prep_visibility(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(580)

          !
          ! Calculate probability of freezing rain
          !

          CALL probfz(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(60)

          !
          ! Calculate probability of thunder
          !

          CALL probts(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(67)
   
          !
          ! Calculate boundary layer height
          !

          CALL boundary_layer_height(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(134)
 
          !
          ! Calculate new icing index for different height intervalls
          !

          CALL icing2(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(135)

          IF ( readkey(j)%ttt == 105 ) THEN
 
            !
            ! Calculate icing index
            !

            CALL icing(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

          ELSE

            WRITE(6,*)'This level type not allowed for icing index',readkey(j)%ttt
            CALL abort

          ENDIF

     CASE(143,141,146,147)

          !
          ! Calculate level for max icing index whole column. Max index and
          ! and base/top are also stored
          !

          CALL icing3(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(142,164,177)

          !
          ! Calculate height of max wind speed and also u- and v-components at
          ! that height

          CALL maxwind(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(145)

          !
          ! Calculate index for clear air turbulence (Ellrod2 index)
          !

          CALL cat(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(150:153)

          !
          ! Calculate level for max cat with Ellrod2 index. Max index and
          ! and base/top are also stored
          !

          CALL maxcat(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(159)

          !
          ! Calculate Brunt-Vaisala frequency
          !

          CALL bvf(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(8)

        IF ( readkey(j)%ttt == 4 .AND. &
             readkey(j)%lll == 0 ) THEN

          !
          ! Calculate zero degree isotherm
          !

          CALL zero_deg_isotherm(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

        ENDIF

     CASE(76,58,181,201)

        IF ( readkey(j)%ttt == 200 ) THEN

          !
          ! Calculate column integral of cloud water, cloud ice, rain 
          ! or graupel. (Snow is calculated in 184 branch)
          !

          CALL column_integral(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

        ELSE
          inkey = readkey(j)
          CALL soft_check_key(inkey,readkey,nreadkey)
          IF ( inkey%pos /= -1 .AND. inkey%pos /= j) THEN
             allfld(:,:,j) = allfld(:,:,inkey%pos)
          ENDIF
        ENDIF

     CASE(160)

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
                 glist%afull,glist%bfull,allfld)
         CASE(1)
           CALL convec_ec('CAPE',j,nreadkey,readkey(1:nreadkey),outgeo, &
                          glist%afull,glist%bfull, &
                          glist%ahalf,glist%bhalf,allfld)
         CASE DEFAULT
           CALL ABORT
         END SELECT
       ENDIF

     CASE(165)
       ! Calculate CIN
       inkey = readkey(j)
       CALL soft_check_key(inkey,readkey(1:nreadkey),nreadkey)
       IF ( inkey%pos /= -1 .AND. inkey%pos /= j ) THEN
         IF ( printlev > 0 ) WRITE(*,*) '*CIN found in file'
         allfld(:,:,j)=allfld(:,:,inkey%pos)
       ELSE

         IF ( printlev > 0 ) WRITE(*,*) 'Enabling CIN computation'

         CALL convec_ec('CIN',j,nreadkey,readkey(1:nreadkey),outgeo, &
                        glist%afull,glist%bfull, &
                        glist%ahalf,glist%bhalf,allfld)

       ENDIF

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
                                   glist%ahalf,glist%bhalf,        &
                                   glist%afull,glist%bfull,        &
                                   allfld)
         do_plev = .FALSE.

     ENDIF

     IF ( readkey(j)%ppp == 220 .AND.   &
          readkey(j)%lll == 1   .AND.   &
          readkey(j)%ttt == 109      ) THEN

          !
          ! Create log(ps)
          !

          inkey%ppp = 001
          inkey%lll = 000
          inkey%ttt = 105

          CALL soft_check_key(inkey,readkey,nreadkey)
          IF ( inkey%pos /= -1 ) allfld(:,:,j) = LOG(allfld(:,:,inkey%pos))

     ENDIF

     !
     ! Wind speed or direction
     !

     IF ( readkey(j)%ppp == 32 .OR. readkey(j)%ppp == 31 ) THEN

        inkey%ppp = 33
        inkey%lll = readkey(j)%lll
        inkey%ttt = readkey(j)%ttt
        CALL soft_check_key(inkey,readkey,nreadkey)
        u_ind=inkey%pos
        if (printlev > 1) PRINT *,' u_ind  ',u_ind

        inkey%ppp = 34
        inkey%lll = readkey(j)%lll
        inkey%ttt = readkey(j)%ttt
        CALL soft_check_key(inkey,readkey,nreadkey)
        v_ind=inkey%pos
        if (printlev > 1) PRINT *,' v_ind  ',v_ind

        IF ( u_ind /= -1 .AND. v_ind /= -1 ) THEN
           IF ( readkey(j)%ppp == 31 ) THEN

             ! First rotate winds to geographical components
             ! This is done by the -projection setting

             IF ( .NOT. do_prepare_rotation ) &
             CALL clear_rotation
             rotate_a_field      = .TRUE.
             rotgeo = outgeo
             rotgeo%projection = - rotgeo%projection

             ALLOCATE(ugeo(outgeo%nlon,outgeo%nlat), &
                      vgeo(outgeo%nlon,outgeo%nlat))
  
             CALL rotate_winds(outgeo,rotgeo,        &
                allfld(:,:,u_ind),allfld(:,:,v_ind), &
                ugeo,vgeo)

             CALL clear_rotation
             allfld(:,:,j) = ATAN2(ugeo,vgeo)/radi + 180._jprb

             DEALLOCATE(ugeo,vgeo)
           ELSE
             allfld(:,:,j) = SQRT(allfld(:,:,u_ind)**2 + allfld(:,:,v_ind)**2)
           END IF
        ELSE
           allfld(:,:,j) = rmisval
           WRITE(6,*)'Missing U or V for wind speed',u_ind,v_ind
        ENDIF

     END IF

     !
     ! Wind gust
     !

     IF ( readkey(j)%ppp == 228 ) THEN
        inkey%ppp = 162
        inkey%lll = readkey(j)%lll
        inkey%ttt = readkey(j)%ttt
        CALL soft_check_key(inkey,readkey,nreadkey)
        u_ind=inkey%pos

        inkey%ppp = 163
        inkey%lll = readkey(j)%lll
        inkey%ttt = readkey(j)%ttt
        CALL soft_check_key(inkey,readkey,nreadkey)
        v_ind=inkey%pos
        IF ( u_ind /= -1 .AND. v_ind /= -1 ) THEN
           allfld(:,:,j) = SQRT(allfld(:,:,u_ind)**2 + allfld(:,:,v_ind)**2)
        ELSE
           allfld(:,:,j) = rmisval
           WRITE(6,*)'Missing U or V for wind gust',u_ind,v_ind
        ENDIF

     END IF

     !
     ! Fog
     !
     IF (  readkey(j)%ppp == 71 .AND.   &
           readkey(j)%lll == 2   .AND.   &
           readkey(j)%ttt == 105      ) THEN

           inkey%ppp = 71
           inkey%lll = outgeo%nlev
           inkey%ttt = 109

           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 ) allfld(:,:,j) = allfld(:,:,inkey%pos)

     END IF

!    Automatic station cloudiness ( 0-7500m)
     IF ( readkey(j)%ppp == 71 .AND.   &
          readkey(j)%lll == 75   .AND.   &
          readkey(j)%ttt == 105      ) THEN

          CALL cloud_base_top(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     ENDIF

     !
     ! Fill MUSC forcing fields by coupling them with
     ! their corresponding parameter
     !

     IF ( readkey(j)%name(5:8) == 'FORC' ) THEN
       READ(readkey(j)%name(9:11),'(I3.3)')i
       IF ( iforce(i) /= -1 ) THEN
         inkey = readkey(j)
         inkey%ppp = iforce(i)
         CALL soft_check_key(inkey,readkey,nreadkey)
         IF ( inkey%pos /= -1 ) THEN
            allfld(:,:,j) = allfld(:,:,inkey%pos)
         ELSE
            CALL print_gribkey('Could not find:',inkey)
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
