SUBROUTINE hl2ald(infile,outfile)
 
 !
 ! Main subroutine for preparation of LBC for ALADIN
 !
 ! Ulf Andrae, 2005, SMHI
 !

 ! Modules

 USE parkind1,  ONLY : jprb
 USE types,     ONLY : geometry,gribkey,levels
 USE griblist,  ONLY : glist,lgribprint,lgribinfo,maxkey,               &
                       soft_check_key,check_geo,print_geo,print_gribkey,&
                       lmakemean,check_key
 USE interpol,  ONLY : setup_interpol,setup_weights,interpolate,        &
                       int_print,clear_interpol
 USE rotations, ONLY : rotate_winds,clear_rotation
 USE namelist_control, ONLY : outgeo,readkey,order,climate_file,        &
                              ahalf,bhalf,afull,bfull,printlev,         &
                              atmkey,mlevkey
 USE constants, ONLY : gconv,rd1
 USE yhlcond,   ONLY : ht273,prbice,dttabl


 IMPLICIT NONE

 ! Input

 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile

 ! Local

 INTEGER :: ii,j,jj,iret,                  &
            lunit,faunit,                  &
            nreadkey,nsurfkey,             &
            knrec,ntyp,                    &
            nreadkey_input,                &
            npar_surf,                     &
            npar_surf_clim,                &
            npar_mlev,                     &
            tt_pos,cw_pos,ci_pos,tt_ind,   &
            ps_pos


 REAL,    ALLOCATABLE :: uout(:,:),vout(:,:),                    &
                          allfld(:,:,:),                         &
                         fracfld(:,:,:),                         &
                         surffld(:,:,:),                         &
                         fullfld(:,:),                           &
                         wfrsum(:,:),climoro(:,:)
 
 REAL(KIND=jprb), ALLOCATABLE :: gptmp(:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:)

 LOGICAL :: read_external_surface = .FALSE.,                     &
            do_estimate_cloud_ice = .FALSE.

 TYPE (gribkey)  :: surfkey,climkey
 TYPE (geometry) :: ingeo,climgeo,intpgeo
 TYPE (levels)   :: inlev

 ! ----------------------------------------------------------------
 int_print = 0

 WRITE(6,*)
 WRITE(6,*)'This is the hirlam to aladin converter'
 WRITE(6,*)

 ! Open and close the climate file to get the output geometry
 faunit = 23
 CALL openfa(faunit,climate_file,climgeo,climkey,knrec)
 climgeo%nlev = -1
 IF (printlev > 0 ) THEN
    WRITE(6,*)'Climate geometry:'
    CALL print_geo(climgeo)
 ENDIF


 !
 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.

 CALL gropen(lunit,infile)

 ingeo = glist%geo

 !
 ! Setup output geometry and namelist
 !

 ALLOCATE(inlev%af(ingeo%nlev),inlev%bf(ingeo%nlev))

 IF (ASSOCIATED(glist%afull)) THEN
    inlev%af = glist%afull
    inlev%bf = glist%bfull
 ELSE
    WRITE(6,*)'No vertical levels found'
    CALL abort
 ENDIF

 CALL setup_aladin(nreadkey,            &
                   npar_surf_clim,      &
                   npar_surf,           &
                   npar_mlev,           &
                   climgeo)


 IF (printlev > 0 ) THEN
 WRITE(6,*)'Input geometry:'
 CALL print_geo(ingeo)
 WRITE(6,*)'Output geometry:'
 CALL print_geo(outgeo)
 ENDIF

 !
 ! Setup interpolation
 !

 IF (printlev > 1 ) THEN
    WRITE(6,*)
    WRITE(6,*)'Prepare for interpolation'
    WRITE(6,*)
 ENDIF

 ALLOCATE(ltmp(ingeo%nlon,ingeo%nlat))
 ltmp = .TRUE.

 !
 ! Do not interpolate the extention zone
 !
 intpgeo = outgeo
 intpgeo%nlon = outgeo%nlon - outgeo%nlon_e
 intpgeo%nlat = outgeo%nlat - outgeo%nlat_e

 ! Setup the interpolation weights
 CALL setup_interpol(ingeo,intpgeo)
 CALL setup_weights(order,intpgeo,ingeo,ltmp)


 ! Allocate fields
 ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,nreadkey),            & 
          fullfld(ingeo%nlon, ingeo%nlat),                     &
           gptmp(outgeo%nlon,outgeo%nlat))


  allfld = 0.
 fullfld = 0.

 !
 ! Get the aladin fg/climate data
 !

 ALLOCATE(climoro(outgeo%nlon,outgeo%nlat))

 nsurfkey = npar_surf_clim + npar_surf
 CALL get_aladin_climate(nsurfkey,readkey(1:nsurfkey),          &
      outgeo%nlon,outgeo%nlat,allfld(:,:,1:nsurfkey),climoro,   &
      climate_file,read_external_surface)

 IF ( read_external_surface ) THEN

 WRITE(6,*)'Read surface data from HIRLAM'

 surfkey = readkey(1)

 !
 ! Read the surface fields if it is not found in the fg file
 ! Rescaling to fit ALADIN is done further down on the interpolated fields
 ! when we have read the climate fields
 !
 ! This is the tiling in HIRLAM
 !
 !     EACH GRID BOX CONSISTS OF A MIXTURE OF 5 SURFACE TYPES:
 !     1. WATER
 !     2. ICE
 !     3. BARE SOIL
 !     4. LOW VEGETATION
 !     5. FOREST
 !

 ntyp = 5

 ALLOCATE(surffld(ingeo%nlon,ingeo%nlat,ntyp),  &
          fracfld(ingeo%nlon,ingeo%nlat,ntyp),  &
           wfrsum(ingeo%nlon,ingeo%nlat))

 surfkey%ttt = 105
 surfkey%nnn = 000

 !
 ! Read the tile fractions
 !

 surfkey%ppp = 081
 DO j=1,ntyp
    surfkey%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,fracfld(:,:,j))
 ENDDO

 ! SURFTEMPERATURE  Surface temperature  - Weight between tiles

 surfkey%ppp = 011
 DO j=1,ntyp
    surfkey%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,surffld(:,:,j))
 ENDDO
 surfkey%lll = 0
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                1,1,1,1,1,999.,                 &
                surffld,fullfld(:,:),fracfld,wfrsum)
                IF (printlev > 1 ) CALL print_gribkey('Weighted:',surfkey)
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,surfkey%pos))
 
 !
 ! SURFRESERV.EAU   Surface soil wetness  - Weight between tiles
 !

 surfkey%ppp = 086
 DO j=1,ntyp
    surfkey%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,surffld(:,:,j))
    IF ( surfkey%lll == 901 ) surffld(:,:,j) = 1.0
 ENDDO
 surfkey%lll = 0
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,0,1,1,1,0.,                   &
                surffld,fullfld,fracfld,wfrsum)
                IF (printlev > 1 ) CALL print_gribkey('Weighted:',surfkey)
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,surfkey%pos))

 !
 ! SURFRESERV.GLACE Frozen superficial soil wetness 
 !

 surfkey%ppp = 193
 DO j=1,ntyp
    surfkey%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,surffld(:,:,j))
 ENDDO
 surfkey%lll = 000
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,0,1,1,1,0.,                   &
                surffld,fullfld,fracfld,wfrsum)
                IF (printlev > 1 ) CALL print_gribkey('Weighted:',surfkey)
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,surfkey%pos))
 
 
 !
 ! PROFTEMPERATURE  Deep soil temperature  - Weight between tiles
 !

 surfkey%ppp = 011
 DO j=1,ntyp
    surfkey%lll = 950 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,surffld(:,:,j))
 ENDDO
 surfkey%lll = 999
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                1,1,1,1,1,999.,                 &
                surffld,fullfld,fracfld,wfrsum)
                IF (printlev > 1 ) CALL print_gribkey('Weighted:',surfkey)
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,surfkey%pos))
 
 !
 ! PROFRESERV.EAU   Deep soil wetness  - Weight between tiles
 !

 surfkey%ppp = 086
 DO j=1,ntyp
    surfkey%lll = 950 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,surffld(:,:,j))
    IF ( surfkey%lll == 951 ) surffld(:,:,j) = 1.0
 ENDDO

 surfkey%lll = 999
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,0,1,1,1,0.,                   &
                surffld,fullfld,fracfld,wfrsum)
                IF (printlev > 1 ) CALL print_gribkey('Weighted:',surfkey)
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,surfkey%pos))

 !
 ! PROFRESERV.GLACE Frozen deep soil wetness
 !

 surfkey%ppp = 193
 DO j=1,ntyp
    surfkey%lll = 950 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,surffld(:,:,j))
 ENDDO
 surfkey%lll = 999
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,0,1,1,1,0.,                   &
                surffld,fullfld,fracfld,wfrsum)
                IF (printlev > 1 ) CALL print_gribkey('Weighted:',surfkey)
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,surfkey%pos))
 
 
 !
 ! SURFRESERV.INTER Interception content
 !

 surfkey%ppp = 192
 DO j=1,ntyp
    surfkey%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,surffld(:,:,j))
 ENDDO
 surfkey%lll = 000
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,0,0,1,1,0.,                   &
                surffld,fullfld,fracfld,wfrsum)
                IF (printlev > 1 ) CALL print_gribkey('Weighted:',surfkey)
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,surfkey%pos))
 
 !
 ! SURFRESERV.NEIGE Snow depth
 !
 surfkey%ppp = 066
 DO j=1,ntyp
    surfkey%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,surffld(:,:,j))
 ENDDO
 surfkey%lll = 000
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,1,1,1,1,0.,                   &
                surffld,fullfld,fracfld,wfrsum)
                IF (printlev > 1 ) CALL print_gribkey('Weighted:',surfkey)
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,surfkey%pos))

 !
 ! SURFALBEDO NEIGE Snow albedo
 !
 surfkey%ppp = 190
 DO j=1,ntyp
    surfkey%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,surffld(:,:,j))
 ENDDO
 surfkey%lll = 000
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,1,1,1,1,0.,                   &
                surffld,fullfld,fracfld,wfrsum)
                IF (printlev > 1 ) CALL print_gribkey('Weighted:',surfkey)
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,surfkey%pos))

 !
 ! SURFDENSIT.NEIGE Snow density
 !

 surfkey%ppp = 191
 DO j=1,ntyp
    surfkey%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,surfkey,surffld(:,:,j))
 ENDDO
 surfkey%lll = 000
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,1,1,1,1,0.,                   &
                surffld,fullfld,fracfld,wfrsum)
                IF (printlev > 1 ) CALL print_gribkey('Weighted:',surfkey)
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,surfkey%pos))
 

 ! Clear some memory
 
 DEALLOCATE(surffld,fracfld,wfrsum)

 ENDIF  ! Read_external_surface

 !
 ! Read the rest of the fields 
 !

 surfkey%ppp = 001
 surfkey%lll = 000
 surfkey%ttt = 105
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 ps_pos = surfkey%pos

 !
 ! Set correct number of levels to read
 !

 IF (outgeo%nlev > ingeo%nlev ) THEN
    nreadkey_input = nreadkey - ( outgeo%nlev - ingeo%nlev ) * npar_mlev
 ELSE
    nreadkey_input = nreadkey
 ENDIF

 !
 ! Loop over all fields in the infile 
 ! read and interpolate them
 !

 WRITE(6,*)
 WRITE(6,*)'Read and Interpolate'
 WRITE(6,*)

 DO j=ps_pos,nreadkey_input


    CALL gread(lunit,ingeo%nlon,ingeo%nlat,readkey(j),fullfld)

    IF (readkey(j)%pos ==  -1 ) CYCLE

    !
    ! Destag wind components if needed
    !

    IF ( (readkey(j)%ppp == 33   .OR.         &
          readkey(j)%ppp == 34 ) .AND.        &
          readkey(j)%ttt == 109  )  THEN

          IF (printlev > 1 ) CALL print_gribkey('Restag:',readkey(j))
          
          CALL restag(fullfld,                  &
               ingeo%nlon,ingeo%nlat,           &
               ingeo%arakawa,outgeo%arakawa,    &
               readkey(j)%ppp)

    ENDIF

    !
    ! Do the horizontal interpolation
    !

    CALL interpolate(order,                      &
          ingeo%nlon, ingeo%nlat,fullfld,        &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,j))

    IF (printlev > 1 ) CALL print_gribkey('Interpolate:',readkey(j))

 ENDDO

 ! Close the gribfile
 CALL pbclose(lunit,iret)

 ! Clear working memory and interpolation
 DEALLOCATE(fullfld)
 CALL clear_interpol

 !
 ! Find corresponding u and v and rotate them 
 !

 ALLOCATE(uout(intpgeo%nlon,intpgeo%nlat),        &
          vout(intpgeo%nlon,intpgeo%nlat))

 J_LOOP : DO j=1,nreadkey_input

    IF ( readkey(j)%ppp == 33 ) THEN

            DO jj=1,nreadkey

               IF ( readkey(jj)%ppp == 34             .AND.  &
                    readkey(jj)%ttt == readkey(j)%ttt .AND.  &
                    readkey(jj)%lll == readkey(j)%lll       ) THEN

                    CALL rotate_winds(ingeo,intpgeo,               &
                         allfld(1:intpgeo%nlon,1:intpgeo%nlat, j), &
                         allfld(1:intpgeo%nlon,1:intpgeo%nlat,jj), &
                         uout,vout)

                    allfld(1:intpgeo%nlon,1:intpgeo%nlat, j) = uout
                    allfld(1:intpgeo%nlon,1:intpgeo%nlat,jj) = vout

                    IF (printlev > 1 ) CALL print_gribkey('Rotate:',readkey( j))
                    IF (printlev > 1 ) CALL print_gribkey('Rotate:',readkey(jj))

                    CYCLE J_LOOP

               ENDIF

            ENDDO

            CALL print_gribkey('Missing v:',readkey(j))
            CALL abort

    ENDIF

 ENDDO J_LOOP

 ! Clear working memory
 DEALLOCATE(uout,vout)
 CALL clear_rotation

 IF ( read_external_surface ) THEN


 ! ------------------------------------------
 ! ------- BEGINNING OF HARD SETTINGS -------
 ! ------------------------------------------

 !
 ! Set Resistance to evapotranspiration to fixed value
 ! SURFRES.EVAPOTRA
 !
 surfkey%ppp = 240
 surfkey%lll = 000
 surfkey%ttt = 105
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 IF (printlev > 1 ) CALL print_gribkey('Set constant:',surfkey)
 allfld(:,:,surfkey%pos ) = 0.1

 ! ------------------------------------------
 ! ---------- END OF HARD SETTINGS ----------
 ! ------------------------------------------

 !
 ! Now we can rescale the surface soil wetness and ice
 ! Scale m3/m3 -> kg/m2
 !
 !

 ! First find the soil depth
 climkey%ppp = 237
 climkey%lll = 000
 climkey%ttt = 105
 CALL soft_check_key(climkey,readkey(1:nreadkey),nreadkey)

 !
 ! Upper layer water and ice
 !
 surfkey%ppp = 086
 surfkey%lll = 000
 surfkey%ttt = 105
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = allfld(:,:,surfkey%pos) * rd1 * gconv
 IF (printlev > 1 ) CALL print_gribkey('Rescale:',surfkey)

 surfkey%ppp = 193
 surfkey%lll = 000
 surfkey%ttt = 105
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = MAX(0.,allfld(:,:,surfkey%pos) * rd1 * gconv)
 IF (printlev > 1 ) CALL print_gribkey('Rescale:',surfkey)

 !
 ! Bottom layer water and ice
 !
 surfkey%ppp = 086
 surfkey%lll = 999
 surfkey%ttt = 105
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = allfld(:,:,surfkey%pos) * allfld(:,:,climkey%pos) * gconv
 IF (printlev > 1 ) CALL print_gribkey('Rescale:',surfkey)

 surfkey%ppp = 193
 surfkey%lll = 999
 surfkey%ttt = 105
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = MAX(0.,allfld(:,:,surfkey%pos) * allfld(:,:,climkey%pos) * gconv)
 IF (printlev > 1 ) CALL print_gribkey('Rescale:',surfkey)

 ! Snow
 surfkey%ppp = 066
 surfkey%lll = 000
 surfkey%ttt = 105
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = allfld(:,:,surfkey%pos) * gconv
 IF (printlev > 1 ) CALL print_gribkey('Rescale:',surfkey)


 ENDIF

 !
 ! Make sure we don't waste time on vertical interpolation
 ! on atmospheric fields we haven't found
 !

 DO jj=1,npar_mlev
    DO j=ps_pos,nreadkey_input
       IF ( readkey(j)%pos /= -1 ) CYCLE
       IF ( mlevkey(jj)%ppp == readkey(j)%ppp ) THEN
           mlevkey(jj)%intpm = -1
           EXIT
       ENDIF
    ENDDO
 ENDDO

 !        
 ! Vertical interpolation
 !

 CALL vinterp(npar_mlev,nreadkey,ingeo%nlev,readkey,   &
              intpgeo,                                 &
              allfld(1:intpgeo%nlon,1:intpgeo%nlat,:), &
              inlev%af,inlev%bf,                       &
              climoro(1:intpgeo%nlon,1:intpgeo%nlat))

 DEALLOCATE(inlev%af,inlev%bf)

 !
 ! Adjust the number of fields if output levels are less then input levels
 !

 IF (outgeo%nlev < ingeo%nlev ) THEN
    nreadkey = nreadkey - ( ingeo%nlev - outgeo%nlev ) * npar_mlev
 ENDIF

 WRITE(6,*)'Done the vertical interpolation'

 !
 ! Check if cloud water was found on the file, 
 ! othervise estimate the amount
 !
 do_estimate_cloud_ice = .FALSE.
 DO j=ps_pos,nreadkey_input
    IF ( readkey(j)%ppp == 058 .AND. readkey(j)%pos == -1 ) THEN
       do_estimate_cloud_ice = .TRUE.
       EXIT 
    ENDIF
 ENDDO

 IF ( do_estimate_cloud_ice ) THEN

    WRITE(6,*)'Estimate cloude ice from cloud condensate '

    !
    ! Estimate partition between cloud ice and cloud water
    !
   
    ! Setup the probability of ice funciton
    CALL suhlcond(6)
   
    ! Loop over all levels
    DO j=1,outgeo%nlev
   
       ! Find cloud ice
       surfkey%ppp = 058
       surfkey%ttt = 109
       surfkey%lll = j
       CALL check_key(surfkey,readkey(1:nreadkey),nreadkey)
   
       IF ( surfkey%pos /= -1 ) CYCLE
       CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)

       ci_pos = surfkey%pos
   
       ! Find cloud water
       surfkey%ppp = 076
       surfkey%ttt = 109
       surfkey%lll = j
       CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
       IF ( surfkey%pos == -1 ) CYCLE
       cw_pos = surfkey%pos
   
       ! Find temperature
       surfkey%ppp = 011
       surfkey%ttt = 109
       surfkey%lll = j
       CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
       tt_pos = surfkey%pos
   
       ! Partition between cloud ice and water
       DO jj=1,intpgeo%nlat
       DO ii=1,intpgeo%nlon
          tt_ind = MAX(1, 1 + INT((ht273 - allfld(ii,jj,tt_pos))/dttabl))
          tt_ind = MIN(tt_ind,1750)
          allfld(ii,jj,ci_pos) = allfld(ii,jj,cw_pos) *        prbice(tt_ind)
          allfld(ii,jj,cw_pos) = allfld(ii,jj,cw_pos) * ( 1. - prbice(tt_ind))
       ENDDO
       ENDDO
   
    ENDDO

 ENDIF


 ! 
 ! Biperiodize the interpolated gridpoint data (because it is not done in output_2_fa )
 ! Do not touch the climate data since they are already biperiodic
 !

 DO j=npar_surf_clim + 1,nreadkey 

    IF (readkey(j)%nnn == 1) CYCLE

    gptmp = allfld(:,:,j)
    CALL ETIBIHIE(outgeo%nlon,outgeo%nlat, &
         1,outgeo%nlon-outgeo%nlon_e,      &
         outgeo%nlat-outgeo%nlat_e,1,      &
         outgeo%nlon,gptmp,                &
         .TRUE.,.TRUE.,0)
    allfld(:,:,j) = gptmp 

    IF (printlev > 1 ) CALL print_gribkey('Biper:',readkey(j))

 ENDDO

 !        
 ! Output
 !

 IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.ald'

 IF (ASSOCIATED(glist%ahalf)) DEALLOCATE(glist%ahalf,glist%bhalf)
 IF (ASSOCIATED(glist%afull)) DEALLOCATE(glist%afull,glist%bfull)

 ALLOCATE(glist%ahalf(outgeo%nlev+1),glist%bhalf(outgeo%nlev+1))

 glist%ahalf = ahalf(1:outgeo%nlev+1)
 glist%bhalf = bhalf(1:outgeo%nlev+1)

 CALL  output_2_fa(nreadkey,      &
                   outfile,       &
                   allfld(:,:,1:nreadkey))

 ! Clear memory
 DEALLOCATE(allfld,climoro,ltmp,gptmp)

 RETURN

END SUBROUTINE hl2ald
