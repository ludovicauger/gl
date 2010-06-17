SUBROUTINE ec2ald(infile,outfile)
 
 !
 ! Main subroutine for preparation of LBC for ALADIN
 !
 ! Ulf Andrae, 2005, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,     ONLY : geometry,gribkey,levels
 USE griblist,  ONLY : glist,lgribprint,lgribinfo,maxkey,               &
                       soft_check_key,check_geo,print_geo,print_gribkey,&
                       lmakemean
 USE interpol,  ONLY : setup_interpol,setup_weights,interpolate
 USE rotations, ONLY : rotate_winds
 USE namelist_control, ONLY : outgeo,readkey,order,climate_file,        &
                              ahalf,bhalf,afull,bfull,printlev,         &
                              max_atmkey,atmkey,mlevkey
 USE konstants, ONLY : gconv,rd1

 IMPLICIT NONE

 ! Input

 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile

 ! Local

 INTEGER(KIND=jpim) :: i,j,jj,iret,        &
            lunit,faunit,                  &
            nreadkey,nsurfkey,             &
            knrec,                         &
            npar_surf,                     &
            npar_surf_clim,                &
            npar_mlev

 REAL(KIND=jprb)   :: wx,wy

 REAL(KIND=jprb),    ALLOCATABLE ::    uout(:,:),                &
                            vout(:,:),                           &
                          allfld(:,:,:),                         &
                         fullfld(:,:),                           &
                         climoro(:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:)

 LOGICAL :: read_external_surface = .FALSE.,                     &
                            lwrap = .FALSE.

 TYPE (gribkey)  :: surfkey,climkey
 TYPE (geometry) :: ingeo,climgeo,filegeo,intpgeo
 TYPE (levels)   :: inlev

 ! ----------------------------------------------------------------

 WRITE(6,*)
 WRITE(6,*)'This is the ECMWF to aladin converter'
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

 ! Copy geometric information
 ingeo   = glist%geo
 filegeo = glist%geo

 IF ( ingeo%projection == 0 ) THEN

    !
    ! Check if this is an wrap around field
    !
    ! make it between [-180,180]

    wx = ingeo%west - ingeo%dlon
    IF ( wx >  180._jprb ) wx = wx - 360._jprb
    IF ( wx < -180._jprb ) wx = wx + 360._jprb
    wy = ingeo%east
    IF ( wy >  180._jprb ) wy = wy - 360._jprb
    IF ( wy < -180._jprb ) wy = wy + 360._jprb

    IF ( ABS(wx-wy) < 1.e-3_jprb ) THEN

       !
       ! Make sure ingeo%west < ingeo%east
       !

       IF ( ingeo%west > ingeo%east ) THEN
          ingeo%west = ingeo%west - 360._jprb
          ingeo%east = ingeo%east - 360._jprb
       ENDIF

       WRITE(6,*)'This is a wrap around field'
       WRITE(6,*)'Old geometry'
       CALL print_geo(ingeo)

       !
       ! Add one column at each end 
       !

       lwrap      = .TRUE.
       ingeo%nlon = ingeo%nlon+2
       ingeo%east = ingeo%east + ingeo%dlon
       ingeo%west = ingeo%west - ingeo%dlon

       WRITE(6,*)'New geometry'
       CALL print_geo(ingeo)
       WRITE(6,*)

    ENDIF

 ENDIF
 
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

 CALL setup_ecmwf(nreadkey,            &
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

 ! Setup the interpolation weights
 ALLOCATE(ltmp(ingeo%nlon,ingeo%nlat))

 ltmp = .TRUE.

 !
 ! Do not interpolate the extention zone
 !
 intpgeo = outgeo
 intpgeo%nlon = outgeo%nlon - outgeo%nlon_e
 intpgeo%nlat = outgeo%nlat - outgeo%nlat_e

 CALL setup_interpol(ingeo,intpgeo)
 CALL setup_weights(order,intpgeo,ingeo,ltmp)

 !
 ! Allocate and initialize fields
 !
 ALLOCATE( allfld(outgeo%nlon,outgeo%nlat,nreadkey),            &
          fullfld(ingeo%nlon, ingeo%nlat))

  allfld = 0._jprb
 fullfld = 0._jprb

 !
 ! Get the aladin fg/climate data
 !

 ALLOCATE(climoro(outgeo%nlon,outgeo%nlat))

 nsurfkey = npar_surf_clim + npar_surf
 CALL get_aladin_climate(nsurfkey,readkey(1:nsurfkey),          &
      outgeo%nlon,outgeo%nlat,allfld(:,:,1:nsurfkey),climoro,   &
      climate_file,read_external_surface)

 IF ( read_external_surface ) THEN

    WRITE(6,*)'Read surface data from ECMWF'

    surfkey = readkey(1)

    !
    ! Read the surface fields if it is not found in the fg file
    ! Rescaling to fit ALADIN is done further down on the interpolated fields
    ! when we have read the climate fields
    !
   
    ! 1 -                SST
    ! 2 SURFTEMPERATURE  Surface temperature  
    ! 3 SURFRESERV.EAU   Surface soil wetness  - Weight between tiles
    ! 4 SURFRESERV.GLACE Frozen superficial soil wetness 
    ! 5 PROFTEMPERATURE  Deep soil temperature  - Weight between tiles
    ! 6 PROFRESERV.EAU   Deep soil wetness  - Weight between tiles
    ! 7 PROFRESERV.GLACE Frozen deep soil wetness
    ! 8 SURFRESERV.INTER Interception content
    ! 9 SURFRESERV.NEIGE Snow depth

    DO j=npar_surf_clim+1,npar_surf_clim + 1 + npar_surf

       IF (printlev > 1 ) CALL print_gribkey('Try:',readkey(j))
       CALL gread(lunit,filegeo%nlon,filegeo%nlat,readkey(j),   &
                  fullfld(1:filegeo%nlon,1:filegeo%nlat))

       IF ( (      readkey(j)%pos ==  -1   .OR.    & 
                   readkey(j)%pos == -99 ) .AND.   &
             .NOT. readkey(j)%loptional          ) THEN
         CALL print_gribkey('Missing:',readkey(j))
         CALL abort
       ENDIF

       IF ( lwrap ) THEN
           fullfld(2:filegeo%nlon+1,:) = fullfld(1:filegeo%nlon  ,:)
           fullfld(1               ,:) = fullfld(  filegeo%nlon+1,:)
           fullfld(ingeo%nlon      ,:) = fullfld(2               ,:)
       ENDIF

       IF (printlev > 1 ) CALL print_gribkey('Interpolate:',readkey(j))
       CALL interpolate(order,                      &
             ingeo%nlon, ingeo%nlat,fullfld,        &
            intpgeo%nlon,intpgeo%nlat,              &
            allfld(1:intpgeo%nlon,1:intpgeo%nlat,j))

    ENDDO
    
 ENDIF  ! Read_external_surface

 !
 ! Read the rest of the fields 
 !

 surfkey%ppp = 152
 surfkey%lll = 001
 surfkey%ttt = 109
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 jj = surfkey%pos

 !
 ! Loop over all fields in the infile 
 ! read and interpolate them
 !

 DO j=jj,nreadkey


    ! Skip non existing levels
    IF (readkey(j)%ttt == 109 .AND. readkey(j)%lll > ingeo%nlev ) CYCLE

    CALL gread(lunit,filegeo%nlon,filegeo%nlat,readkey(j),   &
               fullfld(1:filegeo%nlon,1:filegeo%nlat))

    IF ( (      readkey(j)%pos ==  -1   .OR.    & 
               readkey(j)%pos == -99 ) .AND.    &
          .NOT. readkey(j)%loptional          ) THEN
      CALL print_gribkey('Missing:',readkey(j))
      CALL abort
    ENDIF


    IF ( lwrap ) THEN
       fullfld(2:filegeo%nlon+1,:) = fullfld(1:filegeo%nlon,:)
       fullfld(1,:)                = fullfld(filegeo%nlon,:)
       fullfld(ingeo%nlon,:)       = fullfld(2,:)
    ENDIF

    !
    ! Destag wind components if needed
    !

    IF ( (readkey(j)%ppp == 131   .OR.         &
          readkey(j)%ppp == 132 ) .AND.        &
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

 CALL pbclose(lunit,iret)

 DEALLOCATE(fullfld)

 !
 ! Find corresponding u and v and rotate them 
 !

 ALLOCATE(uout(intpgeo%nlon,intpgeo%nlat),        &
          vout(intpgeo%nlon,intpgeo%nlat))

 J_LOOP : DO j=1,nreadkey

    IF ( readkey(j)%ppp == 131         .AND.         &
         readkey(j)%ttt == 109         .AND.         &
         readkey(j)%lll <= ingeo%nlev ) THEN

            DO jj=1,nreadkey

               IF ( readkey(jj)%ppp == 132            .AND.  &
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

 DEALLOCATE(uout,vout)

 IF ( read_external_surface ) THEN

    ! ------------------------------------------
    ! ------- BEGINNING OF CONSTANT SETTINGS ---
    ! ------------------------------------------

    !
    !11 SURFRES.EVAPOTRA              240                Resistance to evapotranspiration
    !
    surfkey%ppp = 240
    surfkey%lll = 000
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    IF (printlev > 1 ) CALL print_gribkey('Set constant:',surfkey)
    allfld(:,:,surfkey%pos ) = 0.1_jprb

    !
    ! 9 SURFRESERV.GLACE (kg/m2)      ??? (m3/m3)        Frozen superficial soil wetness 
    !
    surfkey%ppp = 193
    surfkey%lll = 000
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    IF (printlev > 1 ) CALL print_gribkey('Set constant:',surfkey)
    allfld(:,:,surfkey%pos ) = 0.0_jprb

    !
    !10 PROFRESERV.GLACE (kg/m2)      ??? (m3/m3)        Frozen deep soil wetness
    !
    surfkey%ppp = 193
    surfkey%lll = 999
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    IF (printlev > 1 ) CALL print_gribkey('Set constant:',surfkey)
    allfld(:,:,surfkey%pos ) = 0.0_jprb

    ! ------------------------------------------
    ! ---------- END OF CONSTANT SETTINGS ------
    ! ------------------------------------------

 ENDIF

 !
 ! Make sure we don't waste time on vertical interpolation
 ! on atmospheric fields we haven't found
 ! Check level 1 and assume the same for the other levels
 !

 DO jj=5,npar_mlev

    surfkey%ppp = mlevkey(jj)%ppp
    surfkey%lll = 001
    surfkey%ttt = 109
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)

    IF ( readkey(surfkey%pos)%pos /= -1 ) CYCLE
    mlevkey(jj)%intpm = -1

 ENDDO

 !        
 ! Vertical interpolation
 !

 WRITE(6,*)'Call the vertical interpolation'

 CALL vinterp(npar_mlev,nreadkey,ingeo%nlev,readkey,      &
              intpgeo,                                    &
              allfld(1:intpgeo%nlon,1:intpgeo%nlat,:),    &
              inlev%af,inlev%bf,                          &
              climoro(1:intpgeo%nlon,1:intpgeo%nlat))

 DEALLOCATE(inlev%af,inlev%bf)

 WRITE(6,*)'Done the vertical interpolation'

 !
 ! Force scalars to > 0.
 !

 DO j=1,nreadkey

    DO i=1,max_atmkey

       IF ( readkey(j)%ppp == atmkey(i)%ppp ) THEN
          surfkey%ppp = readkey(j)%ppp
          surfkey%lll = readkey(j)%lll
          surfkey%ttt = readkey(j)%ttt
          CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
          allfld(:,:,surfkey%pos)  = MAX(0.0_jprb,allfld(:,:,surfkey%pos))
          CALL print_gribkey('Modified:',surfkey)
       ENDIF

    ENDDO

    IF ( readkey(j)%ppp == 133 .AND.    &
         readkey(j)%ttt == 109            ) THEN
          surfkey%ppp = readkey(j)%ppp
          surfkey%lll = readkey(j)%lll
          surfkey%ttt = readkey(j)%ttt
          CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
          allfld(:,:,surfkey%pos)  = MAX(0.0_jprb,allfld(:,:,surfkey%pos))
          CALL print_gribkey('Modified:',surfkey)
    ENDIF

 ENDDO

 ! First find the soil depth
 climkey%ppp = 237
 climkey%lll = 000
 climkey%ttt = 105
 CALL soft_check_key(climkey,readkey(1:nreadkey),nreadkey)

 ! Surface soil wetness
 surfkey%ppp = 039
 surfkey%lll = 000
 surfkey%ttt = 112
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = MAX(0.0_jprb,allfld(:,:,surfkey%pos)*rd1*gconv)
 IF (printlev > 1 ) CALL print_gribkey('Modified:',surfkey)

 ! Deep soil wetness
 surfkey%ppp = 040
 surfkey%lll = 007
 surfkey%ttt = 112
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = MAX(0.0_jprb,allfld(:,:,surfkey%pos))
 allfld(:,:,surfkey%pos)  = allfld(:,:,surfkey%pos) * allfld(:,:,climkey%pos) * gconv
 IF (printlev > 1 ) CALL print_gribkey('Modified:',surfkey)

 ! Snow depth
 surfkey%ppp = 141
 surfkey%lll = 000
 surfkey%ttt = 001
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = MAX(0.0_jprb,allfld(:,:,surfkey%pos)*gconv)
 IF (printlev > 1 ) CALL print_gribkey('Modified:',surfkey)

 ! Canopy water
 surfkey%ppp = 198
 surfkey%lll = 000
 surfkey%ttt = 001
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = MAX(0.0_jprb,allfld(:,:,surfkey%pos))
 IF (printlev > 1 ) CALL print_gribkey('Modified:',surfkey)

 ! 
 ! Biperiodize the interpolated gridpoint data (because it is not done in output_2_fa )
 ! Do not touch the climate data since they are already biperiodic
 !

 DO j=npar_surf_clim + 1,nreadkey 

    IF (readkey(j)%nnn == 1) CYCLE

    CALL ETIBIHIE(outgeo%nlon,outgeo%nlat, &
         1,outgeo%nlon-outgeo%nlon_e,      &
         outgeo%nlat-outgeo%nlat_e,1,      &
         outgeo%nlon,allfld(:,:,j),        &
         .TRUE.,.TRUE.,0)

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

 RETURN

 DEALLOCATE(allfld,climoro,ltmp)

END SUBROUTINE ec2ald
