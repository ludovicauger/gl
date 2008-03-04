SUBROUTINE ec2ald(infile,outfile)
 
 !
 ! Main subroutine for preparation of LBC for ALADIN
 !
 ! Ulf Andrae, 2005, SMHI
 !

 ! Modules

 USE types,     ONLY : geometry,gribkey,levels
 USE griblist,  ONLY : glist,lgribprint,lgribinfo,maxkey,               &
                       soft_check_key,check_geo,print_geo,print_gribkey,&
                       lmakemean
 USE interpol,  ONLY : setup_interpol,setup_weights,interpolate
 USE rotations, ONLY : rotate_winds
 USE namelist_control, ONLY : outgeo,readkey,order,climate_file,        &
                              ahalf,bhalf,afull,bfull,printlev,         &
                              max_atmkey,atmkey
 USE constants, ONLY : gconv,rd1

 IMPLICIT NONE

 ! Input

 CHARACTER(LEN=150), INTENT(IN   ) :: infile
 CHARACTER(LEN=150), INTENT(INOUT) :: outfile

 ! Local

 INTEGER :: i,ii,j,jj,iret,                &
            lunit,ounit,faunit,            &
            nreadkey,nsurfkey,		   &
            lev,knrec,ntyp,   		   &
            nreadkey_input,                &
            npar_surf,                     &
            npar_surf_clim,                &
            npar_mlev,                     &
            klsm,kst,ksst

 REAL   :: wx,wy

 REAL,    ALLOCATABLE ::    uout(:,:),                           &
                            vout(:,:),                           &
                          allfld(:,:,:),                         &
                         fracfld(:,:,:),                         &
                         surffld(:,:,:),                         &
                         fullfld(:,:,:),                         &
                         wfrsum(:,:),climoro(:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:)

 LOGICAL :: read_external_surface = .FALSE.,                     &
                            lwrap = .FALSE.

 TYPE (gribkey)  :: inkey,surfkey,climkey
 TYPE (geometry) :: ingeo,climgeo,filegeo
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
    IF ( wx >  180. ) wx = wx - 360.
    IF ( wx < -180. ) wx = wx + 360.
    wy = ingeo%east
    IF ( wy >  180. ) wy = wy - 360.
    IF ( wy < -180. ) wy = wy + 360.

    IF ( ABS(wx-wy) < 1.e-3 ) THEN

       !
       ! Add one column at each end 
       !

       WRITE(6,*)'This is a wrap around field'
       WRITE(6,*)'Old geometry'
       CALL print_geo(ingeo)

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
 CALL setup_interpol(ingeo,outgeo)
 CALL setup_weights(order,outgeo,ingeo,ltmp)

 !
 ! Allocate and initialize fields
 !
 ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,nreadkey),		&
          fullfld(ingeo%nlon, ingeo%nlat,nreadkey))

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
       CALL gread(lunit,filegeo%nlon,filegeo%nlat,readkey(j),fullfld(1:filegeo%nlon,1:filegeo%nlat,j))

       IF ( lwrap ) THEN
           fullfld(2:filegeo%nlon+1,:,j) = fullfld(1:filegeo%nlon  ,:,j)
           fullfld(1               ,:,j) = fullfld(  filegeo%nlon+1,:,j)
           fullfld(ingeo%nlon      ,:,j) = fullfld(2               ,:,j)
       ENDIF

       IF (printlev > 1 ) CALL print_gribkey('Interpolate:',readkey(j))
       CALL interpolate(order,                      &
             ingeo%nlon, ingeo%nlat,fullfld(:,:,j), &
            outgeo%nlon,outgeo%nlat, allfld(:,:,j))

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
 ! Set correct number of levels to read
 !

 IF (outgeo%nlev > ingeo%nlev ) THEN
    nreadkey_input = nreadkey - ( outgeo%nlev - ingeo%nlev ) * npar_mlev
 ELSE
    nreadkey_input = nreadkey
 ENDIF

 DO j=jj,nreadkey_input

    CALL gread(lunit,filegeo%nlon,filegeo%nlat,readkey(j),   &
               fullfld(1:filegeo%nlon,1:filegeo%nlat,j))

    IF ( lwrap ) THEN
       fullfld(2:filegeo%nlon+1,:,j) = fullfld(1:filegeo%nlon,:,j)
       fullfld(1,:,j)                = fullfld(filegeo%nlon,:,j)
       fullfld(ingeo%nlon,:,j)       = fullfld(2,:,j)
    ENDIF

 ENDDO

 !
 ! Loop over all fields in the infile 
 ! and interpolate them
 !

 WRITE(6,*)
 WRITE(6,*)'Interpolate horizontally'
 WRITE(6,*)

 DO j=jj,nreadkey_input

       IF (readkey(j)%pos == -99 ) CYCLE
       !
       ! Destag wind components if needed
       !

       IF ( (readkey(j)%ppp == 131   .OR.         &
             readkey(j)%ppp == 132 ) .AND.        &
             readkey(j)%ttt == 109  )  THEN

             IF (printlev > 1 ) CALL print_gribkey('Restag:',readkey(j))
             
             CALL restag(fullfld(:,:,j),           &
                  ingeo%nlon,ingeo%nlat,           &
                  ingeo%arakawa,outgeo%arakawa,    &
                  readkey(j)%ppp)

       ENDIF

       !
       ! Do the horizontal interpolation
       !

       CALL interpolate(order,                      &
             ingeo%nlon, ingeo%nlat,fullfld(:,:,j), &
            outgeo%nlon,outgeo%nlat, allfld(:,:,j))

       IF (lmakemean) THEN
          readkey(j)%fmin = MINVAL(allfld(:,:,j))
          readkey(j)%fmax = MAXVAL(allfld(:,:,j))
          readkey(j)%fmen = SUM(allfld(:,:,j))/FLOAT(outgeo%nlon*outgeo%nlat)
       ENDIF
       IF (printlev > 1 ) CALL print_gribkey('Interpolate:',readkey(j))



 ENDDO

 CALL pbclose(lunit,iret)

 DEALLOCATE(fullfld)

 !
 ! Find corresponding u and v and rotate them 
 !

 ALLOCATE(uout(outgeo%nlon,outgeo%nlat),        &
          vout(outgeo%nlon,outgeo%nlat))

 J_LOOP : DO j=1,nreadkey_input

    IF ( readkey(j)%ppp == 131 ) THEN

            DO jj=1,nreadkey

               IF ( readkey(jj)%ppp == 132            .AND.  &
                    readkey(jj)%ttt == readkey(j)%ttt .AND.  &
                    readkey(jj)%lll == readkey(j)%lll       ) THEN

                    CALL rotate_winds(ingeo,outgeo,     &
                         allfld(:,:,j),allfld(:,:,jj),  &
                         uout,vout)

                    allfld(:,:,j ) = uout
                    allfld(:,:,jj) = vout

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
    allfld(:,:,surfkey%pos ) = 0.1

    !
    ! 9 SURFRESERV.GLACE (kg/m2)      ??? (m3/m3)        Frozen superficial soil wetness 
    !
    surfkey%ppp = 193
    surfkey%lll = 000
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    IF (printlev > 1 ) CALL print_gribkey('Set constant:',surfkey)
    allfld(:,:,surfkey%pos ) = 0.0

    !
    !10 PROFRESERV.GLACE (kg/m2)      ??? (m3/m3)        Frozen deep soil wetness
    !
    surfkey%ppp = 193
    surfkey%lll = 999
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    IF (printlev > 1 ) CALL print_gribkey('Set constant:',surfkey)
    allfld(:,:,surfkey%pos ) = 0.0

    ! ------------------------------------------
    ! ---------- END OF CONSTANT SETTINGS ------
    ! ------------------------------------------

    ! 
    ! Mix SST and surface temperature
    ! 

    ! Save LandSeaMask key
    surfkey%ppp = 081
    surfkey%lll = 000
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    klsm = surfkey%pos

    ! Save Surf. Temp. key
    surfkey%ppp = 235
    surfkey%lll = 000
    surfkey%ttt = 001
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kst  = surfkey%pos

    ! Save SST key
    surfkey%ppp = 034
    surfkey%lll = 000
    surfkey%ttt = 001
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    ksst = surfkey%pos
 
    WRITE(6,*)
    IF ( readkey(ksst)%pos == -1 ) THEN

       WRITE(6,*)'No ECMWF SST is found'

    ELSE

       ! Use surface temperature at land points and SST elsewhere
       WHERE(allfld(:,:,klsm) < 0.1)
          allfld(:,:,kst)=allfld(:,:,ksst)
       END WHERE

       ! Do not write the SST field, has no meaning in ALADIN
       readkey(ksst)%lwrite = .FALSE.
 
       WRITE(6,*)'Mix ECMWF SST and surface temperature'

    ENDIF
    WRITE(6,*)

 ENDIF

 !        
 ! Vertical interpolation
 !

 CALL vinterp(npar_mlev,nreadkey,ingeo%nlev,readkey,allfld,		&
      inlev%af,inlev%bf,climoro)


 DEALLOCATE(inlev%af,inlev%bf)

 !
 ! Adjust the number of fields if output levels are less then input levels
 !

 IF (outgeo%nlev < ingeo%nlev ) THEN
    nreadkey = nreadkey - ( ingeo%nlev - outgeo%nlev ) * npar_mlev
 ENDIF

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
          allfld(:,:,surfkey%pos)  = MAX(0.,allfld(:,:,surfkey%pos))
          CALL print_gribkey('Modified:',surfkey)
       ENDIF

    ENDDO

    IF ( readkey(j)%ppp == 133 .AND.    &
         readkey(j)%ttt == 109            ) THEN
          surfkey%ppp = readkey(j)%ppp
          surfkey%lll = readkey(j)%lll
          surfkey%ttt = readkey(j)%ttt
          CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
          allfld(:,:,surfkey%pos)  = MAX(0.,allfld(:,:,surfkey%pos))
          CALL print_gribkey('Modified:',surfkey)
    ENDIF

 ENDDO

 ! Surface soil wetness
 surfkey%ppp = 039
 surfkey%lll = 000
 surfkey%ttt = 112
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = MAX(0.,allfld(:,:,surfkey%pos))
 IF (printlev > 1 ) CALL print_gribkey('Modified:',surfkey)

 ! Deep soil wetness
 surfkey%ppp = 040
 surfkey%lll = 007
 surfkey%ttt = 112
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = MAX(0.,allfld(:,:,surfkey%pos))
 IF (printlev > 1 ) CALL print_gribkey('Modified:',surfkey)

 ! Snow depth
 surfkey%ppp = 141
 surfkey%lll = 000
 surfkey%ttt = 001
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = MAX(0.,allfld(:,:,surfkey%pos))
 IF (printlev > 1 ) CALL print_gribkey('Modified:',surfkey)

 ! Canopy water
 surfkey%ppp = 198
 surfkey%lll = 000
 surfkey%ttt = 001
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 allfld(:,:,surfkey%pos)  = MAX(0.,allfld(:,:,surfkey%pos))
 IF (printlev > 1 ) CALL print_gribkey('Modified:',surfkey)


 ! 
 ! Biperiodize the interpolated gridpoint data (because it is not done in output_2_fa )
 ! Do not touch the climate data since they are already biperiodic
 !

 DO j=npar_surf_clim + 1,nreadkey 
    IF (readkey(j)%nnn == 1) CYCLE
    CALL biper(allfld(:,:,j),outgeo%nlon,outgeo%nlat,outgeo%nlon_e,outgeo%nlat_e)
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

 CALL  output_2_fa(inkey,         &
                   nreadkey,      &
                   outfile,       &
                   allfld(:,:,1:nreadkey))

 RETURN

 DEALLOCATE(allfld,climoro,ltmp)

END SUBROUTINE ec2ald
