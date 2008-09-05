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
                              max_atmkey,atmkey,mlevkey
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
            klsm,kst,ksst,                 &
            kswl1,kswl2,kswl3,kswl4,       &
            kstl1,kstl2,kstl3,kstl4,       &
            ksand,kclay,ksoildepth,        &
            ksurfice,kdeepice,kdeept,ksurft

 REAL   :: wx,wy

 REAL,    ALLOCATABLE ::    uout(:,:),                           &
                            vout(:,:),                           &
                          allfld(:,:,:),                         &
                         fracfld(:,:,:),                         &
                         surffld(:,:,:),                         &
                         fullfld(:,:),                           &
                         wfrsum(:,:),climoro(:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:)

 LOGICAL :: read_external_surface = .FALSE.,                     &
                            lwrap = .FALSE.

 TYPE (gribkey)  :: inkey,surfkey,climkey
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
 ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,nreadkey),		&
          fullfld(ingeo%nlon, ingeo%nlat))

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

    DO j=npar_surf_clim+1,npar_surf_clim + npar_surf

       IF (printlev > 1 ) CALL print_gribkey('Try:',readkey(j))
       CALL gread(lunit,filegeo%nlon,filegeo%nlat,readkey(j),   &
                  fullfld(1:filegeo%nlon,1:filegeo%nlat))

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
 ! Set correct number of levels to read
 !

 IF (outgeo%nlev > ingeo%nlev ) THEN
    nreadkey_input = nreadkey - ( outgeo%nlev - ingeo%nlev ) * npar_mlev
 ELSE
    nreadkey_input = nreadkey
 ENDIF

 DO j=jj,nreadkey_input

    !
    ! Loop over all fields in the infile 
    ! read and interpolate them
    !

    CALL gread(lunit,filegeo%nlon,filegeo%nlat,readkey(j),   &
               fullfld(1:filegeo%nlon,1:filegeo%nlat))

    IF ( readkey(j)%pos ==  -1 .OR. readkey(j)%pos == -99 ) CYCLE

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

 J_LOOP : DO j=1,nreadkey_input

    IF ( readkey(j)%ppp == 131 ) THEN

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
    allfld(:,:,surfkey%pos ) = 0.1

    ! ------------------------------------------
    ! ---------- END OF CONSTANT SETTINGS ------
    ! ------------------------------------------
    

    write(*,*) 'finding the fields'
! For moisture: first identify the necessary fields
    surfkey%ppp = 193
    surfkey%lll = 000
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    ksurfice=surfkey%pos

    surfkey%ppp = 193
    surfkey%lll = 999
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kdeepice=surfkey%pos

    surfkey%ppp = 039
    surfkey%lll = 000
    surfkey%ttt = 112
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kswl1=surfkey%pos

    surfkey%ppp = 040
    surfkey%lll = 007
    surfkey%ttt = 112
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kswl2=surfkey%pos

    surfkey%ppp = 041
    surfkey%lll = 028
    surfkey%ttt = 112
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kswl3=surfkey%pos
    readkey(kswl3)%lwrite=.FALSE.

    surfkey%ppp = 042
    surfkey%lll = 100
    surfkey%ttt = 112
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kswl4=surfkey%pos
    readkey(kswl4)%lwrite=.FALSE.

    surfkey%ppp = 237
    surfkey%lll = 000
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    ksoildepth=surfkey%pos

    surfkey%ppp = 225
    surfkey%lll = 000
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kclay=surfkey%pos

    surfkey%ppp = 226
    surfkey%lll = 000
    surfkey%ttt = 105
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    ksand=surfkey%pos

! "level 1" temperature is better for soil water calculations @@@ IS IT??? @@@
! but it is not written to output, because then "skin T" is better
    surfkey%ppp = 139
    surfkey%lll = 000
    surfkey%ttt = 112
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kstl1  = surfkey%pos
    readkey(kstl1)%lwrite=.FALSE.

! "level 2" temp was used for deep temperature
! this will change
! but for the moment it is still nominatively used.
    surfkey%ppp = 170
    surfkey%lll = 007
    surfkey%ttt = 112
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kstl2=surfkey%pos

    surfkey%ppp = 183
    surfkey%lll = 028
    surfkey%ttt = 112
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kstl3  = surfkey%pos
    readkey(kstl3)%lwrite=.FALSE.

    surfkey%ppp = 236
    surfkey%lll = 100
    surfkey%ttt = 112
    CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
    kstl4  = surfkey%pos
    readkey(kstl4)%lwrite=.FALSE.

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
       WHERE(allfld(1:intpgeo%nlon,1:intpgeo%nlat,klsm) < 0.1)
             allfld(1:intpgeo%nlon,1:intpgeo%nlat,kst )=         &
             allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst)
       END WHERE

       ! Do not write the SST field, has no meaning in ALADIN
       readkey(ksst)%lwrite = .FALSE.
 
       WRITE(6,*)'Mix ECMWF SST and surface temperature'

    ENDIF
    WRITE(6,*)

! In e901, "Deep temperature" is the mean of level 3 and level 4
! we write this to "level 2"
! however, using l2 is closer to Arpege!
   kdeept=kstl2
   ksurft=kst   

!    allfld(1:intpgeo%nlon,1:intpgeo%nlat,kdeept) =  &
!    & ( allfld(1:intpgeo%nlon,1:intpgeo%nlat,kstl3) + allfld(1:intpgeo%nlon,1:intpgeo%nlat,kstl4) )*0.5


! call soil water routine
  write(*,*) 'Calling SOILWATER routine'
  write(*,*) 'Fields (4W,4T):',kswl1,kswl2,kswl3,kswl4,kstl1,kstl2,kstl3,kstl4
  write(*,*) 'Fields (4S,2I):',klsm,ksand,kclay,ksoildepth,ksurfice,kdeepice
  CALL SOILWATER(intpgeo%nlon,intpgeo%nlat, &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,kswl1), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,kswl2), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,kswl3), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,kswl4), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksurft), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,kdeept), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,klsm ), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksand ), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,kclay ), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksoildepth ), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksurfice ), &
   &             allfld(1:intpgeo%nlon,1:intpgeo%nlat,kdeepice ) )
 ENDIF

 !
 ! Make sure we don't was time on vertical interpolation
 ! on atmospheric fields we haven't found
 !

 DO jj=1,npar_mlev
    DO j=1,nreadkey_input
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

 CALL vinterp(npar_mlev,nreadkey,ingeo%nlev,readkey,      &
              intpgeo,                                    &
              allfld(1:intpgeo%nlon,1:intpgeo%nlat,:),    &
              inlev%af,inlev%bf,                          &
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

 CALL  output_2_fa(nreadkey,      &
                   outfile,       &
                   allfld(:,:,1:nreadkey))

 RETURN

 DEALLOCATE(allfld,climoro,ltmp)

END SUBROUTINE ec2ald
