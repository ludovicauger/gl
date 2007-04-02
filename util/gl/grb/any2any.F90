SUBROUTINE any2any(infile,outfile)
 
 !
 ! This subroutine can:
 !
 ! Interpolate from projection (0,3,5,10) to (0,3,5,10)
 ! Rotate winds from projection (0,3,10) to (0,3,10)
 ! Project on spectral space
 ! Output as GRIB, FA, lfi or single ascii grindpoint file
 !
 ! Ulf Andrae, 2004-2006, SMHI
 !

 ! Modules

 USE types,     ONLY : geometry,gribkey,trans

 USE constants, ONLY : refpres,degm

 USE griblist,  ONLY : glist,lgribprint,lgribinfo,maxkey,               &
                       soft_check_key,check_geo,print_geo,print_gribkey,&
                       print_allkeys,lmakemean

 USE fa_and_grib,  ONLY : find_fa

 USE interpol,  ONLY : clear_interpol,setup_interpol,setup_weights,     &
                       interpolate,resample, is_a_field,demand_inside,            &
                       gp_lat,gp_lon,lat_ind,lon_ind

 USE rotations, ONLY : rotate_winds,rotate_a_field,rp_lat,rp_lon

 USE namelist_control, ONLY : outgeo,readkey,pppkey,                    &
                              order,lwrite_grib,                        &
                              lread_grib,lread_fa,lread_lfi,            &
                              gplat,gplon,linterp_field,                &
                              lphys_area,printlev,lacademic,lpp_2d,     &
                              write_gmt,ldemand_inside,lresample

 IMPLICIT NONE


 ! Input

 CHARACTER(LEN=150), INTENT(IN   ) :: infile
 CHARACTER(LEN=150), INTENT(INOUT) :: outfile


 ! Local

 INTEGER :: i,j,jj,iret,                &
            nlon,nlat,nlev,             &
            lunit,ounit,                &
            nreadkey,npppkey,           &
            ntotalkey,                  &
            lev,knrec,ikey,iii,jjj

 REAL    :: wx,wy,insize,outsize

 REAL,    ALLOCATABLE :: infld(:,:),uout(:,:),vout(:,:),                &
                         allfld(:,:,:)
 !                       inafull(:),inbfull(:),                         &
 !                       inahalf(:),inbhalf(:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:)

 TYPE (gribkey)  :: inkey
 TYPE (geometry) :: ingeo
 TYPE (trans)    :: t

 ! Function

 LOGICAL :: same_geo
 
 LOGICAL :: lmakemean_local

 ! ----------------------------------------------------------------

 lunit = 30
 ounit = 31

 !
 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.
 lmakemean_local = lmakemean

 lmakemean = .FALSE.
 IF (lread_grib) THEN
    CALL gropen(lunit,infile)
#ifdef ALADIN
 ELSEIF(lread_fa .OR. lread_lfi) THEN
    CALL fa_or_lfi(infile,lunit)
#endif
 ELSE
    WRITE(6,*)'This should not happen in any2any'
    CALL abort
 ENDIF

 lmakemean = lmakemean_local

 ingeo = glist%geo

 !
 ! Adjust output domain according to namelist choices
 !

 CALL adjust_area(ingeo)

 !
 ! Setup read list according to readkey
 ! Copy date and time to the inkey
 !

 READKEY_TEST : IF ( readkey(1)%ppp  == -1 .AND.    &
                     readkey(1)%name == '#'      ) THEN

    !
    ! readkey is not defined by user. Extract all data
    !

    j = 0
    DO i=1,glist%nkey
       IF ( glist%key(i)%ppp == 254 ) CYCLE
       j = j + 1
       readkey(j) = glist%key(i)
       IF (printlev > 1 ) CALL print_gribkey('Found:',readkey(j))
    ENDDO
    nreadkey = j

 ELSE

    !
    ! readkey is defined by user. Extract requested data
    !

    nreadkey = 0
    MAXKEY_LOOP : DO i=1,maxkey

       IF (readkey(i)%name /='#' ) THEN

          !
          ! Search first by FA/lfi names
          !

          CALL find_fa(readkey(i)%name,t)
          readkey(i)%ggg = t%tab
          readkey(i)%ppp = t%par
          readkey(i)%lll = t%lev
          readkey(i)%ttt = t%typ

          nreadkey = nreadkey + 1 
          CALL soft_check_key(readkey(i),glist%key,glist%nkey)

          IF (readkey(i)%pos == -1 ) THEN
             CALL print_gribkey('Not found in file',readkey(i))
          ELSE
             CALL print_gribkey('Found',readkey(i))
          ENDIF

       ELSEIF (readkey(i)%ppp > 0 ) THEN

          !
          ! Search by GRIB parameters
          !

          nreadkey = nreadkey + 1 
          CALL soft_check_key(readkey(i),glist%key,glist%nkey)

          IF (readkey(i)%pos == -1 ) THEN
             CALL print_gribkey('Not found in file',readkey(i))
          ELSE
             CALL print_gribkey('Found',readkey(i))
          ENDIF

       ENDIF

    ENDDO MAXKEY_LOOP

 ENDIF READKEY_TEST

 npppkey = 0
 IF (pppkey(1)%ppp /= -1 .OR. lpp_2d ) THEN

    IF ( pppkey(1)%ppp == -1 .AND. lpp_2d ) THEN
       pppkey(1:glist%geo%nlev)%ppp = 040
       pppkey(1:glist%geo%nlev)%ttt = 109
       DO j=1,glist%geo%nlev
          pppkey(j)%lll = j
       ENDDO
    ENDIF
 
    j = 0
    DO i=1,maxkey
       IF( pppkey(i)%ppp == -1 ) EXIT
       j = j + 1

       readkey(nreadkey+j) = readkey(1)

       readkey(nreadkey+j)%ppp = pppkey(j)%ppp
       readkey(nreadkey+j)%lll = pppkey(j)%lll
       readkey(nreadkey+j)%ttt = pppkey(j)%ttt
       readkey(nreadkey+j)%pos = -1
       readkey(nreadkey+j)%name= '#'
       IF (printlev > 0 ) CALL print_gribkey('NEW KEY:',readkey(nreadkey+j))

    ENDDO
    npppkey = j

    IF ( npppkey + nreadkey > maxkey ) THEN
       WRITE(6,*)'Increase maxkey to ', nreadkey,npppkey,npppkey+nreadkey
       CALL abort
    ENDIF
 ENDIF

 ntotalkey = nreadkey + npppkey

 inkey = readkey(1)

 !
 ! Setup interpolation
 !

 IF (.NOT. same_geo(ingeo,outgeo)) THEN

    WRITE(6,*)
    WRITE(6,*)'Prepare for interpolation'
    WRITE(6,*)

    ! Setup the interpolation weights
    CALL clear_interpol

    ALLOCATE(ltmp(ingeo%nlat,ingeo%nlon))
    ltmp = .TRUE.

    IF (.NOT. linterp_field) THEN
       ! This is gridpoint interpolations
       is_a_field = linterp_field
       ALLOCATE(gp_lat(outgeo%nlon),gp_lon(outgeo%nlon))
       gp_lat = gplat(1:outgeo%nlon)
       gp_lon = gplon(1:outgeo%nlon)
    ENDIF

    IF ( lresample ) THEN


       demand_inside = .FALSE.

       ! Make resolution comparison in meters
       insize  =  ingeo%dlat
       outsize = outgeo%dlat

       IF ( insize  < 5. ) insize  = insize * 110000.
       IF ( outsize < 5. ) outsize = outsize * 110000.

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

          CALL setup_interpol(outgeo,ingeo)
          CALL setup_weights(0,ingeo,outgeo,ltmp)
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
 ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))

 !
 ! Loop over all fields in the infile 
 ! and interpolate or copy them
 !

 DO j=1,nreadkey

 !  IF (readkey(j)%pos == -1 ) THEN
 !     allfld(:,:,j) = 0.
 !     CYCLE
 !  ENDIF

    inkey%pos  = 0
    inkey%ppp  = readkey(j)%ppp
    inkey%ttt  = readkey(j)%ttt
    inkey%lll  = readkey(j)%lll
    inkey%name = readkey(j)%name

    IF (lread_grib) THEN
       CALL gread(lunit,ingeo%nlon,ingeo%nlat,inkey,infld)
    ELSEIF(lread_fa) THEN
#ifdef ALADIN
       CALL fread(lunit,ingeo%nlon,ingeo%nlat,inkey,infld)

       IF (inkey%ppp == 001 .AND.      &
           inkey%lll == 000 .AND.      &
           inkey%ttt == 105 ) THEN
           IF ( MAXVAL(infld) < 100. ) infld = EXP(infld)
       ENDIF
    ELSEIF(lread_lfi) THEN
       CALL lfiread(lunit,ingeo%nlon,ingeo%nlat,inkey,infld)
#endif
    ELSE
       WRITE(6,*)'This should not happen when reading in any2any'
       CALL abort
    ENDIF

!   IF (inkey%pos < 0 ) CALL abort

       !
       ! Destag wind components if needed
       !

       IF ( (readkey(j)%ppp == 33 .OR.readkey(j)%ppp == 34 ) .AND. &
            (readkey(j)%ttt == 109.OR.readkey(j)%ttt == 100) .AND. &
            (ingeo%arakawa /= outgeo%arakawa )                      ) THEN

            IF (printlev > 1 ) CALL print_gribkey('Restag:',inkey)
             
             CALL restag(infld,                    &
                  ingeo%nlon,ingeo%nlat,           &
                  ingeo%arakawa,outgeo%arakawa,    &
                  readkey(j)%ppp)

       ENDIF

       !
       ! Do the horizontal interpolation
       !

       IF ( .NOT. same_geo(ingeo,outgeo)) THEN
          IF ( lresample ) THEN
             IF (printlev > 1 ) CALL print_gribkey('Resample:',inkey)
             CALL resample(ingeo,outgeo,infld,allfld(:,:,j),ltmp)
          ELSE
             IF (printlev > 1 ) CALL print_gribkey('Interpolate:',inkey)
             CALL interpolate(order,                  &
                ingeo%nlon, ingeo%nlat, infld,        &
               outgeo%nlon,outgeo%nlat,allfld(:,:,j))
           ENDIF
       ELSE
          allfld(:,:,j) = infld
          IF (printlev > 1 ) CALL print_gribkey('Copy:',readkey(j))
       ENDIF

 ENDDO

 !
 ! Do not deallocate interpolation data yet 
 ! if we are dealing with geopoint output
 !
 IF (linterp_field) CALL clear_interpol


 !
 ! Close GRIB/FA/lfi files
 !
 IF (lread_grib) THEN
    CALL pbclose(lunit,iret)
 ELSE
#ifdef ALADIN
    CALL lfifer(iret,lunit,' ')
#endif
 ENDIF

#ifdef ALADIN

 !
 ! First rotate SURFEX surface winds from geographical grid to model grid
 !
 IF ( lread_lfi ) CALL rotate_surfex_winds(nreadkey,outgeo,readkey,allfld(:,:,1:nreadkey))

#endif

 !
 ! Find corresponding u and v and rotate them 
 !

 IF (.NOT. same_geo(ingeo,outgeo)) THEN

    ALLOCATE(uout(outgeo%nlon,outgeo%nlat),vout(outgeo%nlon,outgeo%nlat))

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

    IF ( readkey(j)%ppp == 33 ) THEN

            DO jj=1,nreadkey

               IF ( readkey(jj)%ppp == 34             .AND.  &
                    readkey(jj)%ttt == readkey(j)%ttt .AND.  &
                    readkey(jj)%lll == readkey(j)%lll       ) THEN

                    CALL rotate_winds(ingeo,outgeo,     &
                         allfld(:,:,j),allfld(:,:,jj),  &
                         uout,vout)

                    allfld(:,:,j ) = uout
                    allfld(:,:,jj) = vout

                    IF (printlev > 1 ) WRITE(6,*)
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

 ENDIF

 !        
 ! Derived quantities
 !

 IF ( npppkey /= 0 ) THEN

    nreadkey = nreadkey + npppkey

    DO j=1,nreadkey

     IF (readkey(j)%pos == -1 ) THEN

     SELECT CASE(readkey(j)%ppp)

     CASE(61)

#ifdef ALADIN
        IF ( lread_lfi ) THEN
      
        ! - AROME -
        ! Calculate total precipitation from 
        ! rain + snow + graupel

        inkey%ppp = 061
        inkey%lll = 000
        inkey%ttt = 105
        CALL soft_check_key(inkey,readkey,nreadkey)
        ikey = inkey%pos

        inkey%ppp = 062
        inkey%lll = 755
        inkey%ttt = 105
        CALL soft_check_key(inkey,readkey,nreadkey)
        allfld(:,:,ikey) = allfld(:,:,inkey%pos) 
   
        inkey%ppp = 079
        inkey%lll = 755
        inkey%ttt = 105
        CALL soft_check_key(inkey,readkey,nreadkey)
        allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos) 
   
        inkey%ppp = 201
        inkey%lll = 755
        inkey%ttt = 105
        CALL soft_check_key(inkey,readkey,nreadkey)
        allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos) 
   
        ENDIF

#endif

     CASE DEFAULT
   
     END SELECT

     ENDIF

    ENDDO

 ENDIF

 !        
 ! Output to GRIB,FA or gridpoint file
 !

#ifdef ALADIN
 IF (ingeo%nlon == 1) THEN

    !
    ! This is a 2D input from ALADIN 
    ! Prescribe geographical values
    ! 

    nreadkey = nreadkey + npppkey

    ! 
    ! Postprocess to get vertical velocity and other quantities
    ! 

    IF ( lpp_2d ) CALL mflux(ingeo,glist%ahalf,glist%bhalf,refpres,   &
                             allfld,readkey(1:nreadkey),nreadkey,write_gmt)

    outgeo = ingeo

    outgeo%projection = 0
    outgeo%south      = 0.
    outgeo%north      = ( ingeo%nlat -1 ) * ingeo%dlat /degm
    outgeo%east       = 0.
    outgeo%west       = 0.
    outgeo%dlon       = ingeo%dlon / degm
    outgeo%dlat       = ingeo%dlat / degm
    outgeo%polat      = -90.
    outgeo%polon      = 0.

 ENDIF
#endif

 IF (linterp_field) THEN

    IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.new'

    IF (lwrite_grib) THEN


    CALL  output_2_grib(inkey,         &
                        nreadkey,      &
                        outfile,       &
                        allfld)
 
    ELSE
#ifdef ALADIN
    CALL  output_2_fa(inkey,         &
                      nreadkey,      &
                      outfile,       &
                      allfld)
#endif

    ENDIF ! lwrite_grib

 ELSE

    CALL output_2_gp(allfld,nreadkey)

 ENDIF

 CALL clear_interpol
 IF ( ALLOCATED(ltmp)) DEALLOCATE(ltmp)
   
 RETURN

END SUBROUTINE any2any
