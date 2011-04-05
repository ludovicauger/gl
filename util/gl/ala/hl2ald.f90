SUBROUTINE hl2ald(infile,outfile)
 
 !
 ! Main subroutine for preparation of LBC for ALADIN
 !
 ! Ulf Andrae, 2005, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,     ONLY : geometry,gribkey,levels
 USE griblist,  ONLY : glist,lgribprint,lgribinfo,maxkey,               &
                       clear_gribhead,                                  &
                       soft_check_key,check_geo,print_geo,print_gribkey,&
                       lmakemean,check_key,soft_check_key_name
 USE interpol,  ONLY : setup_interpol,setup_weights,interpolate,        &
                       int_print,clear_interpol
 USE rotations, ONLY : rotate_winds,clear_rotation
 USE namelist_control, ONLY : outgeo,readkey,order,climate_file,        &
                              ahalf,bhalf,afull,bfull,printlev,         &
                              lskip_surface,                            &
                              atmkey,mlevkey,outkey
 USE konstants, ONLY : rd1, gconv
 USE yhlcond,   ONLY : ht273,prbice,dttabl


 IMPLICIT NONE

 ! Input

 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile

 ! Local

 INTEGER(KIND=jpim) :: ii,j,jj,iret,       &
            lunit,faunit,                  &
            nreadkey,nsurfkey,             &
            knrec,ntyp,                    &
            npar_surf,                     &
            npar_surf_clim,                &
            npar_mlev,                     &
            tt_pos,cw_pos,ci_pos,tt_ind,   &
            ps_pos, clay_pos


 REAL(KIND=jprb),    ALLOCATABLE :: uout(:,:),vout(:,:),         &
                          allfld(:,:,:),                         &
                         fracfld(:,:,:),                         &
                         surffld(:,:,:),                         &
                         soilfld(:,:,:),                         &
                         inswifld(:,:),                          &
                         outswifld(:,:),                         &
                         fullfld(:,:),                           &
                         wfrsum(:,:),climoro(:,:)
 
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


 !
 ! Do not interpolate the extention zone
 !

 intpgeo      = outgeo
 intpgeo%nlon = outgeo%nlon - outgeo%nlon_e
 intpgeo%nlat = outgeo%nlat - outgeo%nlat_e


 ! Allocate and init fields
 ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,nreadkey),            & 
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

 !
 ! Transform HIRLAM surface variables to ALADIN ISBA 2L
 !

 IF ( read_external_surface .AND. .NOT. lskip_surface ) &
 CALL intp_hl_surface(                   &
      lunit,nreadkey,order,              &
      ingeo,intpgeo,outgeo,climoro,      &
      readkey(1:nreadkey),allfld)

 !
 ! Setup the interpolation weights without any
 ! land sea mask
 !

 ALLOCATE(ltmp(ingeo%nlon,ingeo%nlat))
 ltmp = .TRUE.
 CALL clear_interpol
 CALL setup_interpol(ingeo,intpgeo)
 CALL setup_weights(order,intpgeo,ingeo,ltmp)

 !
 ! Find surface pressure and read the rest of the fields 
 !

 surfkey%name = '#'
 surfkey%ppp = 001
 surfkey%lll = 000
 surfkey%ttt = 105
 CALL soft_check_key(surfkey,readkey(1:nreadkey),nreadkey)
 ps_pos = surfkey%pos

 !
 ! Loop over all fields in the infile 
 ! read and interpolate them
 !

 WRITE(6,*)
 WRITE(6,*)'Read and Interpolate'
 WRITE(6,*)

 DO j=ps_pos,nreadkey

    ! Skip non existing levels
    IF (readkey(j)%ttt == 109 .AND. readkey(j)%lll > ingeo%nlev ) CYCLE

    CALL gread(lunit,ingeo%nlon,ingeo%nlat,readkey(j),fullfld)

    IF ( (      readkey(j)%pos ==  -1   .OR.    & 
                readkey(j)%pos == -99 ) .AND.   &
          .NOT. readkey(j)%loptional          ) THEN
      CALL print_gribkey('Missing:',readkey(j))
      CALL abort
    ENDIF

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

 J_LOOP : DO j=1,nreadkey

    IF ( readkey(j)%ppp == 33          .AND.         &
         readkey(j)%ttt == 109         .AND.         &
         readkey(j)%lll <= ingeo%nlev ) THEN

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

 CALL vinterp(npar_mlev,nreadkey,ingeo%nlev,readkey,   &
              intpgeo,                                 &
              allfld(1:intpgeo%nlon,1:intpgeo%nlat,:), &
              inlev%af,inlev%bf,                       &
              climoro(1:intpgeo%nlon,1:intpgeo%nlat))

 DEALLOCATE(inlev%af,inlev%bf)

 WRITE(6,*)'Done the vertical interpolation'

 !
 ! Check if cloud ice was found on the file, 
 ! othervise estimate the amount
 !
 do_estimate_cloud_ice = .TRUE.
 DO j=ps_pos,nreadkey
    IF ( readkey(j)%ppp == 058 .AND. readkey(j)%pos /= -1 ) THEN
       do_estimate_cloud_ice = .FALSE.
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
          tt_ind = MAX(1_JPIM, 1 + INT((ht273 - allfld(ii,jj,tt_pos))/dttabl))
          tt_ind = MIN(tt_ind,1750_JPIM)
          allfld(ii,jj,ci_pos) = allfld(ii,jj,cw_pos) *        prbice(tt_ind)
          allfld(ii,jj,cw_pos) = allfld(ii,jj,cw_pos) * ( 1._jprb - prbice(tt_ind))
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

    CALL ETIBIHIE(outgeo%nlon,outgeo%nlat, &
         1,outgeo%nlon-outgeo%nlon_e,      &
         outgeo%nlat-outgeo%nlat_e,1,      &
         outgeo%nlon,allfld(:,:,j),        &
         .TRUE.,.TRUE.,0)

    IF (printlev > 1 ) CALL print_gribkey('Biper:',readkey(j))

 ENDDO

 IF ( .NOT. lskip_surface ) THEN
    ! Make sure snow density > 0. 
    surfkey%name = 'SURFDENSIT.NEIGE'
    CALL soft_check_key_name(surfkey,readkey,nreadkey)
    allfld(:,:,surfkey%pos) = MAX(0._jprb,allfld(:,:,surfkey%pos))
 ENDIF


 !        
 ! Output
 !

 IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.ald'

 IF (ASSOCIATED(glist%ahalf)) DEALLOCATE(glist%ahalf,glist%bhalf)
 IF (ASSOCIATED(glist%afull)) DEALLOCATE(glist%afull,glist%bfull)

 ALLOCATE(glist%ahalf(outgeo%nlev+1),glist%bhalf(outgeo%nlev+1))

 glist%ahalf = ahalf(1:outgeo%nlev+1)
 glist%bhalf = bhalf(1:outgeo%nlev+1)

 CALL  output_2_fa(outkey,        &
                   nreadkey,      &
                   outfile,       &
                   allfld(:,:,1:nreadkey))

 ! Clear memory
 DEALLOCATE(allfld,climoro,ltmp)

 RETURN

END SUBROUTINE hl2ald
