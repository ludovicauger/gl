SUBROUTINE any2harm(infile,outfile)
 
 !
 ! Main subroutine for preparation of LBC for HARMONIE
 !
 ! Ulf Andrae, 2011, SMHI
 ! Jisk Attema, 2012, KNMI Identify fields by faname, not shortname, as fields from host model RACMO
 !                         have non-standard grib codes and shortnames set to 'unknown'

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key,levels
 USE grib_api_list,    ONLY : glist,lgribprint,lgribinfo,               &
                              clear_grib_api_head,init_grib_api_key,    &
                              soft_check_key_name,                      &
                              soft_check_key,print_grib_api_key
 USE glspectral,       ONLY : truncx,do_spectral
 USE interpol,         ONLY : setup_interpol,setup_weights,interpolate, &
                              int_print,clear_interpol,demand_inside,   &
                              missing_data
 USE rotations,        ONLY : rotate_winds,clear_rotation
 USE namelist_control, ONLY : outgeo,readkey,order,climate_file,        &
                              ahalf,bhalf,afull,bfull,printlev,         &
                              max_atmkey,atmkey,mlevkey,outkey,         &
                              maxkey,latmkey_only,                      &
                              lswiconv,lskip_surface,ldemand_inside,    &
                              input_source,lpert,lpert_fail,            &
                              nplev,plev,lfind_plev, &
                              bdmember,ext_bd_oro,ext_bd_oro_file,      &
                              lmap2lima
 USE grib_api, ONLY : grib_index_release, grib_close_file
 USE konstants, ONLY : lima_storage

 IMPLICIT NONE

 ! Input

 CHARACTER(LEN=*), INTENT(IN   ) :: infile
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile

 ! Local

 INTEGER(KIND=jpim) :: i,j,jj,             &
            gid,faunit,iret,               &
            nreadkey,nsurfkey,             &
            knrec,hnrec,                   &
            npar_surf,                     &
            npar_surf_clim,                &
            npar_mlev,                     &
            order_sfc,pid,oid,uid,         &
            ii_ps,ii_oro

 REAL(KIND=jprb)   :: wx,wy

 REAL(KIND=jprb), ALLOCATABLE :: &
     uout(:,:),     &
     vout(:,:),     &
   allfld(:,:,:),   &
  fullfld(:,:),     &
  climoro(:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:)

 LOGICAL :: read_external_surface = .FALSE.,                     &
                            lwrap = .FALSE.,                     &
                           lfound = .FALSE.,                     &
            geo_diff,rot_diff,spec_diff

 TYPE (grib_api_key) :: surfkey,climkey,rkey
 TYPE (geometry) :: ingeo,climgeo,filegeo,intpgeo
 TYPE (levels)   :: inlev

 ! ----------------------------------------------------------------
 int_print = 0

 CALL init_grib_api_key(rkey)

 WRITE(6,*)
 SELECT CASE(TRIM(input_source))
  CASE('parp')
    WRITE(6,*)'This is the ARPEGE GRIB to HARMONIE converter'
  CASE('ifs')
    WRITE(6,*)'This is the ECMWF to HARMONIE converter'
  CASE('hir')
    WRITE(6,*)'This is the HIRLAM to HARMONIE converter'
  CASE('racmo')
    WRITE(6,*)'This is the RACMO to HARMONIE converter'
  CASE DEFAULT
    WRITE(6,*)'No such converter implemented:',input_source
    CALL abort
 END SELECT
 WRITE(6,*)

 !
 ! Open and close the climate file to get the output geometry
 ! and determine if extension zone exists
 !
 faunit = 23
 CALL init_grib_api_key(climkey)
 CALL glopenfa(faunit,climate_file,climgeo,climkey,knrec,hnrec)
 climgeo%nlev = -1
 truncx = climgeo%truncx
 do_spectral = .TRUE.

 IF (printlev > 0 ) THEN
    WRITE(6,*)'Climate geometry:'
    CALL print_geo(climgeo)
 ENDIF

 !
 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.
 gid = -1 

 CALL gropen(gid,infile)

 ! Copy geometric information
 ingeo   = glist(gid)%geo

 ! Use pressure level size if requested
 IF (lfind_plev) CALL find_plev(gid)
 IF ( nplev > 0 ) ingeo%nlev = nplev

 filegeo = glist(gid)%geo

 IF ( ingeo%gridtype == 'regular_ll' ) THEN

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

      WRITE(6,*)'This is a wrap around field'
      WRITE(6,*)'Old geometry'
      CALL print_geo(ingeo)

      !
      ! Add one column at each end 
      !

      lwrap      = .TRUE.
      i = 4
      ingeo%nlon = ingeo%nlon + i
      ingeo%east = ingeo%east + (i/2)*ingeo%dlon
      ingeo%west = ingeo%west - (i/2)*ingeo%dlon

      !
      ! Make sure ingeo%west < ingeo%east
      !

      IF ( ingeo%west > ingeo%east ) THEN
        ingeo%west = ingeo%west - 360._jprb
        ingeo%east = ingeo%east - 360._jprb
      ENDIF

      WRITE(6,*)'New geometry'
      CALL print_geo(ingeo)
      WRITE(6,*)

    ENDIF

 ENDIF
 
 !
 ! Setup output geometry and namelist
 !

 ALLOCATE(inlev%af(ingeo%nlev),inlev%bf(ingeo%nlev))

 IF ( nplev > 0 ) THEN
    inlev%af(:) = FLOAT(plev(1:nplev))*100._jprb
    inlev%bf(:) = 0.0_jprb
 ELSEIF (ASSOCIATED(glist(gid)%afull)) THEN
    inlev%af = glist(gid)%afull
    inlev%bf = glist(gid)%bfull
 ELSE
    WRITE(6,*)'No vertical levels found'
    CALL abort
 ENDIF

 IF ( lpert ) THEN
   CALL prep_pert(gid,pid)
   ! Fail if something is wrong in the perturbations
   IF ( .NOT. lpert ) THEN
    IF ( lpert_fail ) CALL abort
    WRITE(6,*)'WARNING:Perturbations switched off!'
   ENDIF
 ENDIF

 IF ( ext_bd_oro ) THEN
  ! Open file with bd orography
  oid = -1
  CALL gropen(oid,ext_bd_oro_file)
  WRITE(6,*)'Read orography from:',TRIM(ext_bd_oro_file)
  CALL same_geo(glist(oid)%geo,glist(gid)%geo, &
                1.e-6_jprb,geo_diff,rot_diff,spec_diff)
  IF ( geo_diff ) THEN
     WRITE(6,*)'Main input file and oro file is different'
     CALL print_geo(glist(gid)%geo)
     CALL print_geo(glist(oid)%geo)
     CALL abort
  ENDIF
  CALL print_geo(glist(oid)%geo)
 ENDIF


 CALL setup_harm_intp(      &
       gid,oid,             &
       nreadkey,            &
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
 ! Do not interpolate the extension zone
 !
 intpgeo      = outgeo
 intpgeo%nlon = outgeo%nlon - outgeo%nlon_e
 intpgeo%nlat = outgeo%nlat - outgeo%nlat_e

 !
 ! Allocate and initialize fields
 !

 ALLOCATE( allfld(intpgeo%nlon,intpgeo%nlat,nreadkey),   &
          climoro(intpgeo%nlon,intpgeo%nlat),            &
          fullfld(ingeo%nlon, ingeo%nlat))

  allfld = 0._jprb
 fullfld = 0._jprb

 !
 ! Get the harmonie climate data
 !

 nsurfkey = npar_surf_clim + npar_surf
 CALL get_harmonie_climate(       &
       nsurfkey,                  &
       nreadkey,maxkey,readkey,   &
       intpgeo%nlon,intpgeo%nlat, &
       outgeo%nlon_e,             &
       outgeo%nlat_e,             &
       allfld,climoro,            &
       climate_file,              &
       read_external_surface,     &
       printlev)

 WRITE(6,*)'DONE reading climate'

 !
 ! Transform input variables to ALADIN ISBA 2L
 !

 IF ( read_external_surface .AND. .NOT. lskip_surface ) THEN

  order_sfc = min(order,1)   ! at most bilinear for surface fields

  SELECT CASE(input_source)

   CASE('ifs','racmo')
    CALL  intp_ecmwf_surface(gid,oid, &
       nreadkey,maxkey,order_sfc,     &
       npar_surf,npar_surf_clim,      &
       lwrap,lswiconv,                &
       filegeo,ingeo,intpgeo,         &
       climoro,readkey,allfld)

   CASE('hir')

    CALL intp_hl_surface(             &
      gid,nreadkey,maxkey,order_sfc,  &
      ingeo,intpgeo,                  &
      climoro,readkey,allfld)

   CASE DEFAULT
     WRITE(6,*)'No treatment of data from:',TRIM(input_source)
     CALL abort
   
  END SELECT

 ENDIF

 !
 ! Setup the interpolation weights again
 !

 ALLOCATE(ltmp(ingeo%nlon,ingeo%nlat))
 ltmp = .TRUE.
 CALL clear_interpol
 demand_inside = ldemand_inside
 CALL setup_interpol(ingeo,intpgeo)
 WRITE(6,*)'Interpolation order is',order
 CALL setup_weights(order,intpgeo,ingeo,ltmp)

 !
 ! Read the rest of the fields 
 !

 CALL init_grib_api_key(surfkey)
 surfkey%faname = 'SURFPRESSION'
 CALL soft_check_key_name(surfkey,readkey,nreadkey)
 ii_ps = surfkey%pos

 surfkey%faname = 'SPECSURFGEOPOTEN'
 CALL soft_check_key_name(surfkey,readkey,nreadkey)
 ii_oro = surfkey%pos

 !
 ! Loop over all fields in the infile 
 ! read and interpolate them
 !

 DO j=ii_ps,nreadkey

    ! Skip non existing levels
    IF ((readkey(j)%levtype == 'hybrid' .AND.        &
         readkey(j)%level > ingeo%nlev )   .OR.      &
        (readkey(j)%levtype == 'isobaricInhPa' .AND. &
         readkey(j)%level > nplev ) ) CYCLE

    IF ( latmkey_only .AND.                 &
         ( readkey(j)%shortname == 'u' .OR. &
           readkey(j)%shortname == 'v' ) ) CYCLE

    rkey = readkey(j)
    IF ( nplev > 0 .AND. rkey%levtype == 'isobaricInhPa' ) &
    rkey%level = plev(rkey%level )

    IF ( j==ii_oro .AND. ext_bd_oro ) THEN
     uid = oid
    ELSE
     rkey%member = bdmember
     uid = gid
    ENDIF

    CALL gread(uid,filegeo%nlon,filegeo%nlat,rkey, &
               fullfld(1:filegeo%nlon,1:filegeo%nlat))

    lfound = ( rkey%pos /= -1 .AND. rkey%pos /= -99 )

    IF ( .NOT. lfound ) THEN
      IF ( .NOT. rkey%loptional ) THEN
        CALL print_grib_api_key('Missing:',rkey)
        CALL abort
      ELSE
        allfld(:,:,j) = missing_data
      ENDIF
    ENDIF

    IF ( lpert ) THEN

     surfkey = readkey(j)
     surfkey%tri     = -1
     surfkey%pdtn    = -1
     surfkey%date    = -1
     surfkey%time    = -1
     surfkey%endstep = -1
     surfkey%member  = -1

     CALL soft_check_key(surfkey,glist(pid)%key,glist(pid)%nkey)
     IF ( surfkey%pos /= -1 ) THEN

       IF (printlev > 0) &
       CALL print_grib_api_key('Perturb:',readkey(j))

       IF (printlev > 1) THEN
        WRITE(6,*)' Org field (min/ave/max):',&
        MINVAL(fullfld(1:filegeo%nlon,1:filegeo%nlat)),&
        SUM(fullfld(1:filegeo%nlon,1:filegeo%nlat))/ &
        FLOAT(filegeo%nlon*filegeo%nlat),&
        MAXVAL(fullfld(1:filegeo%nlon,1:filegeo%nlat))
        WRITE(6,*)'Pert field (min/ave/max):',&
        MINVAL(glist(pid)%fld(:,:,surfkey%pos)), &
        SUM(glist(pid)%fld(:,:,surfkey%pos))/ &
        FLOAT(SIZE(glist(pid)%fld(:,:,surfkey%pos))),&
        MAXVAL(glist(pid)%fld(:,:,surfkey%pos))
       ENDIF

       fullfld(1:filegeo%nlon,1:filegeo%nlat) = &
       fullfld(1:filegeo%nlon,1:filegeo%nlat) + &
       glist(pid)%fld(:,:,surfkey%pos)

     ENDIF
    ENDIF

    !
    ! Skip interpolation/staggering if the field is optional and not found
    !
    IF ( .NOT. lfound ) CYCLE 

    IF ( lwrap ) CALL wrap_field(filegeo,ingeo,1,1,fullfld)

    IF ( lmap2lima ) CALL map2lima(j,npar_mlev,ingeo,readkey(j),fullfld)

    !
    ! Destag wind components if needed
    !

    IF ( (TRIM(readkey(j)%faname(5:)) == 'WIND.U.PHYS'   .OR.   &
          TRIM(readkey(j)%faname(5:)) == 'WIND.V.PHYS')  .AND.  &
          TRIM(readkey(j)%levtype)    == 'hybrid'        .AND.  &
          .NOT. latmkey_only  )  THEN

          IF (printlev > 1 ) CALL print_grib_api_key('Restag:',readkey(j))
             
          CALL restag(fullfld,                  &
               ingeo%nlon,ingeo%nlat,           &
               ingeo%arakawa,outgeo%arakawa,    &
               readkey(j)%faname(5:))

    ENDIF

    !
    ! Do the horizontal interpolation
    !

    IF (printlev > 1 ) THEN
      CALL print_grib_api_key('Interpolate:',readkey(j))
      WRITE(6,*)' range before:',MINVAL(fullfld),' - ',MAXVAL(fullfld)
    ENDIF

    CALL interpolate(order,                      &
            ingeo%nlon,  ingeo%nlat,fullfld,     &
          intpgeo%nlon,intpgeo%nlat,allfld(:,:,j))
    IF (printlev > 1 ) &
    WRITE(6,*)' range after:',MINVAL(allfld(:,:,j)),' - ',MAXVAL(allfld(:,:,j))

 ENDDO

 CALL grib_close_file(glist(gid)%unit,iret)
 CALL grib_index_release(glist(gid)%idx)
 IF ( ext_bd_oro ) THEN
  CALL grib_close_file(glist(oid)%unit,iret)
  CALL grib_index_release(glist(oid)%idx)
 ENDIF

 DEALLOCATE(fullfld)
 IF ( lmap2lima .AND. ALLOCATED(lima_storage) ) DEALLOCATE(lima_storage)


 !
 ! Find corresponding u and v and rotate them 
 !

 IF ( .NOT. latmkey_only ) THEN

   ALLOCATE(uout(intpgeo%nlon,intpgeo%nlat), &
            vout(intpgeo%nlon,intpgeo%nlat))

   J_LOOP : DO j=1,nreadkey

    IF ( readkey(j)%faname(5:) == 'WIND.U.PHYS' .AND.    &
         readkey(j)%levtype    == 'hybrid'      .AND.    &
         readkey(j)%level      <= ingeo%nlev ) THEN

            DO jj=1,nreadkey

               IF ( readkey(jj)%faname(5:) == 'WIND.V.PHYS'      .AND.  &
                    readkey(jj)%levtype    == readkey(j)%levtype .AND.  &
                    readkey(jj)%level      == readkey(j)%level          ) THEN

                    CALL rotate_winds(ingeo,intpgeo,               &
                         allfld(:,:, j), &
                         allfld(:,:,jj), &
                         uout,vout)

                    allfld(:,:, j) = uout
                    allfld(:,:,jj) = vout

                    IF (printlev > 1) THEN
                     CALL print_grib_api_key('Rotate:',readkey( j))
                     CALL print_grib_api_key('Rotate:',readkey(jj))
                    ENDIF

                    CYCLE J_LOOP

               ENDIF

            ENDDO

            CALL print_grib_api_key('Missing v:',readkey(j))
            CALL abort

    ENDIF

   ENDDO J_LOOP

   DEALLOCATE(uout,vout)

 ENDIF

 !
 ! Make sure we don't waste time on vertical interpolation
 ! on atmospheric fields we haven't found
 ! Check level 1 and assume the same for the other levels
 !


 DO jj=5,npar_mlev

   surfkey%tri       = -1
   surfkey%pdtn      = -1
   surfkey%date    = -1
   surfkey%time    = -1
   surfkey%endstep   = -1
   surfkey%member    = bdmember
   surfkey%faname    = mlevkey(jj)%faname   
   surfkey%shortname = mlevkey(jj)%shortname
   surfkey%pid       = mlevkey(jj)%pid
   surfkey%level     = ingeo%nlev
   IF ( nplev > 0 ) THEN
     surfkey%levtype   = 'isobaricInhPa'
   ELSE
     surfkey%levtype   = 'hybrid'
   ENDIF

   IF (printlev > 1 ) THEN
           CALL print_grib_api_key('Seeking:',surfkey)
   ENDIF
   CALL soft_check_key(surfkey,glist(gid)%key,glist(gid)%nkey)

   IF ( surfkey%pos /= -1 ) CYCLE
   mlevkey(jj)%intpm = -1

 ENDDO

 !        
 ! Vertical interpolation
 !

 WRITE(6,*)'Call the vertical interpolation'

 CALL vinterp(npar_mlev,nreadkey,ingeo%nlev,readkey,      &
              intpgeo,allfld,                             &
              afull(1:intpgeo%nlev),bfull(1:intpgeo%nlev), &
              inlev%af,inlev%bf,                          &
              climoro)

 DEALLOCATE(inlev%af,inlev%bf,climoro,ltmp)

 WRITE(6,*)'Done the vertical interpolation'

 !
 ! Force q, and other mlev scalars to > 0.
 !

 DO j=1,nreadkey

    IF  ( readkey(j)%levtype /= 'hybrid' ) CYCLE
    IF  ( readkey(j)%level > outgeo%nlev ) CYCLE
    IF  ( .NOT. readkey(j)%lwrite ) CYCLE

    DO i=1,max_atmkey

       IF ( readkey(j)%faname(5:) == TRIM(atmkey(i)%faname) ) THEN 
          IF (printlev > 1 ) THEN
            WRITE(6,*)'Modified:',readkey(j)%faname
            WRITE(6,*)' minval:',MINVAL(allfld(:,:,j))
          ENDIF
          allfld(:,:,j)  = MAX(0.0_jprb,allfld(:,:,j))
          IF (printlev > 1 ) THEN
            WRITE(6,*)' range:',MINVAL(allfld(:,:,j)),' - ', &
                                MAXVAL(allfld(:,:,j))
          ENDIF
       ENDIF

    ENDDO

    IF ( readkey(j)%faname(5:) == 'HUMI.SPECIFI' ) THEN
       allfld(:,:,j)  = MAX(0.0_jprb,allfld(:,:,j))
       IF (printlev > 1 ) WRITE(6,*)'Modified:',readkey(j)%faname
    ENDIF

 ENDDO

 !        
 ! Output
 ! First set the vertical levels, 
 ! biperiodization is done in output_2_fa.
 !

 IF (LEN(TRIM(outfile)) == 0 ) outfile = TRIM(infile)//'.ald'

 IF (ASSOCIATED(glist(gid)%ahalf)) DEALLOCATE(glist(gid)%ahalf,glist(gid)%bhalf)
 IF (ASSOCIATED(glist(gid)%afull)) DEALLOCATE(glist(gid)%afull,glist(gid)%bfull)

 ALLOCATE(glist(gid)%ahalf(outgeo%nlev+1),glist(gid)%bhalf(outgeo%nlev+1))

 glist(gid)%ahalf = ahalf(1:outgeo%nlev+1)
 glist(gid)%bhalf = bhalf(1:outgeo%nlev+1)

 CALL  output_2_fa(outkey,        &
                   nreadkey,      &
                   outfile,       &
                   .TRUE.,        &
                   allfld,        &
                   intpgeo%nlon,  &
                   intpgeo%nlat,gid)

 !
 ! Clear memory
 !

 CALL clear_grib_api_head(glist(gid))
 IF ( lpert ) CALL clear_grib_api_head(glist(pid))
 CALL clear_famemory

 RETURN


END SUBROUTINE any2harm
