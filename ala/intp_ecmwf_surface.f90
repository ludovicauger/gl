SUBROUTINE intp_ecmwf_surface(gid,oid,                     &
                              nreadkey,maxkey,order,       &
                              npar_surf,npar_surf_clim,    &
                              lwrap,lswiconv,              &
                              filegeo,ingeo,intpgeo,       &
                              hgt,readkey,allfld)

 !
 ! Interpolate and translate ECMWF TESSEL/HTESSEL surface scheme to 
 ! ALADIN 2L ISBA
 !
 ! Ulf Andrae, SMHI, 2010
 ! Jisk Attema, KNMI, 2012  Add RACMO as host model; identify fields by faname
 !                          because shortnames dont work for RACMO grib codes
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE konstants,        ONLY : gconv,rd1,eps,pi
 USE interpol,         ONLY : setup_interpol,setup_weights,interpolate, &
                              clear_interpol,missing_data,              &
                              lon_ind,lat_ind
 USE grib_api_list,    ONLY : glist,soft_check_key,soft_check_key_name, &
                              print_grib_api_key,init_grib_api_key
 USE namelist_control, ONLY : rmisval,input_source,loldtessel,printlev, &
                              bdmember,ext_bd_oro

 IMPLICIT NONE

 ! Parameters
 REAL(KIND=jprb), PARAMETER :: hgt_lim = 200._jprb  ! Maximum height difference for SST search in (gpm)
 REAL(KIND=jprb), PARAMETER :: t1 = 274.16_jprb, &
                               t2 = 270.16_jprb     ! T between which there is a mixture of ice and water

 LOGICAL,         PARAMETER :: fill_all = .TRUE.


 ! Input

 INTEGER(KIND=jpim),      INTENT(IN   ) :: gid,oid,nreadkey,order,maxkey,     &
                                           npar_surf,npar_surf_clim
 LOGICAL,                 INTENT(IN   ) :: lwrap,lswiconv
 TYPE(geometry) ,         INTENT(IN   ) :: filegeo,ingeo,intpgeo
 TYPE(grib_api_key),      INTENT(INOUT) :: readkey(maxkey)
 REAL(KIND=jprb),         INTENT(IN   ) :: hgt(intpgeo%nlon,intpgeo%nlat)
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: allfld(intpgeo%nlon,intpgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: i,j,lsm_pos,lst_pos,clay_pos,st_pos,sm_pos,ice_pos,uid

 REAL(KIND=jprb), ALLOCATABLE ::        &
                       oldfld(:,:),     &
                      fullfld(:,:),     &
                        inswi(:,:),     &
                       outswi(:,:),     &
                          lsm(:,:),     &
                          lst(:,:),     &
                          slt(:,:),     &
                          sst(:,:)

 LOGICAL :: still_fill,lsm_available,sst_is_not_lsm,sst_found

 LOGICAL, ALLOCATABLE :: llsm(:,:),     &
                       outlsm(:,:),     &
                        mask1(:,:),     &
                        mask2(:,:)

 TYPE(grib_api_key) :: key,climkey

 !----------------------------------------------------------------------
 WRITE(6,*)
 WRITE(6,*)'Translate and interpolate ECMWF surface data'
 WRITE(6,*)

 ! ALlocate
 ALLOCATE(fullfld(ingeo%nlon,ingeo%nlat),     &
              lsm(ingeo%nlon,ingeo%nlat),     &
             llsm(ingeo%nlon,ingeo%nlat),     &
              slt(ingeo%nlon,ingeo%nlat),     &
              lst(intpgeo%nlon,intpgeo%nlat), &
              sst(intpgeo%nlon,intpgeo%nlat), &
           oldfld(intpgeo%nlon,intpgeo%nlat), &
           outlsm(intpgeo%nlon,intpgeo%nlat), &
            mask1(intpgeo%nlon,intpgeo%nlat), &
            mask2(intpgeo%nlon,intpgeo%nlat))


 lst_pos = -1 

 key = readkey(1)

 !
 ! Find ALADIN lsm and clay
 !

 key%faname='SURFIND.TERREMER'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) THEN
   WRITE(6,*)'Could not find lsm'
   CALL abort
 ENDIF
 lsm_pos = key%pos

 ! Translate lsm to logical mask
 outlsm = ( allfld(1:intpgeo%nlon,1:intpgeo%nlat,lsm_pos) > 0.5_jprb ) 

 uid = gid
 IF (lswiconv) THEN

   ! Read fraction of clay for SWI conversion

   key%faname = 'SURFPROP.ARGILE'
   CALL soft_check_key_name(key, readkey(1:nreadkey), nreadkey)
   IF (key%pos == -1 ) THEN
     WRITE(6,*)'Could not find clay'
     CALL abort
   ENDIF
   clay_pos = key%pos

   IF ( .NOT. loldtessel ) THEN

     CALL init_grib_api_key(key)

     !
     ! Read the TESSEL Soil Texture Type field
     !
     IF ( printlev > 0 )WRITE(6,*)'Reading soil type'

     SELECT CASE(input_source)
       CASE('ifs')
         key%faname     = '#'
         key%shortname  = 'slt'
         key%level      = 0
         key%levtype    = 'surface'
         key%tri        = 1
         key%endstep    = -1
         key%member     = bdmember
       CASE('racmo')
         key%faname     = '#'
         key%shortname  = 'unknown'
         key%pid        = 95
         key%level      = 0
         key%levtype    = 'heightAboveGround'
     END SELECT

     CALL soft_check_key(key,glist(uid)%key,glist(uid)%nkey)
     IF (key%pos == -1 ) THEN
       key%tri = MERGE(0, 1, key%tri == 0) 
       CALL soft_check_key(key,glist(uid)%key,glist(uid)%nkey)
     ENDIF
     IF (key%pos == -1 .AND. ext_bd_oro ) THEN
       uid=oid
       CALL soft_check_key(key,glist(uid)%key,glist(uid)%nkey)
       IF (key%pos == -1 ) THEN
         key%tri = MERGE(0, 1, key%tri == 0) 
         CALL soft_check_key(key,glist(uid)%key,glist(uid)%nkey)
       ENDIF
     ENDIF
     IF ( key%pos == -1 ) THEN
       write(6,*)'Soil Texture Type field not found: Soil Moisture conversion ', &
     &           'via Soil Wetness Index from HTESSEL cannot proceed.'
       write(6,*)'ERA-Interim, ERA-40, operational ECMWF before July 2007, ',    &
     &           'and RACMO boundaries made before 2012 use the old TESSEL scheme.'
       write(6,*)'In that case, add " LOLDTESSEL=.TRUE." to the naminterp namelist.'
       write(6,*)'Or add " LSWICONV=.FALSE." to the naminterp namelist ',      &
     &           'and run with incorrect soil moisture.'
    
      CALL abort

     ENDIF
     CALL gread(uid,filegeo%nlon,filegeo%nlat,key, &
                slt(1:filegeo%nlon,1:filegeo%nlat))

    
     IF ( lwrap ) CALL wrap_field(filegeo,ingeo,1,1,slt)

   ELSE
     IF (printlev > 0) WRITE(6,*) 'Using LOLDTESSEL=.TRUE., skipping soil type'
   ENDIF

ENDIF  

 !
 ! Read the ECMWF SST field and use it as LSM
 ! Since LSM and SST from MARS are not consistent
 ! This only works if it is of MARS type an !
 ! 

 sst_is_not_lsm = .FALSE.
 sst_found      = .FALSE.
 SELECT CASE(input_source)
  CASE('ifs')
    key%faname    = '#'
    key%shortname = 'sst'
    key%level     = 0
    key%tri       = 1
    key%levtype   = 'surface'
    key%endstep   = -1
  CASE('racmo')
    key%faname    = '#'
    key%shortname = 'unknown'
    key%pid       = 11
    key%level     = 0
    key%levtype   = 'meanSea'
 END SELECT

 CALL soft_check_key(key,glist(uid)%key,glist(uid)%nkey)
 IF (key%pos == -1 ) THEN
   key%tri = 0
   CALL soft_check_key(key,glist(uid)%key,glist(uid)%nkey)
 ENDIF

 
 IF (key%pos /= -1 ) THEN
 
   CALL gread(uid,filegeo%nlon,filegeo%nlat,key, &
             lsm(1:filegeo%nlon,1:filegeo%nlat))

    ! We have found the field
    sst_found = .TRUE.
    IF ( lwrap ) CALL wrap_field(filegeo,ingeo,1,1,lsm)

    ! Store the data and use it for the sst interpolation
    fullfld = lsm

    SELECT CASE(input_source)

      CASE('ifs')

        ! Setup interpolation to get locations in input grid
        CALL clear_interpol
        CALL setup_interpol(ingeo,intpgeo)
        llsm = .TRUE.
        CALL setup_weights(order,intpgeo,ingeo,llsm)

        ! Check if it really has missing values

        sst_is_not_lsm = .TRUE.
        DO j=1,intpgeo%nlat
          DO i=1,intpgeo%nlon
            IF (ABS(lsm(NINT(lon_ind(i,j)),NINT(lat_ind(i,j)))-rmisval) < eps ) THEN
               sst_is_not_lsm = .FALSE.
            ENDIF
          ENDDO
        ENDDO

        IF ( sst_is_not_lsm ) THEN

          ! Might of course be domain without land points, but who has such a domain?
          WRITE(6,*)
          WRITE(6,*)'Warning: SST field cannot be used as LSM'
          WRITE(6,*)

        ELSE

          ! This is SST from an analysis, lets translate it
          ! to 1.0 for land and 0.0 for sea
          WHERE(lsm > 1.0_jprb ) 
            lsm = 0.0_jprb
          ELSEWHERE
            lsm = 1.0_jprb
          ENDWHERE

          lsm_available = .TRUE.
      
          WRITE(6,*)'LSM calculated from IFS sst'

        ENDIF

      CASE ('racmo')

        ! RACMO has a consistent and valid LSM, dont try to guess it from SST (moreover, that wont work for RACMO
        ! because the sst in not set to 'missing' for all land points)
        sst_is_not_lsm = .TRUE.

    END SELECT

 ELSE
    ! SST is not found 
    sst_is_not_lsm = .TRUE.
    sst_found = .FALSE.
 ENDIF


 IF ( sst_is_not_lsm ) THEN

    ! Try to read the real LSM
    SELECT CASE(input_source)
     CASE ('ifs')
       key%faname    = '#'
       key%shortname = 'lsm'
       key%level     = 0
       key%tri       = 1
       key%levtype   = 'surface'
       key%endstep   = -1
     CASE ('racmo')
       key%faname    = '#'
       key%shortname = 'lsm'
       key%pid       = 81
       key%level     = 0
       key%levtype   = 'heightAboveGround'
    END SELECT

    CALL soft_check_key(key,glist(uid)%key,glist(uid)%nkey)
    IF (key%pos == -1 ) THEN
      key%tri = 0
      CALL soft_check_key(key,glist(uid)%key,glist(uid)%nkey)
    ENDIF
    CALL gread(uid,filegeo%nlon,filegeo%nlat,key, &
               lsm(1:filegeo%nlon,1:filegeo%nlat))

   IF (key%pos == -1 ) THEN
      lsm_available = .FALSE.
   ELSE
      WRITE(6,*)'Use LSM as lsm...'
      lsm_available = .TRUE.
      IF ( lwrap ) CALL wrap_field(filegeo,ingeo,1,1,lsm)
   ENDIF

 ENDIF

 ! Make sure we only use the lsm if the input grid and the output grid
 ! agrees if this is any land or not.
 ! Clarify: if lsm is fully land, or lsm if fully sea, the output grid should be, too.

 lsm_available = ( lsm_available .AND. .NOT.                               &
                   ( ( ALL(lsm >  0.5_jprb) .AND. ANY(.NOT.outlsm) ) .OR.  &
                     ( ALL(lsm <= 0.5_jprb) .AND. ANY(     outlsm) ) )  )

 ! Setup first set of interpolation weights for SST
 IF ( lsm_available ) THEN
   llsm = ( lsm <= 0.5_jprb )
 ELSE
   ! No lsm is used
   llsm = .TRUE.
 ENDIF

 CALL clear_interpol
 CALL setup_interpol(ingeo,intpgeo)
 CALL setup_weights(order,intpgeo,ingeo,llsm)

 IF ( lsm_available ) THEN

   IF ( .NOT. sst_found ) THEN
      WRITE(6,*)'SST not found'
      CALL abort
   ENDIF

 !
 ! Interpolate SST to sea points
 !

 sst = missing_data
 CALL interpolate(order,                     &
          ingeo%nlon, ingeo%nlat,fullfld,    &
       intpgeo%nlon,intpgeo%nlat,sst)

   !
   ! Remove missing sea surface temperature points
   !

   mask1 = .TRUE.
   mask2 = ( .NOT. outlsm )
   WHERE( ABS(sst-missing_data) < eps .AND. mask2 ) 
      mask1 = .FALSE.
   ENDWHERE

   CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,sst,  &
                     hgt(:,:),            &
                     .TRUE.,hgt_lim,.FALSE.,0)
 
   still_fill = ( .NOT. ALL(mask1) ) 

 ENDIF
   
 !
 ! Read the surface fields 
 ! Rescaling to fit ALADIN is done further down on the interpolated fields
 !
   
 DO j=npar_surf_clim+1,npar_surf_clim + npar_surf

   IF ( readkey(j)%shortname == '#' .AND.  &
        readkey(j)%level     == -1  .AND.  &
        readkey(j)%levtype   == '#' ) CYCLE

   CALL soft_check_key(readkey(j),glist(gid)%key,glist(gid)%nkey)
   IF (readkey(j)%pos < 0 ) THEN
     readkey(j)%tri = 0
     CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
   ENDIF
   CALL gread(gid,filegeo%nlon,filegeo%nlat,readkey(j),   &
              fullfld(1:filegeo%nlon,1:filegeo%nlat))

   IF ( readkey(j)%pos < 0 .AND. .NOT. &
        readkey(j)%loptional ) THEN
     CALL print_grib_api_key('Missing:',readkey(j))
     CALL abort
   ENDIF


   IF ( lwrap ) CALL wrap_field(filegeo,ingeo,1,1,fullfld)

   SELECT CASE(readkey(j)%faname)

    ! TODO
    ! CASE('PROFTEMPERATURE') : mix layer2 and layer3
    ! CASE('SURFTEMPERATURE') : mix skin   and layer1

    CASE('SURFTEMPERATURE')

       ! This is land surface temperature
       lst_pos = j

       IF ( .NOT. ALL (llsm .EQV. ( lsm > 0.5_jprb ) ) .AND. lsm_available ) THEN

          llsm = ( lsm > 0.5_jprb ) 

          WRITE(6,*)'Setup LST interpolation weights'
       
          ! This is land surface temperature
          CALL clear_interpol
          CALL setup_interpol(ingeo,intpgeo)
          CALL setup_weights(order,intpgeo,ingeo,llsm)

       ENDIF 

       ! This is land surface temperature
       lst = missing_data
       CALL interpolate(order,                         &
                ingeo%nlon, ingeo%nlat,fullfld,        &
               intpgeo%nlon,intpgeo%nlat,lst)

       IF ( lsm_available ) THEN

         !
         ! Remove missing land surface temperature points
         !

         mask1  = .TRUE.
         mask2 = outlsm
         WHERE( ABS(lst-missing_data) < eps .AND. mask2 ) 
            mask1 = .FALSE.
         ENDWHERE

         CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,lst,   &
                           hgt(:,:),.FALSE.,100._jprb,fill_all,0)
       ENDIF

    CASE('SURFRESERV.EAU','PROFRESERV.EAU')

       IF ( .NOT. ALL (llsm .EQV. ( lsm > 0.5_jprb ) ) .AND. lsm_available ) THEN

          llsm = ( lsm > 0.5_jprb ) 

          WRITE(6,*)'Setup land interpolation weights'
    
          ! This is land soil moisture
          CALL clear_interpol
          CALL setup_interpol(ingeo,intpgeo)
          CALL setup_weights(order,intpgeo,ingeo,llsm)

       ENDIF 

       IF (lswiconv) THEN

          !
          ! Soil water conversion
          !
          ! Allocate temporary arrays for Soil Wetness Index

          ALLOCATE(inswi(ingeo%nlon,ingeo%nlat),     &
                  outswi(intpgeo%nlon,intpgeo%nlat))

          ! Compute SWI from Soil Moisture
          IF (loldtessel) THEN
             CALL ecswi_tessel(fullfld(1:ingeo%nlon,1:ingeo%nlat),     &
                                 inswi(1:ingeo%nlon,1:ingeo%nlat),     &
                               ingeo%nlon, ingeo%nlat)
          ELSE
             CALL ecswi(fullfld(1:ingeo%nlon,1:ingeo%nlat),     &
                            slt(1:ingeo%nlon,1:ingeo%nlat),     &
                          inswi(1:ingeo%nlon,1:ingeo%nlat),     &
                        ingeo%nlon, ingeo%nlat)
          ENDIF

          !
          ! Interpolate to output grid, and fill missing data
          !

          outswi = missing_data
          CALL interpolate(order,                         &
                    ingeo%nlon,  ingeo%nlat,inswi,        &
                  intpgeo%nlon,intpgeo%nlat,outswi)


          IF ( lsm_available ) THEN

            !
            ! Remove missing land data
            !

            mask1 = .TRUE.
            mask2 = outlsm
            WHERE( ABS( outswi-missing_data) < eps .AND. mask2 ) 
               mask1 = .FALSE.
            ENDWHERE

            CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2, &
                              outswi(:,:),    &
                                 hgt(:,:),    &
                              .FALSE.,1._jprb,fill_all,0)

            ! Set swi for seapoints
            WHERE( .NOT. mask2 ) outswi = 1.0_jprb

          ENDIF

          !
          ! Compute water content from SWI
          !

          CALL aldswi(outswi,             &
                   allfld(:,:,clay_pos),  &
                   allfld(:,:,j),         &
                   intpgeo%nlon, intpgeo%nlat)

          !
          ! Deallocate temporary fields
          !


          DEALLOCATE(inswi, outswi)

      ELSE   ! .NOT. lswiconv

         !
         ! Perform straightforward interpolation of soil moisture
         !

         write(6,*)'Soil Moisture conversion via Soil Wetness Index turned off by user'

         allfld(:,:,j) = missing_data
         CALL interpolate(order,                      &
              ingeo%nlon, ingeo%nlat,fullfld,         &
              intpgeo%nlon,intpgeo%nlat,              &
              allfld(:,:,j))

         IF ( lsm_available ) THEN

           !
           ! Remove missing land data
           !

           mask1 = .TRUE.
           mask2 = outlsm
           WHERE( ABS( allfld(:,:,j)-missing_data) < eps .AND. mask2 ) 
              mask1 = .FALSE.
           ENDWHERE

           CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2, &
                             allfld(:,:,j),  &
                                hgt(:,:),    &
                             .FALSE.,1._jprb,fill_all,0)

         ENDIF

      ENDIF

    CASE DEFAULT

       ! Other variables are interpolated over land only
       ! Sea points are filled further down

       IF ( .NOT. ALL (llsm .EQV. ( lsm > 0.5_jprb ) ) .AND. lsm_available ) THEN

          llsm = ( lsm > 0.5_jprb ) 

          CALL clear_interpol
          CALL setup_interpol(ingeo,intpgeo)
          CALL setup_weights(order,intpgeo,ingeo,llsm)

       ENDIF 

       allfld(:,:,j) = missing_data
       CALL interpolate(order,                      &
            ingeo%nlon, ingeo%nlat,fullfld,         &
            intpgeo%nlon,intpgeo%nlat,              &
            allfld(:,:,j))

       IF ( lsm_available ) THEN

         !
         ! Remove missing land data
         !

         mask1 = .TRUE.
         mask2 = outlsm
         WHERE( ABS( allfld(:,:,j)-missing_data) < eps .AND. mask2 ) 
            mask1 = .FALSE.
         ENDWHERE

         CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2, &
                           allfld(:,:,j),  &
                              hgt(:,:),    &
                           .FALSE.,1._jprb,fill_all,0)

       ENDIF

   END SELECT 

 ENDDO


 IF ( lsm_available ) THEN

   !
   ! Mix the sst/lst fields
   !

   IF ( lst_pos == -1 ) THEN
     WRITE(6,*)'SST or LST not found in file'
     CALL abort
   ENDIF

   WHERE ( outlsm )
     allfld(:,:,lst_pos) = lst
   ELSEWHERE
     allfld(:,:,lst_pos) = sst
   ENDWHERE

   IF ( still_fill ) THEN

     !
     ! Lakes at high ground may still be without values
     ! Give them the same value as the nearest points
     ! What else can we do?
     !

     WRITE(6,*)'Fill remaining missing points with neighbouring temperatures'

     mask1  = .TRUE.
     WHERE( ABS( allfld(:,:,lst_pos)-missing_data) < eps )
       mask1 = .FALSE.
     ENDWHERE
     mask2 = mask1

     CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,       &
                       allfld(:,:,lst_pos),  &
                          hgt(:,:),          &
                       .FALSE.,1._jprb,fill_all,0)

     IF ( .NOT.ALL(mask1) ) WRITE(6,*)'Warning, still missing points'

   ENDIF ! still_fill

 ENDIF ! lsm_available
 
 ! ------------------------------------------
 ! ------- BEGINNING OF CONSTANT SETTINGS ---
 ! ------------------------------------------

 !
 !11 SURFRES.EVAPOTRA              240                Resistance to evapotranspiration
 !
 key%faname = 'SURFRES.EVAPOTRA'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 allfld(:,:,key%pos ) = 0.1_jprb

 ! ------------------------------------------
 ! ---------- END OF CONSTANT SETTINGS ------
 ! ------------------------------------------

 !
 ! Partition surface soil moisture and ice according to the formula
 ! from Viterbo, P., et al., "The representation of soil moisture
 ! freezing and its impact on the stable boundary layer",
 ! QJRMS, 125, 2401-2426.
 !

 key%faname = 'SURFRESERV.EAU'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 sm_pos = key%pos
 key%faname = 'SURFRESERV.GLACE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 ice_pos = key%pos
 key%faname = 'SURFTEMPERATURE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 st_pos = key%pos

 where     (allfld(:,:,st_pos) > t1)
    allfld(:,:,ice_pos) = 0.0_jprb    ! No ice
 elsewhere (allfld(:,:,st_pos) < t2)
    allfld(:,:,ice_pos) = allfld(:,:,sm_pos)
    allfld(:,:,sm_pos)  = 0.0_jprb    ! All ice
 elsewhere
    allfld(:,:,ice_pos) = allfld(:,:,sm_pos) * &
      0.5_jprb * (1._jprb - sin(pi*((allfld(:,:,st_pos) - (t1+t2)/2._jprb)/(t1-t2))))
    allfld(:,:,sm_pos)  = allfld(:,:,sm_pos) - allfld(:,:,ice_pos)
 endwhere

 ! Rescale from kg/m**2 to m**3/m**3 using the constant layer depth

 allfld(:,:,sm_pos)  = MAX(0.0_jprb,allfld(:,:,sm_pos)*rd1*gconv)
 allfld(:,:,ice_pos) = MAX(0.0_jprb,allfld(:,:,ice_pos)*rd1*gconv)

 !
 ! Next, for the deep soil layer
 !

 !
 ! First find the soil depth
 !
 climkey = key
 climkey%faname = 'SURFEPAIS.SOL'
 CALL soft_check_key_name(climkey,readkey(1:nreadkey),nreadkey)

 key%faname = 'PROFRESERV.EAU'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 sm_pos = key%pos
 key%faname = 'PROFRESERV.GLACE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 ice_pos = key%pos
 key%faname = 'PROFTEMPERATURE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 st_pos = key%pos

 where     (allfld(:,:,st_pos) > t1)
    allfld(:,:,ice_pos) = 0.0_jprb    ! No ice
 elsewhere (allfld(:,:,st_pos) < t2)
    allfld(:,:,ice_pos) = allfld(:,:,sm_pos)
    allfld(:,:,sm_pos)  = 0.0_jprb    ! All ice
 elsewhere
    allfld(:,:,ice_pos) = allfld(:,:,sm_pos) * &
      0.5_jprb * (1._jprb - sin(pi*((allfld(:,:,st_pos) - (t1+t2)/2._jprb)/(t1-t2))))
    allfld(:,:,sm_pos)  = allfld(:,:,sm_pos) - allfld(:,:,ice_pos)
 endwhere

 ! Rescale from kg/m**2 to m**3/m**3 using the climatological layer depth

 allfld(:,:,sm_pos)  = MAX(0.0_jprb,allfld(:,:,sm_pos)*allfld(:,:,climkey%pos)*gconv)
 allfld(:,:,ice_pos) = MAX(0.0_jprb,allfld(:,:,ice_pos)*allfld(:,:,climkey%pos)*gconv)

 !
 ! Set values over sea for the following
 !

 !
 ! Snow depth
 !
 key%faname = 'SURFRESERV.NEIGE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 WHERE ( .NOT. outlsm )
   allfld(:,:,key%pos) = 0.0_jprb
 ENDWHERE

 allfld(:,:,key%pos) =   &
 MAX(0._jprb,allfld(:,:,key%pos)*gconv)

 !
 ! Canopy water
 !
 key%faname = 'SURFRESERV.INTER'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 WHERE ( .NOT. outlsm )
   allfld(:,:,key%pos) = 0.0_jprb
 ENDWHERE

 allfld(:,:,key%pos)  = gconv *  &
 MAX(0._jprb,allfld(:,:,key%pos))

 !
 ! Deep temperature
 !
 key%faname = 'PROFTEMPERATURE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 WHERE ( .NOT. outlsm )
   allfld(:,:,key%pos) = &
   allfld(:,:,lst_pos) 
 ENDWHERE

 !
 ! Snow albedo
 !

 key%faname = 'SURFALBEDO NEIGE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 WHERE ( .NOT. outlsm )
   allfld(:,:,key%pos) = 0.85_jprb
 ENDWHERE

 !
 ! Snow density
 !

 key%faname = 'SURFDENSIT.NEIGE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 WHERE ( .NOT. outlsm )
   allfld(:,:,key%pos) = 100.0_JPRB
 ENDWHERE
 allfld(:,:,key%pos)  =   &
 MAX(0._jprb,allfld(:,:,key%pos))

 ! Clean memory
 DEALLOCATE(fullfld,lsm,llsm,slt,lst,sst,oldfld,outlsm,mask1,mask2)

 RETURN

END SUBROUTINE intp_ecmwf_surface
