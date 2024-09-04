SUBROUTINE adjust_area(fid,newgeo,lwrap)

 !
 ! Adjust output area according to namelist choices
 !
 ! Ulf Andrae, SMHI, 2006
 !
 !
 
 ! Modules

 USE glkind,           ONLY : jprb,jpim
 USE typez,            ONLY : geometry
 USE namelist_control, ONLY : istart,istop,jstart,jstop,   &
                              lphys_area,input_format,     &
                              linterp_field,printlev,      &
                              ahalf,bhalf,ldemand_inside
 USE grib_api_list,    ONLY : glist
 USE rotations,        ONLY : regpol, reglambert2, rtmercator
 USE interpol,         ONLY : gp_lat,gp_lon,setup_interpol, &
                              setup_weights,lon_ind,lat_ind, &
                              clear_interpol,is_a_field,lat,lon

 IMPLICIT NONE

 INTEGER,        INTENT(IN   ) :: fid
 TYPE(geometry), INTENT(INOUT) :: newgeo
 LOGICAL,        INTENT(OUT  ) :: lwrap

 CHARACTER :: arakawa 
 REAL(KIND=jprb) :: wx,wy,west,south,rtmlat,rtmlon
 REAL(KIND=jprb) :: dlat,dlon,nlat,nlon
 LOGICAL         :: lcrop_scale = .FALSE.
 LOGICAL         :: ljust_scale = .FALSE.
 TYPE(geometry), POINTER :: ingeo
 
 INTEGER :: i,center,process
 TYPE(geometry) :: cropgeo

 !-----------------------------------------------

 ingeo => glist(fid)%geo

 !
 ! Adjust input geo
 !

 IF ( ingeo%gridtype == 'regular_ll' ) THEN

    !
    ! Check if this is an wrap around field
    !
    ! make it between [-180,180]
    !

    wx = ingeo%west - ingeo%dlon
    IF ( wx >  180._jprb ) wx = wx - 360._jprb
    IF ( wx < -180._jprb ) wx = wx + 360._jprb
    wy = ingeo%east
    IF ( wy >  180._jprb ) wy = wy - 360._jprb
    IF ( wy < -180._jprb ) wy = wy + 360._jprb

    IF ( ABS(wx-wy) < 1.e-3_jprb ) THEN

       !
       ! Add one column at each end 
       !

       WRITE(6,*)'This is a wrap around field'
       WRITE(6,*)'Old geometry'
       CALL print_geo(ingeo)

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
 ! Setup output geometry
 !

 ! Fill parameters not set
 IF ( newgeo%process == -1  ) newgeo%process = ingeo%process
 IF ( newgeo%center  == -1  ) newgeo%center  = ingeo%center 
 IF ( newgeo%nlev    == -1  ) newgeo%nlev    = ingeo%nlev 
 IF ( newgeo%arakawa == '#' ) newgeo%arakawa = ingeo%arakawa 
 
 IF ( newgeo%gridtype == '#' .OR.       &
      newgeo%gridtype == 'crop' ) THEN

    IF ( printlev > 0 ) WRITE(6,*)'Scaling booleans - ljust_scale:',ljust_scale,'lcrop_scale:',lcrop_scale
    !
    ! Rescale based on only dlat/lon provided
    !
    ! Check if everything is default apart from dlon/dlat
    IF ( newgeo%gridtype == '#'     .AND. &
        (newgeo%dlat /= 0._jprb     .OR.  &
         newgeo%dlon /= 0._jprb  )  .AND. &
         newgeo%south == 0._jprb    .AND. &
         newgeo%west  == 0._jprb    .AND. &
         newgeo%projlat == 0._jprb  .AND. &
         newgeo%projlat2 == 0._jprb  .AND. &
         newgeo%projlon  == 0._jprb  .AND. &
         newgeo%nlat  == 0._jpim     .AND. &
         newgeo%nlon  == 0._jpim         ) THEN
         IF ( printlev > 0 ) WRITE(6,*)'Checking for null geometry'
      IF ((newgeo%dlat  /= 0._jprb    .OR.  &
           newgeo%dlon  /= 0._jprb)   .AND. &
          (newgeo%dlat  /= ingeo%dlat .OR.  &
           newgeo%dlon  /= ingeo%dlon)      ) THEN
           IF ( printlev > 0 ) WRITE(6,*)'Got modified dlat/lon, scaling...'
           IF ( printlev > 1 ) WRITE(6,*)'Dlon,Dlat      :',newgeo%dlat,newgeo%dlon
           ! Check if dlat/lon factor is sensible - within 1%(?)
           dlat = newgeo%dlat / ingeo%dlat
           dlon = newgeo%dlon / ingeo%dlon
           IF ( printlev > 0 ) WRITE(6,*)'dlat/lon conversion factor:', dlat, dlon
           IF ( (dlat < 0.01_jprb .OR. dlat > 100.0_jprb ) .OR. &
                (dlon < 0.01_jprb .OR. dlon > 100.0_jprb ) ) THEN
                WRITE(6,*)'dlat/lon conversion factor out of range', dlat, dlon
                IF ( ingeo%gridtype == 'rotated_ll' ) THEN
                        WRITE(6,*)'dlat/dlon should be in degrees, not meters'
                ELSE
                        WRITE(6,*)'dlat/dlon should be in meters, not degrees'
                ENDIF
                IF ( printlev > 0 ) call print_geo(ingeo)
                CALL abort
        ENDIF
           ljust_scale = .TRUE.
      ENDIF
    ENDIF

    !
    ! Convert SW, nlat/lon to lcrop
    !
    IF (newgeo%gridtype == 'crop' .AND. &
       (newgeo%south /= 0._jprb   .AND. &
        newgeo%west  /= 0._jprb)  .OR.  &
       (newgeo%north /= 0._jprb   .AND. &
        newgeo%east  /= 0._jprb)  .OR.  &
        (newgeo%nlat  /= 0        .AND. &
        newgeo%nlon  /= 0      )        ) THEN

      IF ( printlev > 0 ) WRITE(6,*)'gridtype: ',newgeo%gridtype
      IF ( printlev > 0 ) WRITE(6,*)'Translating SW, NE, Nlat/Nlon to crop'
      IF ( printlev > 0 ) WRITE(6,*)'In:  '
      IF ( printlev > 0 ) WRITE(6,*)'South,West     :',newgeo%south,newgeo%west
      IF ( printlev > 0 ) WRITE(6,*)'North,East     :',newgeo%north,newgeo%east
      IF ( printlev > 0 ) WRITE(6,*)'Nlon,Nlat      :',newgeo%nlat,newgeo%nlon

      cropgeo%gridtype   = 'regular_ll'
      cropgeo%nlon       = 2
      cropgeo%nlat       = 2
      cropgeo%arakawa    = 'A'

      ALLOCATE(gp_lat(cropgeo%nlon),gp_lon(cropgeo%nlon))
      gp_lon(1) = newgeo%west
      gp_lat(1) = newgeo%south
      gp_lon(2) = newgeo%east
      gp_lat(2) = newgeo%north
      is_a_field = .FALSE.
    
      CALL setup_interpol(ingeo,cropgeo)

      istart = 1
      jstart = 1
      istop = ingeo%nlon - MAX(0_jpim,ingeo%nlon_e) 
      jstop = ingeo%nlat - MAX(0_jpim,ingeo%nlat_e) 
      IF     (newgeo%south /= 0._jprb  .AND. &
              newgeo%west  /= 0._jprb        ) THEN
       IF ( printlev > 0 ) WRITE(6,*)'Using SW corner anchor'
       istart=lon_ind(1,1)
       jstart=lat_ind(1,1)
       IF (newgeo%nlat  /= 0        .AND. &
           newgeo%nlon  /= 0              ) THEN
        IF ( printlev > 0 ) WRITE(6,*)'Using Nlat/Nlon'
        istop=istart + newgeo%nlon - 1 
        jstop=jstart + newgeo%nlat - 1 
       ENDIF

       IF    (newgeo%north /= 0._jprb  .AND. &
              newgeo%east  /= 0._jprb        ) THEN
        IF ( printlev > 0 ) WRITE(6,*)'Using NE corner'
        istop =lon_ind(2,1)
        jstop =lat_ind(2,1)
       ENDIF
      ELSEIF    (newgeo%north /= 0._jprb  .AND. &
                 newgeo%east  /= 0._jprb        ) THEN
        IF ( printlev > 0 ) WRITE(6,*)'Using NE corner anchor'
        istop =lon_ind(2,1)
        jstop =lat_ind(2,1)
       IF ( newgeo%nlon  /= 0        .AND. &
            newgeo%nlat  /= 0             ) THEN
        IF ( printlev > 0 ) WRITE(6,*)'Using Nlat/Nlon corner'
        istart=istop - newgeo%nlon + 1 
        jstart=jstop - newgeo%nlat + 1 
       ENDIF
      ELSE
       IF ( newgeo%nlon  /= 0        .AND. &
            newgeo%nlat  /= 0             ) THEN
        IF ( printlev > 0 ) WRITE(6,*)'Using Nlat/Nlon corner'
        istop = newgeo%nlon - 1 
        jstop = newgeo%nlat - 1 
       ENDIF
      ENDIF

      CALL clear_interpol

      ! Unset lphys_area as we deal with the extension zone here
      lphys_area = .FALSE.

      IF ( printlev > 0 ) WRITE(6,*)'Out: '
      IF ( printlev > 0 ) WRITE(6,*)'istart,jstart  :',istart,jstart
      IF ( printlev > 0 ) WRITE(6,*)' istop,jstop   :',istop,jstop

      ! Check if crop area is inside domain.
      ! Set ldemand_inside = .FALSE. to allow the crop to be trimmed to fit.
      IF ( istop  > (ingeo%nlon - MAX(0_jpim,ingeo%nlon_e)) .OR. &
           jstop  > (ingeo%nlat - MAX(0_jpim,ingeo%nlat_e)) .OR. &
           istop  < istart     .OR.  jstop  < jstart     .OR. &
           istop  < 0          .OR.  jstop  < 0          .OR. &
           istart < 1          .OR.  jstart < 1 ) THEN
        IF ( ldemand_inside ) THEN
          WRITE(6,*)'Your crop area is outside of the input domain'
          CALL print_geo(ingeo)
          CALL ABORT
        ENDIF
        IF ( istart < 1 ) THEN
          istart = 1
        ENDIF
        IF ( jstart < 1 ) THEN
          jstart = 1
        ENDIF
        IF ( istop  > (ingeo%nlon - MAX(0_jpim,ingeo%nlon_e))) istop = ingeo%nlon - MAX(0_jpim,ingeo%nlon_e) 
        IF ( jstop  > (ingeo%nlat - MAX(0_jpim,ingeo%nlat_e))) jstop = ingeo%nlat - MAX(0_jpim,ingeo%nlat_e) 

        IF ( printlev > 0 ) WRITE(6,*)'Trim crop area to fit domain '
        IF ( printlev > 0 ) WRITE(6,*)'istart,jstart  :',istart,jstart
        IF ( printlev > 0 ) WRITE(6,*)' istop,jstop   :',istop,jstop

        ! crop area must be valid now.
        IF ( istop < istart .OR. jstop < jstart ) THEN
          WRITE(6,*)'Your crop area is outside of the input domain'
          CALL print_geo(ingeo)
          CALL ABORT
        ENDIF
      ENDIF
      IF ((newgeo%dlat  /= 0._jprb    .OR.  &
           newgeo%dlon  /= 0._jprb)   .AND. &
          (newgeo%dlat  /= ingeo%dlat .OR.  &
           newgeo%dlon  /= ingeo%dlon)      ) THEN
          IF ( printlev > 0 ) WRITE(6,*)'Modifying newgeo'
          IF ( printlev > 0 ) call print_geo(newgeo)
          IF     (newgeo%south == 0._jprb  .AND. &
                   newgeo%west  == 0._jprb        ) THEN
                   IF    (newgeo%north /= 0._jprb  .AND. &
                          newgeo%east  /= 0._jprb        ) THEN
                          WRITE(6,*)'Cannot work with scaling and only NW corner'
                          call abort
                   ENDIF
          ENDIF
          IF (newgeo%dlat  == 0._jprb    ) THEN
              newgeo%dlat =  ingeo%dlat
          ENDIF
          IF (newgeo%dlon  == 0._jprb    ) THEN
              newgeo%dlon =  ingeo%dlon
          ENDIF
          IF ( printlev > 0 ) WRITE(6,*)'Got modified dlat/lon, scaling...'
          IF ( printlev > 0 ) WRITE(6,*)' in Dlat/lon   :', ingeo%dlat, ingeo%dlon
          IF ( printlev > 0 ) WRITE(6,*)'out Dlat/lon   :',newgeo%dlat,newgeo%dlon
              ! Scale nlat/lon
              newgeo%nlat = (jstop - jstart + 1) * (ingeo%dlat/newgeo%dlat)
              newgeo%nlon = (istop - istart + 1) * (ingeo%dlon/newgeo%dlon)
              istart = 0
              istop = 0
              jstart = 0
              jstop = 0
              lcrop_scale = .TRUE.
          IF ( printlev > 0 ) WRITE(6,*)'Modified  newgeo'
          IF ( printlev > 0 ) call print_geo(newgeo)
      ENDIF

    ENDIF
    IF ( printlev > 0 ) WRITE(6,*)'Scaling booleans - ljust_scale:',ljust_scale,'lcrop_scale:',lcrop_scale



    ! Copy geometry

    arakawa = newgeo%arakawa
    center  = newgeo%center
    process = newgeo%process
    IF ( lcrop_scale ) THEN
          dlat  = newgeo%dlat
          dlon  = newgeo%dlon
          nlat  = newgeo%nlat
          nlon  = newgeo%nlon
          south = newgeo%south
          west  = newgeo%west
    ELSEIF ( ljust_scale ) THEN
          dlat = newgeo%dlat
          dlon = newgeo%dlon
          nlat = ingeo%nlat * (ingeo%dlat/dlat)
          nlon = ingeo%nlon * (ingeo%dlon/dlon)
    ENDIF
    newgeo = ingeo
    IF ( lcrop_scale ) THEN
          newgeo%dlat  = dlat
          newgeo%nlat  = nlat
          newgeo%dlon  = dlon
          newgeo%nlon  = nlon
          newgeo%south = south
          newgeo%west  = west
    ELSEIF ( ljust_scale ) THEN
          newgeo%dlat  = dlat
          newgeo%nlat  = nlat
          newgeo%dlon  = dlon
          newgeo%nlon  = nlon
    ENDIF

    ! Restore some values
    newgeo%arakawa = arakawa
    newgeo%center  = center
    newgeo%process = process


    ! Check if a subarea is defined
    IF( lphys_area .AND. TRIM(input_format) == 'FA' ) THEN

       ! Remove extension zone from the output file
       istop = - newgeo%nlon_e 
       jstop = - newgeo%nlat_e 
       newgeo%nlon_e = 0
       newgeo%nlat_e = 0

    ENDIF

    IF ( ANY( (/istart,istop,jstart,jstop/) /= 0 ) ) THEN

       ! istop,jstop < 0 means points from right/upper boundary

       IF ( istop < 0 ) istop = newgeo%nlon + istop
       IF ( jstop < 0 ) jstop = newgeo%nlat + jstop

       IF ( istop /= 0 ) newgeo%nlon = istop
       IF ( jstop /= 0 ) newgeo%nlat = jstop

       ! Ajust domain size according to istart,jstart

       IF ( istart > 1 ) newgeo%nlon = newgeo%nlon - istart + 1
       IF ( jstart > 1 ) newgeo%nlat = newgeo%nlat - jstart + 1
       IF ( istart == 0 ) istart=1
       IF ( jstart == 0 ) jstart=1

    ENDIF

    !
    ! Adjust corner positions depending on 
    ! the choices
    !

    SELECT CASE(newgeo%gridtype)

    CASE('regular_ll')

       ! Adjust lower left corner
       IF ( istart > 1 .OR. jstart > 1 ) THEN
          newgeo%west  = newgeo%west  + newgeo%dlon * (istart - 1)
          newgeo%south = newgeo%south + newgeo%dlat * (jstart - 1)
       ENDIF

       ! Adjust upper right corner
       newgeo%east  = newgeo%west  + newgeo%dlon * (newgeo%nlon - 1)
       newgeo%north = newgeo%south + newgeo%dlat * (newgeo%nlat - 1)

    CASE('lambert')

    ! Adjust lower left corner

    IF ( istart > 1 .OR. jstart > 1 ) THEN

       CALL reglambert2(newgeo%west,newgeo%south, &
            wx,wy,                                &
            newgeo%projlon,                       &
            newgeo%projlat,                       &
            newgeo%projlat2,                      &
            1)

       wx = wx + newgeo%dlon*(istart-1)
       wy = wy + newgeo%dlat*(jstart-1)
     
       CALL reglambert2(newgeo%west,newgeo%south, &
            wx,wy,                                &
            newgeo%projlon,                       &
            newgeo%projlat,                       &
            newgeo%projlat2,                      &
            -1)

    ENDIF

    ! Adjust upper right corner

    CALL reglambert2(newgeo%west,newgeo%south, &
         wx,wy,                                &
         newgeo%projlon,                       &
         newgeo%projlat,                       &
         newgeo%projlat2,                      &
         1)
    
    wx = wx + (newgeo%nlon - 1 ) * newgeo%dlon
    wy = wy + (newgeo%nlat - 1 ) * newgeo%dlat

    CALL reglambert2(newgeo%east,newgeo%north, &
         wx,wy,                                &
         newgeo%projlon,                       &
         newgeo%projlat,                       &
         newgeo%projlat2,                      &
         -1)

    CASE('polar_stereographic')

       IF ( istart > 1 .OR. jstart > 1 ) THEN

          ! Adjust lower left corner

          wx = istart
          wy = jstart

          CALL regpol(.TRUE.,west,south,wx,wy,                 &
                      newgeo%dlon,newgeo%south,newgeo%west,    &
                      newgeo%projlat,newgeo%projlon)
   
          newgeo%west  = west
          newgeo%south = south
      
       ENDIF

       ! Adjust upper right corner

       wx = newgeo%nlon
       wy = newgeo%nlat

       CALL regpol(.TRUE.,newgeo%east,newgeo%north,         &
                   wx,wy,                                   &
                   newgeo%dlon,newgeo%south,newgeo%west,    &
                   newgeo%projlat,newgeo%projlon)

    CASE('rotated_ll')

       IF ( istart > 1 .OR. jstart > 1 ) THEN
          ! Adjust lower left corner
          newgeo%west  = newgeo%west  + newgeo%dlon * (istart - 1)
          newgeo%south = newgeo%south + newgeo%dlat * (jstart - 1)
       ENDIF

       ! Adjust upper right corner
       newgeo%east  = newgeo%west  + newgeo%dlon * (newgeo%nlon - 1)
       newgeo%north = newgeo%south + newgeo%dlat * (newgeo%nlat - 1)

     CASE('rotated_mercator','mercator')

      ! Adjust lower left corner
      IF ( newgeo%gridtype == 'rotated_mercator' ) THEN
        rtmlat = newgeo%latc
        rtmlon = newgeo%projlon
      ELSE
        rtmlat = 0.0_jprb
        rtmlon = 0.0_jprb
      ENDIF

      IF ( istart > 1 .OR. jstart > 1 ) THEN

        CALL rtmercator(newgeo%west,newgeo%south,       &
            wx,wy,                                      &
            newgeo%lonc,                                &
            rtmlat,                                     &
            rtmlon,                                     &
            1)

        wx = wx + newgeo%dlon*(istart-1)
        wy = wy + newgeo%dlat*(jstart-1)

        CALL rtmercator(newgeo%west,newgeo%south,       &
            wx,wy,                                      &
            newgeo%lonc,                                &
            rtmlat,                                     &
            rtmlon,                                     &
            -1)

      ENDIF

      ! Adjust upper right corner

      CALL rtmercator(newgeo%west,newgeo%south,  &
         wx,wy,                                  &
         newgeo%lonc,                            &
         rtmlat,                                 &
         rtmlon,                                 &
         1)

      wx = wx + (newgeo%nlon - 1 ) * newgeo%dlon
      wy = wy + (newgeo%nlat - 1 ) * newgeo%dlat
 
      CALL rtmercator(newgeo%east,newgeo%north,  &
         wx,wy,                                  &
         newgeo%lonc,                            &
         rtmlat,                                 &
         rtmlon,                                 &
         -1)

    CASE DEFAULT

       WRITE(6,*)' No such projection implemented in adjust_area ',newgeo%gridtype

    END SELECT

 ELSE

    IF ( ABS(newgeo%dlon) < 1.e-6_jprb ) newgeo%dlon    = ingeo%dlon 
    IF ( ABS(newgeo%dlat) < 1.e-6_jprb ) newgeo%dlat    = ingeo%dlat 

 ENDIF

 ! Store input ahal/bhalf in namelist ahalf/bhalf for output
 IF ( newgeo%nlev == ingeo%nlev    .AND. & 
      ASSOCIATED(glist(fid)%ahalf) .AND. &
      ALL( ahalf < 1.e-6_jprb )    .AND. &
      ALL( bhalf < 1.e-6_jprb )                  ) THEN

   ahalf(1:newgeo%nlev+1) = glist(fid)%ahalf
   bhalf(1:newgeo%nlev+1) = glist(fid)%bhalf
 ENDIF

 CALL check_geo(newgeo)

 IF (printlev > 0 ) THEN

    WRITE(6,*)'Input geometry:'

    CALL print_geo(ingeo)

    WRITE(6,*)'Output geometry:'

    IF ( linterp_field ) THEN
       CALL print_geo(newgeo)
    ELSE
    !  DO j=1,newgeo%nlon
    !    WRITE(6,*)j,gplat(j),gplon(j),lat_ind(j,1),lon_ind(j,1)
    !  ENDDO
    !  WRITE(6,*)
    ENDIF

 ENDIF

 NULLIFY(ingeo)

 RETURN

END SUBROUTINE adjust_area
