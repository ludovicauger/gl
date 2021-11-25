SUBROUTINE adjust_area(fid,newgeo,lwrap)

 !
 ! Adjust output area according to namelist choices
 !
 ! Ulf Andrae, SMHI, 2006
 !
 !
 
 ! Modules

 USE glkind,           ONLY : jprb
 USE typez,            ONLY : geometry
 USE namelist_control, ONLY : istart,istop,jstart,jstop,   &
                              lphys_area,input_format,     &
                              linterp_field,printlev,      &
                              ahalf,bhalf
 USE grib_api_list,    ONLY : glist
 USE rotations,        ONLY : regpol, reglambert2, rtmercator

 IMPLICIT NONE

 INTEGER,        INTENT(IN   ) :: fid
 TYPE(geometry), INTENT(INOUT) :: newgeo
 LOGICAL,        INTENT(OUT  ) :: lwrap

 CHARACTER :: arakawa 
 REAL(KIND=jprb) :: wx,wy,west,south,rtmlat,rtmlon
 TYPE(geometry), POINTER :: ingeo
 
 INTEGER :: i,center,process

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
 
 IF ( newgeo%gridtype == '#' ) THEN

    ! If projection is == -1 copy geometry

    arakawa = newgeo%arakawa
    center  = newgeo%center
    process = newgeo%process
    newgeo = ingeo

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
