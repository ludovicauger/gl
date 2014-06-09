SUBROUTINE adjust_area(ingeo,newgeo,lwrap)

 !
 ! Adjust output area according to namelist choices
 !
 ! Ulf Andrae, SMHI, 2006
 !
 !
 
 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE namelist_control, ONLY : istart,istop,jstart,jstop,   &
                              lphys_area,input_format,     &
                              linterp_field,printlev,      &
                              outgeo

 IMPLICIT NONE

 TYPE(geometry), INTENT(INOUT) :: ingeo,newgeo
 LOGICAL,        INTENT(OUT  ) :: lwrap

 CHARACTER :: arakawa 
 REAL(KIND=jprb) :: wx,wy,west,south

 INTEGER :: i

 !-----------------------------------------------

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

 IF ( newgeo%gridtype == '#' ) THEN

    ! If projection is == -1 copy geometry

    arakawa = newgeo%arakawa
    newgeo = ingeo

    ! Allow just arakawa to be changed, to stagger/destagger grids
    if (arakawa /= '#')  newgeo%arakawa = arakawa

    ! Check if a subarea is defined

    IF ( ANY( (/istart,istop,jstart,jstop/) /= 0 ) ) THEN

       ! istop,jstop < 0 means points from right/upper boundary

       IF ( istop < 0 ) istop = newgeo%nlon + istop
       IF ( jstop < 0 ) jstop = newgeo%nlat + jstop

       IF ( istop /= 0 ) newgeo%nlon = istop
       IF ( jstop /= 0 ) newgeo%nlat = jstop

       ! Ajust domain size according to istart,jstart

       IF ( istart > 1 ) newgeo%nlon = newgeo%nlon - istart + 1
       IF ( jstart > 1 ) newgeo%nlat = newgeo%nlat - jstart + 1

    ENDIF

    IF( lphys_area .AND. TRIM(input_format) == 'FA' ) THEN

       ! Remove extension zone from the output file

       newgeo%nlon   = newgeo%nlon - newgeo%nlon_e 
       newgeo%nlat   = newgeo%nlat - newgeo%nlat_e 
       newgeo%nlon_e = 0
       newgeo%nlat_e = 0

    ENDIF


    !
    ! Adjust corner positions depending on 
    ! the choices
    !

    SELECT CASE(newgeo%gridtype)

    CASE('regular_ll')

    ! No check performed for regulat lat lon projection

    CASE('lambert')

    ! Adjust lower left corner

    IF ( istart > 1 .OR. jstart > 1 ) THEN

       CALL reglambert2(newgeo%west,newgeo%south, &
            wx,wy,1,1,                            &
            newgeo%projlon,                       &
            newgeo%projlat,                       &
            newgeo%projlat2,                      &
            1)

       wx = wx + newgeo%dlon*(istart-1)
       wy = wy + newgeo%dlat*(jstart-1)
     
       CALL reglambert2(newgeo%west,newgeo%south, &
            wx,wy,1,1,                            &
            newgeo%projlon,                       &
            newgeo%projlat,                       &
            newgeo%projlat2,                      &
            -1)

    ENDIF

    ! Adjust upper right corner

    CALL reglambert2(newgeo%west,newgeo%south, &
         wx,wy,1,1,                            &
         newgeo%projlon,                       &
         newgeo%projlat,                       &
         newgeo%projlat2,                      &
         1)
    
    wx = wx + (newgeo%nlon - 1 ) * newgeo%dlon
    wy = wy + (newgeo%nlat - 1 ) * newgeo%dlat

    CALL reglambert2(newgeo%east,newgeo%north, &
         wx,wy,1,1,                            &
         newgeo%projlon,                       &
         newgeo%projlat,                       &
         newgeo%projlat2,                      &
         -1)

    CASE('polar_stereographic')

       IF ( istart > 1 .OR. jstart > 1 ) THEN

          ! Adjust lower left corner

          wx = istart
          wy = jstart

          CALL regpol(.TRUE.,west,south,wx,wy,1,1,             &
                      newgeo%dlon,newgeo%south,newgeo%west,    &
                      newgeo%projlat,newgeo%projlon)
   
          newgeo%west  = west
          newgeo%south = south
      
       ENDIF

       ! Adjust upper right corner

       wx = newgeo%nlon
       wy = newgeo%nlat

       CALL regpol(.TRUE.,newgeo%east,newgeo%north,         &
                   wx,wy,1,1,                               &
                   newgeo%dlon,newgeo%south,newgeo%west,    &
                   newgeo%projlat,newgeo%projlon)

    CASE('rotated_ll')

       IF ( istart > 1 .OR. jstart > 1 ) THEN
          ! Adjust lower left corner
          outgeo%west  = outgeo%west  + outgeo%dlon * (istart - 1)
          outgeo%south = outgeo%south + outgeo%dlat * (jstart - 1)
       ENDIF

       ! Adjust upper right corner
       outgeo%east  = outgeo%west  + outgeo%dlon * (outgeo%nlon - 1)
       outgeo%north = outgeo%south + outgeo%dlat * (outgeo%nlat - 1)

     CASE('rotated_mercator')

      ! Adjust lower left corner

      IF ( istart > 1 .OR. jstart > 1 ) THEN

        CALL RTMERCATOR(newgeo%west,newgeo%south,       &
            wx,wy,1,1,                                  &
            newgeo%lonc,                             &
            newgeo%latc,                             &
            newgeo%projlon,                            &
            1)

        wx = wx + newgeo%dlon*(istart-1)
        wy = wy + newgeo%dlat*(jstart-1)

        CALL RTMERCATOR(newgeo%west,newgeo%south,       &
            wx,wy,1,1,                                  &
            newgeo%lonc,                             &
            newgeo%latc,                             &
            newgeo%projlon,                            &
            -1)

      ENDIF

      ! Adjust upper right corner

      CALL RTMERCATOR(newgeo%west,newgeo%south,  &
         wx,wy,1,1,                             &
         newgeo%lonc,                        &
         newgeo%latc,                        &
         newgeo%projlon,                       &
         1)

      wx = wx + (newgeo%nlon - 1 ) * newgeo%dlon
      wy = wy + (newgeo%nlat - 1 ) * newgeo%dlat

      CALL RTMERCATOR(newgeo%east,newgeo%north,  &
         wx,wy,1,1,                             &
         newgeo%lonc,                        &
         newgeo%latc,                        &
         newgeo%projlon,                       &
         -1)


    CASE DEFAULT

       WRITE(6,*)' No such projection implemented in adjust_area ',newgeo%gridtype

    END SELECT

 ELSE

    IF ( newgeo%process == -1  ) newgeo%process = ingeo%process
    IF ( newgeo%center  == -1  ) newgeo%center  = ingeo%center 
    IF ( newgeo%nlev    == -1  ) newgeo%nlev    = ingeo%nlev 
    IF ( newgeo%arakawa == '#' ) newgeo%arakawa = ingeo%arakawa 

    IF ( ABS(newgeo%dlon) < 1.e-6_jprb ) newgeo%dlon    = ingeo%dlon 
    IF ( ABS(newgeo%dlat) < 1.e-6_jprb ) newgeo%dlat    = ingeo%dlat 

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

END SUBROUTINE adjust_area
