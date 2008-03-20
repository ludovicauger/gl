SUBROUTINE adjust_area(ingeo,lwrap)

 !
 ! Adjust output area according to namelist choices
 !
 ! Ulf Andrae, SMHI, 2006
 !
 !
 
 ! Modules

 USE types
 USE griblist, ONLY : print_geo,check_geo
 USE namelist_control

 IMPLICIT NONE

 TYPE(geometry), INTENT(INOUT) :: ingeo
 LOGICAL,        INTENT(OUT  ) :: lwrap

 REAL :: wx,wy,west,south

 !-----------------------------------------------

 !
 ! Adjust input geo
 !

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
 ! Setup output geometry
 !

 IF ( outgeo%projection == -1 ) THEN

    ! If projection is == -1 copy geometry

    outgeo = ingeo

    ! Check if a subarea is defined

    IF ( ANY( (/istart,istop,jstart,jstop/) /= 0 ) ) THEN

       ! istop,jstop < 0 means points from right/upper boundary

       IF ( istop < 0 ) istop = outgeo%nlon + istop
       IF ( jstop < 0 ) jstop = outgeo%nlat + jstop

       IF ( istop /= 0 ) outgeo%nlon = istop
       IF ( jstop /= 0 ) outgeo%nlat = jstop

       ! Ajust domain size according to istart,jstart

       IF ( istart > 1 ) outgeo%nlon = outgeo%nlon - istart + 1
       IF ( jstart > 1 ) outgeo%nlat = outgeo%nlat - jstart + 1

    ENDIF

    IF( lphys_area .AND. TRIM(input_format) == 'FA' ) THEN

       ! Remove extension zone from the output file

       outgeo%nlon   = outgeo%nlon - outgeo%nlon_e 
       outgeo%nlat   = outgeo%nlat - outgeo%nlat_e 
       outgeo%nlon_e = 0
       outgeo%nlat_e = 0

    ENDIF


    !
    ! Adjust corner positions depending on 
    ! the choices
    !

    SELECT CASE(outgeo%projection)

    CASE(0)

    ! No check performed for regulat lat lon projection

    CASE(3)

    ! Adjust lower left corner

    IF ( istart > 1 .OR. jstart > 1 ) THEN

       CALL reglambert2(outgeo%west,outgeo%south,	&
            wx,wy,1,1,				        &
            outgeo%projlon,				&
            outgeo%projlat,				&
            outgeo%projlat2,				&
            1)

       wx = wx + outgeo%dlon*(istart-1)
       wy = wy + outgeo%dlat*(jstart-1)
     
       CALL reglambert2(outgeo%west,outgeo%south,	&
            wx,wy,1,1,				        &
            outgeo%projlon,				&
            outgeo%projlat,				&
            outgeo%projlat2,				&
            -1)

    ENDIF

    ! Adjust upper right corner

    CALL reglambert2(outgeo%west,outgeo%south,	&
         wx,wy,1,1,				&
         outgeo%projlon,                        &
         outgeo%projlat,                        &
         outgeo%projlat2,                       &
         1)
    
    wx = wx + (outgeo%nlon - 1 ) * outgeo%dlon
    wy = wy + (outgeo%nlat - 1 ) * outgeo%dlat

    CALL reglambert2(outgeo%east,outgeo%north,	&
         wx,wy,1,1,				&
         outgeo%projlon,			&
         outgeo%projlat,			&
         outgeo%projlat2,			&
         -1)

    CASE(5)


       IF ( istart > 1 .OR. jstart > 1 ) THEN

          ! Adjust lower left corner

          wx = istart
          wy = jstart

          CALL regpol(.TRUE.,west,south,wx,wy,1,1,             &
                      outgeo%dlon,outgeo%south,outgeo%west,    &
                      outgeo%projlat,outgeo%projlon)
   
          outgeo%west  = west
          outgeo%south = south
      
       ENDIF

       ! Adjust upper right corner

       wx = outgeo%nlon
       wy = outgeo%nlat

       CALL regpol(.TRUE.,outgeo%east,outgeo%north,         &
                   wx,wy,1,1,                               &
                   outgeo%dlon,outgeo%south,outgeo%west,    &
                   outgeo%projlat,outgeo%projlon)

    CASE DEFAULT

       WRITE(6,*)' No such projection implemented in adjust_area ',outgeo%projection

    END SELECT

 ELSE

    IF ( outgeo%process == -1  ) outgeo%process = ingeo%process
    IF ( outgeo%center  == -1  ) outgeo%center  = ingeo%center 
    IF ( outgeo%nlev    == -1  ) outgeo%nlev    = ingeo%nlev 
    IF ( outgeo%arakawa == '#' ) outgeo%arakawa = ingeo%arakawa 

    IF ( ABS(outgeo%dlon) < 1.e-6 ) outgeo%dlon    = ingeo%dlon 
    IF ( ABS(outgeo%dlat) < 1.e-6 ) outgeo%dlat    = ingeo%dlat 

 ENDIF

 CALL check_geo(outgeo)

 IF (printlev > 0 ) THEN

    WRITE(6,*)'Input geometry:'

    CALL print_geo(ingeo)

    WRITE(6,*)'Output geometry:'

    IF ( linterp_field ) THEN
       CALL print_geo(outgeo)
    ELSE
    !  DO j=1,outgeo%nlon
    !    WRITE(6,*)j,gplat(j),gplon(j),lat_ind(j,1),lon_ind(j,1)
    !  ENDDO
    !  WRITE(6,*)
    ENDIF

 ENDIF

END SUBROUTINE adjust_area
