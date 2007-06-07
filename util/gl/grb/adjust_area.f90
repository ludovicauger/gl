SUBROUTINE adjust_area(ingeo)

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

 TYPE(geometry), INTENT(IN) :: ingeo

 REAL :: wx,wy

 !-----------------------------------------------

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

    IF(lphys_area.AND.lread_fa) THEN

       ! Remove extension zone from the output file

       outgeo%nlon   = outgeo%nlon - outgeo%nlon_e 
       outgeo%nlat   = outgeo%nlat - outgeo%nlat_e 
       outgeo%nlon_e = 0
       outgeo%nlat_e = 0

    ELSEIF(lphys_area.AND.lread_lfi) THEN

       !
       ! Remove first row and column from the output file
       !

       outgeo%nlon   = outgeo%nlon - 1
       outgeo%nlat   = outgeo%nlat - 1
       istart = 2
       jstart = 2

    ENDIF

    SELECT CASE(outgeo%projection)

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
