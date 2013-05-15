 SUBROUTINE fill_geo

    USE glkind, ONLY: jpim,jprb
    USE griblist
    USE namelist_control

    IMPLICIT NONE


    REAL(KIND=jprb) :: wx,wy


    ! Set center and process

    glist%geo%center     = isec1( 2)
    glist%geo%subcenter  = isec1(22)
    glist%geo%process    = isec1( 3)

    SELECT CASE(isec2(1))

    CASE(1)

       glist%geo%projection = isec2(1)
       glist%geo%nlon       = isec2(2)
       glist%geo%nlat       = isec2(3)
      IF (isec2(11) == 0 ) THEN
          glist%geo%south      = FLOAT(isec2( 7))*.001_jprb
          glist%geo%north      = FLOAT(isec2( 4))*.001_jprb
          glist%geo%west       = FLOAT(isec2( 8))*.001_jprb
          glist%geo%east       = FLOAT(isec2( 5))*.001_jprb
       ELSE
          glist%geo%south      = FLOAT(isec2( 4))*.001_jprb
          glist%geo%north      = FLOAT(isec2( 7))*.001_jprb
          glist%geo%west       = FLOAT(isec2( 5))*.001_jprb
          glist%geo%east       = FLOAT(isec2( 8))*.001_jprb
       ENDIF

       glist%geo%dlon       = FLOAT(isec2(13))
       glist%geo%dlat       = FLOAT(isec2(14))

      !glist%geo%latc        = FLOAT(isec2(13))*.001_jprb
      !glist%geo%lonc        = FLOAT(isec2(14))*.001_jprb
      !IF (glist%geo%lonc > 180._jprb )           &
       !glist%geo%lonc = glist%geo%lonc - 360._jprb

      glist%geo%projlon        = 0.0_jprb
      glist%geo%projlat        = 0.0_jprb

    CASE(0,10)

       ! Regular/rotated lat/lon

       glist%geo%projection = isec2( 1)
       glist%geo%nlon       = isec2( 2)
       glist%geo%nlat       = isec2( 3)
       IF (isec2(11) == 0 ) THEN 
          glist%geo%south      = FLOAT(isec2( 7))*.001_jprb
          glist%geo%north      = FLOAT(isec2( 4))*.001_jprb
          glist%geo%west       = FLOAT(isec2( 5))*.001_jprb
          glist%geo%east       = FLOAT(isec2( 8))*.001_jprb
       ELSE
          glist%geo%south      = FLOAT(isec2( 4))*.001_jprb
          glist%geo%north      = FLOAT(isec2( 7))*.001_jprb
          glist%geo%west       = FLOAT(isec2( 5))*.001_jprb
          glist%geo%east       = FLOAT(isec2( 8))*.001_jprb
       ENDIF
       glist%geo%dlon       = FLOAT(isec2( 9))*.001_jprb
       glist%geo%dlat       = FLOAT(isec2(10))*.001_jprb

       IF ( isec2(1) == 0 .AND. isec2(13) == 0 .AND. isec2(14) == 0 ) THEN
          glist%geo%polat = -90._jprb
          glist%geo%polon =   0._jprb
       ELSE
          glist%geo%polat = FLOAT(isec2(13))*.001_jprb
          glist%geo%polon = FLOAT(isec2(14))*.001_jprb
       ENDIF

    CASE(3)

       ! Lambert

       glist%geo%projection = isec2(1)
       glist%geo%nlon       = isec2(2)
       glist%geo%nlat       = isec2(3)
      
       glist%geo%projlon    = FLOAT(isec2( 7))*.001_jprb
       IF (glist%geo%projlon > 180._jprb )           &
       glist%geo%projlon = glist%geo%projlon - 360._jprb

       glist%geo%dlon       = FLOAT(isec2( 9))
       glist%geo%dlat       = FLOAT(isec2(10))

       glist%geo%projlat    = FLOAT(isec2(14))*.001_jprb
       glist%geo%projlat2   = FLOAT(isec2(15))*.001_jprb

       IF (isec2(11) == 0 ) THEN 

          ! Upper right corner is first gridpoint
          glist%geo%north      = FLOAT(isec2( 4))*.001_jprb
          glist%geo%east       = FLOAT(isec2( 5))*.001_jprb

          ! Find lower left corner
      
          CALL reglambert2(glist%geo%east,glist%geo%north,      &
               wx,wy,1,1,                                       &
               glist%geo%projlon,                               &
               glist%geo%projlat,                               &
               glist%geo%projlat2,                              &
               1)

          wx = wx - (glist%geo%nlon - 1 ) * glist%geo%dlon
          wy = wy - (glist%geo%nlat - 1 ) * glist%geo%dlat

          CALL reglambert2(glist%geo%west,glist%geo%south,      &
               wx,wy,1,1,                                       &
               glist%geo%projlon,                               &
               glist%geo%projlat,                               &
               glist%geo%projlat2,                              &
               -1)

       CALL print_geo(glist%geo)
       ELSE

          ! Lower left corner is first gridpoint
          glist%geo%south      = FLOAT(isec2( 4))*.001_jprb
          glist%geo%west       = FLOAT(isec2( 5))*.001_jprb

          ! Find upper right corner

          CALL reglambert2(glist%geo%west,glist%geo%south,      &
               wx,wy,1,1,                                       &
               glist%geo%projlon,                               &
               glist%geo%projlat,                               &
               glist%geo%projlat2,                              &
               1)
          
          wx = wx + (glist%geo%nlon - 1 ) * glist%geo%dlon
          wy = wy + (glist%geo%nlat - 1 ) * glist%geo%dlat

          CALL reglambert2(glist%geo%east,glist%geo%north,      &
               wx,wy,1,1,                                       &
               glist%geo%projlon,                               &
               glist%geo%projlat,                               &
               glist%geo%projlat2,                              &
               -1)

       ENDIF


    CASE(5)

       ! Polar stereographic

       glist%geo%projection = isec2(1)
       glist%geo%nlon       = isec2(2)
       glist%geo%nlat       = isec2(3)
      
       glist%geo%projlon    = FLOAT(isec2( 7))*.001_jprb
       IF (glist%geo%projlon > 180._jprb )           &
       glist%geo%projlon = glist%geo%projlon - 360._jprb

       glist%geo%dlon       = FLOAT(isec2( 9))
       glist%geo%dlat       = FLOAT(isec2(10))

       !glist%geo%projlat   = FLOAT(isec2(14))*.001
       !
       ! EMOSLIB does not store the projection latitude
       !
       glist%geo%projlat    = polster_projlat

       glist%geo%south      = FLOAT(isec2( 4))*.001_jprb
       glist%geo%west       = FLOAT(isec2( 5))*.001_jprb

       wx = glist%geo%nlon
       wy = glist%geo%nlat

       CALL regpol(.TRUE.,glist%geo%east,glist%geo%north,         &
                   wx,wy,1,1,                                     &
                   glist%geo%dlon,glist%geo%south,glist%geo%west, &
                   glist%geo%projlat,glist%geo%projlon)

    CASE(11)

       glist%geo%projection = isec2(1)
       glist%geo%nlon       = isec2(2)
       glist%geo%nlat       = isec2(3)
      IF (isec2(11) == 0 ) THEN
          glist%geo%south      = FLOAT(isec2( 7))*.001_jprb
          glist%geo%north      = FLOAT(isec2( 4))*.001_jprb
          glist%geo%west       = FLOAT(isec2( 8))*.001_jprb
          glist%geo%east       = FLOAT(isec2( 5))*.001_jprb
       ELSE
          glist%geo%south      = FLOAT(isec2( 4))*.001_jprb
          glist%geo%north      = FLOAT(isec2( 7))*.001_jprb
          glist%geo%west       = FLOAT(isec2( 5))*.001_jprb
          glist%geo%east       = FLOAT(isec2( 8))*.001_jprb
       ENDIF


       glist%geo%dlon       = FLOAT(isec2( 9))*.001_jprb
       glist%geo%dlat       = FLOAT(isec2(10))*.001_jprb

      glist%geo%latc        = FLOAT(isec2(13))*.001_jprb
      glist%geo%lonc        = FLOAT(isec2(14))*.001_jprb
      IF (glist%geo%lonc > 180._jprb )           &
       glist%geo%lonc = glist%geo%lonc - 360._jprb

      glist%geo%projlon        = FLOAT(isec2(16))*.001_jprb
      IF (glist%geo%projlon > 180._jprb )           &
       glist%geo%projlon = glist%geo%projlon - 360._jprb


    CASE DEFAULT

       WRITE(6,*)'Can not handle projection in fill_geo ',isec2(1)
       glist%geo%projection = 0

    END SELECT

    glist%geo%do_geo = .FALSE.

   ! Make sure we are inside [-180,180]
   IF ( glist%geo%west < -180._jprb ) glist%geo%west = glist%geo%west + &
                   360._jprb
   IF ( glist%geo%west >  180._jprb ) glist%geo%west = glist%geo%west - &
                   360._jprb
   IF ( glist%geo%east < -180._jprb ) glist%geo%east = glist%geo%east + &
                   360._jprb
   IF ( glist%geo%east >  180._jprb ) glist%geo%east = glist%geo%east - &
                   360._jprb

    RETURN
 END SUBROUTINE fill_geo
