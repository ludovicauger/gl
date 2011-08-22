 SUBROUTINE check_geo(geo)
 
    !
    ! Check consistency of a given geometry
    !
    ! Ulf Andrae, SMHI 2011
    !

    USE glkind, ONLY : jprb
    USE typez, ONLY : geometry

    IMPLICIT NONE

    ! Input
    TYPE(geometry), INTENT(INOUT) :: geo

    ! Local
    REAL(KIND=jprb) :: wx,wy
    !------------------------------------------------

    SELECT CASE(geo%gridtype)

    CASE('regular_ll','rotated_ll')

       IF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
            ABS(geo%east ) < 1.e-06_jprb       ) THEN 
          geo%north = ( geo%nlat - 1 ) * geo%dlat + geo%south
          geo%east  = ( geo%nlon - 1 ) * geo%dlon + geo%west
       ENDIF
            
    CASE('lambert')

       IF ( ABS(geo%south) < 1.e-06_jprb .AND.         &
            ABS(geo%west ) < 1.e-06_jprb       ) THEN 

          ! Find lower left corner
      
          CALL reglambert2(geo%east,geo%north, &
               wx,wy,1,1,    &
               geo%projlon,  &
               geo%projlat,  &
               geo%projlat2, &
               1)

          wx = wx - (geo%nlon - 1 ) * geo%dlon
          wy = wy - (geo%nlat - 1 ) * geo%dlat

          CALL reglambert2(geo%west,geo%south, &
               wx,wy,1,1,    &
               geo%projlon,  &
               geo%projlat,  &
               geo%projlat2, &
               -1)

       ELSEIF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
                ABS(geo%east ) < 1.e-06_jprb       ) THEN 

          ! Find upper right corner

          CALL reglambert2(geo%west,geo%south, &
               wx,wy,1,1,    &
               geo%projlon,  &
               geo%projlat,  &
               geo%projlat2, &
               1)

          wx = wx + (geo%nlon - 1 ) * geo%dlon
          wy = wy + (geo%nlat - 1 ) * geo%dlat
      
          CALL reglambert2(geo%east,geo%north,         &
               wx,wy,1,1,    &
               geo%projlon,  &
               geo%projlat,  &
               geo%projlat2, &
               -1)

       ENDIF

    CASE('polar_stereographic')

       IF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
            ABS(geo%east ) < 1.e-06_jprb       ) THEN 

          wx = geo%nlon
          wy = geo%nlat

          CALL regpol(.TRUE.,geo%east,geo%north,&
               wx,wy,1,1,                   &
               geo%dlon,geo%south,geo%west, &
               geo%projlat,geo%projlon)
              
       ENDIF

    CASE('rotated_mercator')

       IF ( ABS(geo%south) < 1.e-06_jprb .AND.         &
            ABS(geo%west ) < 1.e-06_jprb       ) THEN

          ! Find lower left corner

          CALL rtmercator(geo%east,geo%north,  &
               wx,wy,1,1,    &
               geo%lonc,     &
               geo%latc,     &
               geo%projlon,  &
               1)

          wx = wx - (geo%nlon - 1 ) * geo%dlon
          wy = wy - (geo%nlat - 1 ) * geo%dlat

          CALL rtmercator(geo%west,geo%south,  &
               wx,wy,1,1,    &
               geo%lonc,     &
               geo%latc,     &
               geo%projlon,  &
               -1)

       ELSEIF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
                ABS(geo%east ) < 1.e-06_jprb       ) THEN

          ! Find upper right corner

          CALL rtmercator(geo%west,geo%south,  &
               wx,wy,1,1,    &
               geo%lonc,     &
               geo%latc,     &
               geo%projlon,  &
               1)

          wx = wx + (geo%nlon - 1 ) * geo%dlon
          wy = wy + (geo%nlat - 1 ) * geo%dlat

          CALL rtmercator(geo%east,geo%north,  &
              wx,wy,1,1,     &
              geo%lonc,      &
              geo%latc,      &
              geo%projlon,   &
              -1)

       ENDIF

    CASE DEFAULT

       WRITE(6,*)' No check implemented for projection ',geo%gridtype

    END SELECT

    RETURN

 END SUBROUTINE check_geo
