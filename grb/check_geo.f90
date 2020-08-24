 SUBROUTINE check_geo(geo)
 
    !
    ! Check consistency of a given geometry
    !
    ! Ulf Andrae, SMHI 2011
    !

    USE glkind,           ONLY : jprb
    USE typez,            ONLY : geometry
    USE rotations,        ONLY : regpol, reglambert2, rtmercator

    IMPLICIT NONE

    ! Input
    TYPE(geometry), INTENT(INOUT) :: geo

    ! Local
    REAL(KIND=jprb) :: wx,wy,rtmlat,rtmlon
    !------------------------------------------------

    SELECT CASE(geo%gridtype)

    CASE('regular_ll','rotated_ll')

       IF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
            ABS(geo%east ) < 1.e-06_jprb       ) THEN 
          geo%north = ( geo%nlat - 1 ) * geo%dlat + geo%south
          geo%east  = ( geo%nlon - 1 ) * geo%dlon + geo%west
       ENDIF
            
    CASE('lambert')

       !
       ! Calculate south/west if central point is given
       !

       IF ( geo%lonc < 998._jprb .AND. geo%latc < 998._jprb .AND. &
          ( ABS(geo%south) < 1.e-06_jprb .AND.         &
            ABS(geo%west ) < 1.e-06_jprb .AND.         &
            ABS(geo%north) < 1.e-06_jprb .AND.         &
            ABS(geo%east ) < 1.e-06_jprb       )       &
          ) THEN

          CALL reglambert2(geo%lonc,geo%latc,           &
              wx,wy,                                    &
              geo%projlon,                              &
              geo%projlat,                              &
              geo%projlat2,                             &
              1)

          wx = wx - (geo%nlon - geo%nlon_e - 1 ) * geo%dlon / 2._jprb
          wy = wy - (geo%nlat - geo%nlon_e - 1 ) * geo%dlat / 2._jprb

          CALL reglambert2(geo%west,geo%south,          &
               wx,wy,                                   &
               geo%projlon,                             &
               geo%projlat,                             &
               geo%projlat2,                            &
               -1)

       ENDIF


       IF ( ABS(geo%south) < 1.e-06_jprb .AND.         &
            ABS(geo%west ) < 1.e-06_jprb       ) THEN 

          ! Find lower left corner
      
          CALL reglambert2(geo%east,geo%north, &
               wx,wy,                          &
               geo%projlon,                    &
               geo%projlat,                    &
               geo%projlat2,                   &
               1)

          wx = wx - (geo%nlon - 1 ) * geo%dlon
          wy = wy - (geo%nlat - 1 ) * geo%dlat

          CALL reglambert2(geo%west,geo%south, &
               wx,wy,                          &
               geo%projlon,                    &
               geo%projlat,                    &
               geo%projlat2,                   &
               -1)

       ELSEIF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
                ABS(geo%east ) < 1.e-06_jprb       ) THEN 

          ! Find upper right corner

          CALL reglambert2(geo%west,geo%south, &
               wx,wy,                          &
               geo%projlon,                    &
               geo%projlat,                    &
               geo%projlat2,                   &
               1)

          wx = wx + (geo%nlon - 1 ) * geo%dlon
          wy = wy + (geo%nlat - 1 ) * geo%dlat
      
          CALL reglambert2(geo%east,geo%north,         &
               wx,wy,                                  &
               geo%projlon,                            &
               geo%projlat,                            &
               geo%projlat2,                           &
               -1)

       ELSEIF ( ABS(geo%south) < 1.e-06_jprb .AND.     &
                ABS(geo%east ) < 1.e-06_jprb       ) THEN 

          ! Find lower left corner
      
          CALL reglambert2(geo%west,geo%north, &
               wx,wy,                          &
               geo%projlon,                    &
               geo%projlat,                    &
               geo%projlat2,                   &
               1)

          wy = wy - (geo%nlat - 1 ) * geo%dlat

          CALL reglambert2(geo%west,geo%south, &
               wx,wy,                          &
               geo%projlon,                    &
               geo%projlat,                    &
               geo%projlat2,                   &
               -1)
          
          ! Find upper right corner

          CALL reglambert2(geo%west,geo%south, &
               wx,wy,                          &
               geo%projlon,                    &
               geo%projlat,                    &
               geo%projlat2,                   &
               1)

          wx = wx + (geo%nlon - 1 ) * geo%dlon
          wy = wy + (geo%nlat - 1 ) * geo%dlat
      
          CALL reglambert2(geo%east,geo%north,         &
               wx,wy,                                  &
               geo%projlon,                            &
               geo%projlat,                            &
               geo%projlat2,                           &
               -1)

       ENDIF

       !
       ! Calculate central point of domain
       !

       IF ( geo%lonc > 998._jprb .AND. geo%latc > 998._jprb ) THEN

          ! Find center 

          CALL reglambert2(geo%west,geo%south,  &
               wx,wy,                           &
               geo%projlon,                     &
               geo%projlat,                     &
               geo%projlat2,                    &
               1)

          wx = wx + (geo%nlon + 1 ) * geo%dlon / 2._jprb
          wy = wy + (geo%nlat + 1 ) * geo%dlat / 2._jprb

          CALL reglambert2(geo%lonc,geo%latc, &
              wx,wy,                          &
              geo%projlon,                    &
              geo%projlat,                    &
              geo%projlat2,                   &
              -1)

       ENDIF


    CASE('polar_stereographic')

       IF ( ABS(geo%south) < 1.e-06_jprb .AND.         &
            ABS(geo%west ) < 1.e-06_jprb       ) THEN

          CALL regpol(.FALSE.,geo%lonc,geo%latc,&
               wx,wy,                           &
               geo%dlon,geo%latc,geo%lonc,      &
               geo%projlat,geo%projlon)

          wx = wx - (geo%nlon - geo%nlon_e - 1 ) / 2._jprb
          wy = wy - (geo%nlat - geo%nlon_e - 1 ) / 2._jprb

          CALL regpol(.TRUE.,geo%west,geo%south,&
               wx,wy,                           &
               geo%dlon,geo%latc,geo%lonc,      &
               geo%projlat,geo%projlon)

       ENDIF

       IF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
            ABS(geo%east ) < 1.e-06_jprb       ) THEN 

          wx = geo%nlon
          wy = geo%nlat

          CALL regpol(.TRUE.,geo%east,geo%north,&
               wx,wy,                           &
               geo%dlon,geo%south,geo%west,     &
               geo%projlat,geo%projlon)
              
       ENDIF

    CASE('rotated_mercator','mercator')

       ! Find lower left corner
       IF ( geo%gridtype == 'rotated_mercator' ) THEN
         rtmlat = geo%latc
         rtmlon = geo%projlon
       ELSE
         rtmlat = 0.0_jprb
         rtmlon = 0.0_jprb
       ENDIF

       IF ( ABS(geo%south) < 1.e-06_jprb .AND.         &
            ABS(geo%west ) < 1.e-06_jprb       ) THEN

          ! Find lower left corner

          CALL rtmercator(geo%east,geo%north,  &
               wx,wy,        &
               geo%lonc,     &
               rtmlat,       &
               rtmlon,       &
               1)

          wx = wx - (geo%nlon - 1 ) * geo%dlon
          wy = wy - (geo%nlat - 1 ) * geo%dlat

          CALL rtmercator(geo%west,geo%south,  &
               wx,wy,        &
               geo%lonc,     &
               rtmlat,       &
               rtmlon,       &
               -1)

       ELSEIF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
                ABS(geo%east ) < 1.e-06_jprb       ) THEN

          ! Find upper right corner

          CALL rtmercator(geo%west,geo%south,  &
               wx,wy,        &
               geo%lonc,     &
               rtmlat,       &
               rtmlon,       &
               1)

          wx = wx + (geo%nlon - 1 ) * geo%dlon
          wy = wy + (geo%nlat - 1 ) * geo%dlat

          CALL rtmercator(geo%east,geo%north,  &
               wx,wy,        &
               geo%lonc,     &
               rtmlat,       &
               rtmlon,       &
              -1)

       ENDIF

    CASE DEFAULT

       WRITE(6,*)' No check implemented for projection ',geo%gridtype

    END SELECT

    RETURN

 END SUBROUTINE check_geo
