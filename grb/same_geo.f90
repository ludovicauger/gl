 LOGICAL FUNCTION same_geo(g1,g2)

    USE types
    USE griblist, ONLY : print_geo

    IMPLICIT NONE

    TYPE(geometry), INTENT(IN) :: g1,g2

    same_geo = .TRUE.

    ! Check projection
    IF( g1%projection /= g2%projection ) THEN
      same_geo = .FALSE.
      RETURN
    ENDIF

    !
    IF( g1%nlon /= g2%nlon .OR. &
        g1%nlat /= g2%nlat .OR. &
        g1%nlev /= g2%nlev      ) THEN
      same_geo = .FALSE.
      RETURN
    ENDIF

    ! Check projection
    IF( g1%arakawa /= g2%arakawa ) THEN
      same_geo = .FALSE.
      RETURN
    ENDIF

    IF( ABS( g1%south - g2%south ) > 1.e-6 .OR. &
        ABS( g1%west  - g2%west  ) > 1.e-6 .OR. &
        ABS( g1%north - g2%north ) > 1.e-6 .OR. &
        ABS( g1%east  - g2%east  ) > 1.e-6      )THEN
      same_geo = .FALSE.
      RETURN
    ENDIF

    IF( ABS( g1%polon - g2%polon ) > 1.e-6 .OR. &
        ABS( g1%polat - g2%polat ) > 1.e-6      ) THEN
      same_geo = .FALSE.
      RETURN
    ENDIF

    IF( ABS( g1%projlat  - g2%projlat  ) > 1.e-6 .OR. &
        ABS( g1%projlat2 - g2%projlat2 ) > 1.e-6 .OR. &
        ABS( g1%projlon  - g2%projlon  ) > 1.e-6      ) THEN
      same_geo = .FALSE.
      RETURN
    ENDIF

 END FUNCTION same_geo
