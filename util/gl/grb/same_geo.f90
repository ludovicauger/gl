SUBROUTINE same_geo(g1,g2,geo_diff,rot_diff)

    !
    ! Check how geometry g1 and g2 differ
    !

    USE glkind, ONLY: jpim,jprb
    USE typez

    IMPLICIT NONE

    TYPE(geometry), INTENT(IN ) :: g1,g2
    LOGICAL,        INTENT(OUT) :: geo_diff,rot_diff

    REAL(KIND=JPRB) :: eps = 1.e-6_jprb

    geo_diff = .FALSE.
    rot_diff = .FALSE.

    ! Check projection
    IF( g1%projection /= g2%projection ) THEN
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    ! Check size
    IF( g1%nlon /= g2%nlon .OR. &
        g1%nlat /= g2%nlat ) THEN
      geo_diff = .TRUE.
    ENDIF

    ! Check staggering
    IF( g1%arakawa /= g2%arakawa ) THEN
      geo_diff = .TRUE.
    ENDIF

    IF( ABS( g1%south - g2%south ) > eps .OR. &
        ABS( g1%west  - g2%west  ) > eps .OR. &
        ABS( g1%north - g2%north ) > eps .OR. &
        ABS( g1%east  - g2%east  ) > eps )THEN
      geo_diff = .TRUE.
    ENDIF

    IF( ABS( g1%polon - g2%polon ) > eps .OR. &
        ABS( g1%polat - g2%polat ) > eps      ) THEN
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    IF( ABS( g1%projlat  - g2%projlat  ) > eps .OR. &
        ABS( g1%projlat2 - g2%projlat2 ) > eps .OR. &
        ABS( g1%projlon  - g2%projlon  ) > eps      ) THEN
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    RETURN

 END SUBROUTINE same_geo
