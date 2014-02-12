SUBROUTINE same_geo(g1,g2,geo_diff,rot_diff)

    !
    ! Check how geometry g1 and g2 differ
    !

    USE glkind, ONLY: jpim,jprb
    USE typez

    IMPLICIT NONE

    TYPE(geometry), INTENT(IN ) :: g1,g2
    LOGICAL,        INTENT(OUT) :: geo_diff,rot_diff

    geo_diff = .FALSE.
    rot_diff = .FALSE.

    ! Check projection
    IF( g1%gridtype /= g2%gridtype ) THEN
      WRITE(6,*)'Gridtype differ'
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    ! Check size
    IF( g1%nlon /= g2%nlon .OR. &
        g1%nlat /= g2%nlat ) THEN
      WRITE(6,*)'Dimension differ'
      geo_diff = .TRUE.
    ENDIF

    ! Check staggering
    IF( g1%arakawa /= g2%arakawa ) THEN
      WRITE(6,*)'Staggering differ'
      geo_diff = .TRUE.
    ENDIF

    IF( ABS( g1%south - g2%south ) > 1.e-6_jprb .OR. &
        ABS( g1%west  - g2%west  ) > 1.e-6_jprb .OR. &
        ABS( g1%north - g2%north ) > 1.e-6_jprb .OR. &
        ABS( g1%east  - g2%east  ) > 1.e-6_jprb      )THEN
      WRITE(6,*)'Geografy differ'
      geo_diff = .TRUE.
    ENDIF

    IF( ABS( g1%polon - g2%polon ) > 1.e-6_jprb .OR. &
        ABS( g1%polat - g2%polat ) > 1.e-6_jprb      ) THEN
      WRITE(6,*)'Projection parameters differ'
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    IF( ABS( g1%projlat  - g2%projlat  ) > 1.e-6_jprb .OR. &
        ABS( g1%projlat2 - g2%projlat2 ) > 1.e-6_jprb .OR. &
        ABS( g1%projlon  - g2%projlon  ) > 1.e-6_jprb      ) THEN
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    RETURN

 END SUBROUTINE same_geo
