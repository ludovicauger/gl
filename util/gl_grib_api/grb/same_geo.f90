SUBROUTINE same_geo(g1,g2,zeps,geo_diff,rot_diff)

    !
    ! Check how geometry g1 and g2 differ
    !

    USE glkind,           ONLY : jprb
    USE typez,            ONLY : geometry

    IMPLICIT NONE

    TYPE(geometry), INTENT(IN ) :: g1,g2
    REAL(KIND=jprb), INTENT(IN) :: zeps
    LOGICAL,        INTENT(OUT) :: geo_diff,rot_diff

    geo_diff = .FALSE.
    rot_diff = .FALSE.

    ! Check projection
    IF( g1%gridtype /= g2%gridtype ) THEN
      WRITE(6,*)'Gridtype differ'
      WRITE(6,*)g1%gridtype,g2%gridtype
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    ! Check size
    IF( g1%nlon /= g2%nlon .OR. &
        g1%nlat /= g2%nlat ) THEN
      WRITE(6,*)'Dimension differ'
      WRITE(6,*)g1%nlon,g2%nlon
      WRITE(6,*)g1%nlat,g2%nlat
      geo_diff = .TRUE.
    ENDIF

    ! Check staggering
    IF( g1%arakawa /= g2%arakawa ) THEN
      WRITE(6,*)'Staggering differ'
      WRITE(6,*)g1%arakawa,g2%arakawa
      geo_diff = .TRUE.
    ENDIF

    IF( ABS( g1%south - g2%south ) > zeps .OR. &
        ABS( g1%west  - g2%west  ) > zeps .OR. &
        ABS( g1%north - g2%north ) > zeps .OR. &
        ABS( g1%east  - g2%east  ) > zeps      )THEN
      WRITE(6,*)'Geografy differ'
      geo_diff = .TRUE.
    ENDIF

    IF( ABS( g1%polon - g2%polon ) > zeps .OR. &
        ABS( g1%polat - g2%polat ) > zeps      ) THEN
      WRITE(6,*)'Projection parameters differ'
      WRITE(6,*)g1%polon,g2%polon
      WRITE(6,*)g1%polat,g2%polat
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    IF( ABS( g1%truncx - g2%truncx ) > zeps .OR. &
        ABS( g1%truncy - g2%truncy ) > zeps      ) THEN
      WRITE(6,*)'Spectral resolution differ'
      WRITE(6,*)g1%truncx,g2%truncx
      WRITE(6,*)g1%truncy,g2%truncy
      geo_diff = .TRUE.
    ENDIF

    IF( ABS( g1%projlat  - g2%projlat  ) > zeps .OR. &
        ABS( g1%projlat2 - g2%projlat2 ) > zeps .OR. &
        ABS( g1%projlon  - g2%projlon  ) > zeps      ) THEN
      WRITE(6,*)'Projection parameters differ'
      WRITE(6,*)g1%projlat,g2%projlat
      WRITE(6,*)g1%projlat2,g2%projlat2
      WRITE(6,*)g1%projlon,g2%projlon
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    RETURN

 END SUBROUTINE same_geo
