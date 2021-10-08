SUBROUTINE same_geo(g1,g2,zeps,geo_diff,rot_diff,spec_diff)

    !
    ! Check how geometry g1 and g2 differ
    !

    USE glkind,           ONLY : jprb
    USE typez,            ONLY : geometry
    USE namelist_control, ONLY : printlev

    IMPLICIT NONE

    TYPE(geometry),  INTENT(IN ) :: g1,g2
    REAL(KIND=jprb), INTENT(IN ) :: zeps
    LOGICAL,         INTENT(OUT) :: geo_diff,rot_diff,spec_diff

    geo_diff  = .FALSE.
    rot_diff  = .FALSE.
    spec_diff = .FALSE.

    ! Check projection
    IF( g1%gridtype /= g2%gridtype ) THEN
      IF ( printlev > 0 ) THEN
       WRITE(6,*)'Gridtype differ'
       WRITE(6,*)' g1:',g1%gridtype
       WRITE(6,*)' g2:',g2%gridtype
      ENDIF
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    ! Check size
    IF( g1%nlon /= g2%nlon .OR. &
        g1%nlat /= g2%nlat ) THEN
      IF ( printlev > 0 ) THEN
       WRITE(6,*)'Dimension differ (nlon,nlat)'
       WRITE(6,*)' g1:',g1%nlon,g1%nlat
       WRITE(6,*)' g2:',g2%nlon,g2%nlat
      ENDIF
      geo_diff = .TRUE.
    ENDIF

    ! Check resolution
    IF( g1%dlon /= g2%dlon .OR. &
        g1%dlat /= g2%dlat ) THEN
      IF ( printlev > 0 ) THEN
       WRITE(6,*)'Resolution differ (dlon,dlat)'
       WRITE(6,*)' g1:',g1%dlon,g1%dlat
       WRITE(6,*)' g2:',g2%dlon,g2%dlat
      ENDIF
      geo_diff = .TRUE.
    ENDIF


    ! Check staggering
    IF( g1%arakawa /= g2%arakawa ) THEN
      IF ( printlev > 0 ) THEN
       WRITE(6,*)'Staggering differ'
       WRITE(6,*)' g1:',g1%arakawa
       WRITE(6,*)' g2:',g2%arakawa
      ENDIF
      geo_diff = .TRUE.
    ENDIF

    IF( ABS( g1%south - g2%south ) > zeps .OR. &
        ABS( g1%west  - g2%west  ) > zeps .OR. &
        ABS( g1%north - g2%north ) > zeps .OR. &
        ABS( g1%east  - g2%east  ) > zeps      )THEN
      IF ( printlev > 0 ) THEN
       WRITE(6,*)'Geografy differ (south,west,north,east)'
       WRITE(6,*)' g1:',g1%south,g1%west,g1%north,g1%east
       WRITE(6,*)' g2:',g2%south,g2%west,g2%north,g2%east
      ENDIF
      geo_diff = .TRUE.
    ENDIF

    IF( ABS( g1%polon - g2%polon ) > zeps .OR. &
        ABS( g1%polat - g2%polat ) > zeps      ) THEN
      IF ( printlev > 0 ) THEN
       WRITE(6,*)'Projection parameters differ (polon,polat)'
       WRITE(6,*)' g1:',g1%polon,g1%polat
       WRITE(6,*)' g2:',g2%polon,g2%polat
      ENDIF
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    IF( ABS( g1%truncx - g2%truncx ) > zeps .OR. &
        ABS( g1%truncy - g2%truncy ) > zeps      ) THEN
      IF ( printlev > 0 ) THEN
       WRITE(6,*)'Spectral resolution differ (truncx,trunky)'
       WRITE(6,*)' g1:',g1%truncx,g1%truncy
       WRITE(6,*)' g2:',g2%truncy,g2%truncy
      ENDIF
      spec_diff = .TRUE.
    ENDIF

    IF( ABS( g1%projlat  - g2%projlat  ) > zeps .OR. &
        ABS( g1%projlat2 - g2%projlat2 ) > zeps .OR. &
        ABS( g1%projlon  - g2%projlon  ) > zeps      ) THEN
      IF ( printlev > 0 ) THEN
       WRITE(6,*)'Projection parameters differ (projlat,projlat2,projlon)'
       WRITE(6,*)' g1:',g1%projlat,g1%projlat2,g1%projlon
       WRITE(6,*)' g1:',g2%projlat,g2%projlat2,g2%projlon
      ENDIF
      geo_diff = .TRUE.
      rot_diff = .TRUE.
    ENDIF

    RETURN

 END SUBROUTINE same_geo
