 SUBROUTINE init_geo(geo)

    !
    ! Clear a geometry type
    !
    ! Ulf Andrae, SMHI, 2011
    !

    USE glkind, ONLY : jprb
    USE typez, ONLY : geometry

    IMPLICIT NONE

    TYPE(geometry), INTENT(OUT) :: geo

    geo%nlon       = 0
    geo%nlat       = 0
    geo%nlev       = -1
    geo%gridtype   = '#'
    geo%center     = -1
    geo%subcenter  = -1
    geo%process    = -1

    geo%latc    = 999._jprb
    geo%lonc    = 999._jprb
    geo%west    = 0._jprb
    geo%south   = 0._jprb
    geo%east    = 0._jprb
    geo%north   = 0._jprb
    geo%dlon    = 0._jprb
    geo%dlat    = 0._jprb
    geo%polon   = 0._jprb
    geo%polat   = 0._jprb
    geo%projlon = 0._jprb
    geo%projlat = 0._jprb
    geo%projlat2= 0._jprb

    geo%nlon_e  = -1
    geo%nlat_e  = -1
    geo%nlon_i  = -1
    geo%nlat_i  = -1

    geo%truncx  = 0
    geo%truncy  = 0
    geo%cie     = 0
    geo%arakawa = '#'
    
    geo%do_geo = .TRUE.
      
 END SUBROUTINE init_geo
