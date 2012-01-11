Subroutine rttov_init_raytracing( raytracings )
Use rttov_types
Implicit None

Type( raytracing_Type ), Intent (inout) :: raytracings


!INTF

    raytracings % LTICK    = 0._jprb
    raytracings % HGPL     = 0._jprb
    raytracings % DAIR     = 0._jprb
    raytracings % DMAIR    = 0._jprb
    raytracings % R        = 0._jprb
    raytracings % RATOESUN = 0._jprb
    raytracings % RATOESAT = 0._jprb
    raytracings % ZASUN    = 0._jprb
    raytracings % ZASAT    = 0._jprb
    raytracings % INT      = 0._jprb
    raytracings % HL       = 0._jprb
    raytracings % PPW      = 0._jprb
    raytracings % DISPCO2  = 0._jprb
    raytracings % PATHSAT  = 0._jprb
    raytracings % PATHSUN  = 0._jprb
    raytracings % PATHEFF  = 0._jprb


End Subroutine
