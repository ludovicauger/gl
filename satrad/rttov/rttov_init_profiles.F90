Subroutine rttov_init_profiles( nprofiles, profiles )


  Use parkind1
  Use rttov_types
  
  Implicit None

  Integer(Kind=jpim),   Intent(in)    :: nprofiles 
  Type(profile_Type),   Intent(inout) :: profiles(nprofiles)

!INTF

  Integer(Kind=jpim) :: j

  Do j = 1, nprofiles
    profiles( j ) % p           = 0._jprb
    profiles( j ) % t           = 0._jprb
    profiles( j ) % q           = 0._jprb
    profiles( j ) % co2         = 0._jprb
    profiles( j ) % o3          = 0._jprb
    profiles( j ) % n2o         = 0._jprb
    profiles( j ) % co          = 0._jprb
    profiles( j ) % ch4         = 0._jprb
    profiles( j ) % clw         = 0._jprb
    If( associated( profiles( j ) % aerosols ) ) profiles( j ) % aerosols = 0._jprb
    If( associated( profiles( j ) % cloud )    ) profiles( j ) % cloud    = 0._jprb
    If( associated( profiles( j ) % cfrac )    ) profiles( j ) % cfrac    = 0._jprb
    profiles( j ) % zenangle         = 0._jprb
    profiles( j ) % azangle          = 0._jprb
    profiles( j ) % sunzenangle      = 0._jprb
    profiles( j ) % sunazangle       = 0._jprb
    profiles( j ) % elevation        = 0._jprb
    profiles( j ) % latitude         = 0._jprb
    profiles( j ) % ctp              = 0._jprb
    profiles( j ) % cfraction        = 0._jprb
    profiles( j ) % s2m % t          = 0._jprb 
    profiles( j ) % s2m % q          = 0._jprb       
    profiles( j ) % s2m % o          = 0._jprb
    profiles( j ) % s2m % p          = 0._jprb 
    profiles( j ) % s2m % u          = 0._jprb 
    profiles( j ) % s2m % v          = 0._jprb 
    profiles( j ) % s2m % wfetc      = 0._jprb
    profiles( j ) % skin % t         = 0._jprb  
    profiles( j ) % skin % fastem    = 0._jprb
    profiles( j ) % ozone_Data   = .False.  
    profiles( j ) % co2_Data     = .False.  
    profiles( j ) % n2o_Data     = .False.  
    profiles( j ) % co_Data      = .False.  
    profiles( j ) % ch4_Data     = .False.  
    profiles( j ) % clw_Data     = .False.  
    profiles( j ) % cld_data     = .False.
    profiles( j ) % aer_data     = .False.
    profiles( j ) % idg          = -1_jpim
    profiles( j ) % ish          = -1_jpim
    profiles( j ) % addsolar     = .False.
    profiles( j ) % addrefrac    = .False.
    profiles( j ) % addaerosl    = .False.
    profiles( j ) % addwatrcl    = .False.
  EndDo

End Subroutine
