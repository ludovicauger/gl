MODULE modd_wp
  !! necessary for compiling Gelato, but not included in LIB/GELATO for reasons relevant to 
  !! Gelato build process
#ifdef PARKIND1_SINGLE
INTEGER, PUBLIC, PARAMETER ::   wp = SELECTED_REAL_KIND( 6, 37)   !: single precision (real 4)
#else
INTEGER, PUBLIC, PARAMETER ::   wp = SELECTED_REAL_KIND(12,307)   !: double precision (real 8)
#endif

END MODULE modd_wp
