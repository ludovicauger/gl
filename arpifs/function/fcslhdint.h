!*  PROFILE OF THE WEIGHT FUNCTION OF THE SMOOTHER
!   (This adjustment to the linear interpolator ensures
!    the diffusive properties of S-L interpolator even
!    for the points close to the model grid.)
!
!   The weight is given as X**3 function equal to 1. at
!   the grid and 0. at the points with the distance from
!   model grid bigger or equal than ZEPSILON

REAL_B :: GAMMAPROF1
REAL_B :: ZZLALO1
GAMMAPROF1(ZZLALO1) = &
   & MAX(_ZERO_,(ZEPSILON*(ALPHINT-ZZLALO1))**3._JPRB)

!     ------------------------------------------------------------------

REAL_B :: GAMMAPROF2
REAL_B :: ZZLALO2
GAMMAPROF2(ZZLALO2) = &
   & MAX(_ZERO_,(ZEPSILON*(ZZLALO2-_ONE_+ALPHINT))**3._JPRB)

!     ------------------------------------------------------------------

REAL_B :: GAMMAPROF
REAL_B :: ZZLALO
GAMMAPROF(ZZLALO) = &
   & ANINT(_ONE_ - ZZLALO) * GAMMAPROF1(ZZLALO) + &
   & ANINT(        ZZLALO) * GAMMAPROF2(ZZLALO)
