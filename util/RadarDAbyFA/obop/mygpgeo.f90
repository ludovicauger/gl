SUBROUTINE MYGPGEO(KFLEV,PHI,PHIF,PT,PR,PLNPR,PALPH)

!**** *GPGEO* - Computes half and full level geopotential height "gz".

!**   Interface.
!     ----------
!        *CALL* *GPGEO(...)

!        Explicit arguments :
!        --------------------
!          KPROMA : horizontal dimensioning                          (input)
!          KSTART : start of work                                    (input)
!          KPROF  : depth of work                                    (input)
!          KFLEV  : number of levels                                 (input)
!          PHI    : geopotential height "gz" at interlayers          (output)
!          PHIF   : geopotential height "gz" at layers               (output)
!          PT     : temperature at layers                            (input)
!          PR     : "R" at layers for hydrostatic model              (input)
!                    "(prehyd/pre) R" at layers for NH model
!          PLNPR  : term "delta" on layers                           (input)
!                   (= logarithm of ratio of pressure if "ndlnpr=0")
!          PALPH  : term "alpha" on layers                           (input)

!     ------------------------------------------------------------------

use mod_kons, only : JPIM,JPRB

IMPLICIT NONE

INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV 
REAL(KIND=jprb)   ,INTENT(INOUT) :: PHI(0:KFLEV)
REAL(KIND=jprb)   ,INTENT(OUT)   :: PHIF(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PT(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PR(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PLNPR(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PALPH(KFLEV) 

INTEGER(KIND=jpim) :: JLEV

!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF AND FULL LEVEL GEOPOTENTIAL HEIGHT.
!              -------------------------------------------------

DO JLEV=KFLEV,1,-1
    PHI(JLEV-1)=PHI(JLEV)&
     & +PR(JLEV)*PT(JLEV)*PLNPR(JLEV)  

    PHIF(JLEV) =PHI(JLEV)&
     & +PALPH(JLEV)*PR(JLEV)*PT(JLEV)  
ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE MYGPGEO

