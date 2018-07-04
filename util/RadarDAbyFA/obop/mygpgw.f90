SUBROUTINE MYGPGW(KFLEV,VVI,VVIF,VD,PW,PLNPR,PALPH)

use mod_kons, only : JPIM,JPRB

IMPLICIT NONE

INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV 
REAL(KIND=jprb)   ,INTENT(INOUT) :: VVI(0:KFLEV)
REAL(KIND=jprb)   ,INTENT(OUT)   :: VVIF(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: VD(KFLEV)
REAL(KIND=jprb)   ,INTENT(IN)    :: PW(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PLNPR(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PALPH(KFLEV) 

INTEGER(KIND=jpim) :: JLEV

!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF AND FULL LEVEL VERTICAL VELOCITY 
!              -------------------------------------------------

DO JLEV=KFLEV,1,-1
    VVI(JLEV-1)=VVI(JLEV)&
     & + PW(JLEV)*VD(JLEV)*PLNPR(JLEV)  

    VVIF(JLEV) =VVI(JLEV)&
     & + PALPH(JLEV)*PW(JLEV)*VD(JLEV)  
ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE MYGPGW

