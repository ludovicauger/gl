SUBROUTINE MYGPRCP2(KFLEV,PQ,PCP,PR,PKAP)

!**** *GPRCP* - Computes Cp, R and R/Cp from Q

!     Purpose.
!     --------
!           COMPUTES CP AND R  AND R/CP FROM Q

use mod_kons, only: JPIM,JPRB, RCPD, RCPV, RD, RV

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV 
REAL(KIND=jprb)   ,INTENT(IN)    :: PQ(KFLEV) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PCP(KFLEV) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PR(KFLEV) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PKAP(KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=jpim) :: JLEV

!     ------------------------------------------------------------------

!*       1.    COMPUTES R AND CP AND KAPPA.
!              ----------------------------

DO JLEV=1,KFLEV
      PR(JLEV) =  RD*(1.0_jprb-PQ(JLEV))+ RV*PQ(JLEV)
      PCP(JLEV)=RCPD*(1.0_jprb-PQ(JLEV))+RCPV*PQ(JLEV)
      PKAP(JLEV)=PR(JLEV)/PCP(JLEV)
ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE MYGPRCP2
