SUBROUTINE MYGPRCP1(KFLEV,PQ,PQI,PQL,PQR,PQS,PQG,PCP,PR,PKAP)

!**** *GPRCP* - Computes Cp, R and R/Cp from Q

!     Purpose.
!     --------
!           COMPUTES CP AND R  AND R/CP FROM Q

use mod_kons, only: JPIM,JPRB, RCPD, RCPV, RCS, RCW, RD, RV, &
      & LQLACTIVE, ICELACTIVE, RAINLACTIVE, SNOWLACTIVE, GRAUPELLACTIVE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV 
REAL(KIND=jprb)   ,INTENT(IN)    :: PQ(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PQI(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PQL(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PQR(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PQS(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PQG(KFLEV) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PCP(KFLEV) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PR(KFLEV) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PKAP(KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=jpim) :: JLEV

!     ------------------------------------------------------------------

!*       1.    COMPUTES R AND CP AND KAPPA.
!              ----------------------------

DO JLEV=1,KFLEV
  IF (LQLACTIVE.AND.ICELACTIVE.AND.RAINLACTIVE.AND.SNOWLACTIVE.AND.GRAUPELLACTIVE) &
   & THEN
      PR(JLEV) =RD*(1.0_jprb-PQ(JLEV)-PQL(JLEV)-PQI(JLEV)&
       & -PQR(JLEV)-PQS(JLEV)-PQG(JLEV))&
       & +RV*PQ(JLEV)  
      PCP(JLEV)=RCPD*(1.0_jprb-PQ(JLEV)-PQL(JLEV)-PQI(JLEV)&
       & -PQR(JLEV)-PQS(JLEV)-PQG(JLEV))&
       & +RCPV*PQ(JLEV) &
       & +RCW*(PQL(JLEV)+PQR(JLEV)) &
       & +RCS*(PQI(JLEV)+PQS(JLEV)+PQG(JLEV))  
      PKAP(JLEV)=PR(JLEV)/PCP(JLEV)
  ELSEIF (LQLACTIVE.AND.ICELACTIVE) THEN
      PR(JLEV) =RD*(1.0_jprb-PQ(JLEV)-PQL(JLEV)-PQI(JLEV))&
       & +RV*PQ(JLEV)  
      PCP(JLEV)=&
       & RCPD*(1.0_jprb-PQ(JLEV)-PQL(JLEV)-PQI(JLEV))&
       & +RCPV*PQ(JLEV) + RCW*PQL(JLEV) &
       & +RCS*PQI(JLEV)  
      PKAP(JLEV)=PR(JLEV)/PCP(JLEV)
  ELSEIF(LQLACTIVE) THEN
      PR(JLEV) =RD*(1.0_jprb-PQ(JLEV)-PQL(JLEV))&
       & +RV*PQ(JLEV)  
      PCP(JLEV)=RCPD*(1.0_jprb-PQ(JLEV)-PQL(JLEV))&
       & +RCPV*PQ(JLEV) + RCW*PQL(JLEV)  
      PKAP(JLEV)=PR(JLEV)/PCP(JLEV)
  ELSEIF(ICELACTIVE) THEN
      PR(JLEV) =RD*(1.0_jprb-PQ(JLEV)-PQI(JLEV))&
       & + RV*PQ(JLEV)  
      PCP(JLEV)=RCPD*(1.0_jprb-PQ(JLEV)-PQI(JLEV)) &
       & +RCPV*PQ(JLEV) + RCS*PQI(JLEV)  
      PKAP(JLEV)=PR(JLEV)/PCP(JLEV)
  ELSE
      PR(JLEV) =  RD*(1.0_jprb-PQ(JLEV))+ RV*PQ(JLEV)
      PCP(JLEV)=RCPD*(1.0_jprb-PQ(JLEV))+RCPV*PQ(JLEV)
      PKAP(JLEV)=PR(JLEV)/PCP(JLEV)
  ENDIF
ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE MYGPRCP1
