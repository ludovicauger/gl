SUBROUTINE GPRCP(KPROMA,KSTART,KPROF,KFLEV,PQ,PQI,PQL,PQR,PQS,PQG,PCP,PR,PKAP)

!**** *GPRCP* - Computes Cp, R and R/Cp from Q

!     Purpose.
!     --------
!           COMPUTES CP AND R  AND R/CP FROM Q

!**   Interface.
!     ----------
!        *CALL* *GPRCP(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA               - dimensioning.
!          KSTART               - start of work.
!          KPROF                - depth of work.
!          KFLEV                - number of layers.
!          PQ(KPROMA,KFLEV)     - specific humidity.
!          PQI(KPROMA,KFLEV)    - ice.
!          PQL(KPROMA,KFLEV)    - liquid water.
!          PQR(KPROMA,KFLEV)    - rain.
!          PQS(KPROMA,KFLEV)    - snow.
!          PQG(KPROMA,KFLEV)    - graupel.

!        OUTPUT:
!          PCP(KPROMA,KFLEV)    - CP
!          PR(KPROMA,KFLEV)     - R
!          PKAP(KPROMA,KFLEV)   - KAPPA

!        Implicit arguments :  Physical constants from YOMCST
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!        Modified by E.Bazile 94-05-13 (Liquid Water and Ice)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified by Y.Seity  04-02-13 (Rain, Snow and Graupel)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RD       ,RV       ,RCPD     ,RCPV     ,RCW      ,RCS
USE YOM_YGFL , ONLY : YL, YI, YR, YS, YG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQS(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQG(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKAP(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JLON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPRCP',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTES R AND CP AND KAPPA.
!              ----------------------------

DO JLEV=1,KFLEV
  IF (YL%LACTIVE.AND.YI%LACTIVE.AND.YR%LACTIVE.AND.YS%LACTIVE.AND.YG%LACTIVE) &
   & THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) =RD*(1.0_JPRB-PQ(JLON,JLEV)-PQL(JLON,JLEV)-PQI(JLON,JLEV)&
       & -PQR(JLON,JLEV)-PQS(JLON,JLEV)-PQG(JLON,JLEV))&
       & +RV*PQ(JLON,JLEV)  
      PCP(JLON,JLEV)=RCPD*(1.0_JPRB-PQ(JLON,JLEV)-PQL(JLON,JLEV)-PQI(JLON,JLEV)&
       & -PQR(JLON,JLEV)-PQS(JLON,JLEV)-PQG(JLON,JLEV))&
       & +RCPV*PQ(JLON,JLEV) &
       & +RCW*(PQL(JLON,JLEV)+PQR(JLON,JLEV)) &
       & +RCS*(PQI(JLON,JLEV)+PQS(JLON,JLEV)+PQG(JLON,JLEV))  
      PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP(JLON,JLEV)
    ENDDO
  ELSEIF (YL%LACTIVE.AND.YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) =RD*(1.0_JPRB-PQ(JLON,JLEV)-PQL(JLON,JLEV)-PQI(JLON,JLEV))&
       & +RV*PQ(JLON,JLEV)  
      PCP(JLON,JLEV)=&
       & RCPD*(1.0_JPRB-PQ(JLON,JLEV)-PQL(JLON,JLEV)-PQI(JLON,JLEV))&
       & +RCPV*PQ(JLON,JLEV) + RCW*PQL(JLON,JLEV) &
       & +RCS*PQI(JLON,JLEV)  
      PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP(JLON,JLEV)
    ENDDO
  ELSEIF(YL%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) =RD*(1.0_JPRB-PQ(JLON,JLEV)-PQL(JLON,JLEV))&
       & +RV*PQ(JLON,JLEV)  
      PCP(JLON,JLEV)=RCPD*(1.0_JPRB-PQ(JLON,JLEV)-PQL(JLON,JLEV))&
       & +RCPV*PQ(JLON,JLEV) + RCW*PQL(JLON,JLEV)  
      PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP(JLON,JLEV)
    ENDDO
  ELSEIF(YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) =RD*(1.0_JPRB-PQ(JLON,JLEV)-PQI(JLON,JLEV))&
       & + RV*PQ(JLON,JLEV)  
      PCP(JLON,JLEV)=RCPD*(1.0_JPRB-PQ(JLON,JLEV)-PQI(JLON,JLEV)) &
       & +RCPV*PQ(JLON,JLEV) + RCS*PQI(JLON,JLEV)  
      PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP(JLON,JLEV)
    ENDDO
  ELSE
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) =  RD*(1.0_JPRB-PQ(JLON,JLEV))+ RV*PQ(JLON,JLEV)
      PCP(JLON,JLEV)=RCPD*(1.0_JPRB-PQ(JLON,JLEV))+RCPV*PQ(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP(JLON,JLEV)
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPRCP',1,ZHOOK_HANDLE)
END SUBROUTINE GPRCP
