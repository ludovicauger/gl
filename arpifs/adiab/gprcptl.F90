SUBROUTINE GPRCPTL(KPROMA,KSTART,KPROF,KFLEV,PQ,PQI,PQL,PQR,PQS,PQG,PCP,&
 & PR,PKAP,PCP5,PR5)  

!**** *GPRCPTL* - Computes Cp, R and R/Cp from Q, tangent linear

!     Purpose.
!     --------
!           COMPUTES CP AND R  AND R/CP FROM Q

!**   Interface.
!     ----------
!        *CALL* *GPRCPTL(...)*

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

!        INPUT (trajectory):
!          PCP5(KPROMA,KFLEV)   - CP (trajectory)
!          PR5(KPROMA,KFLEV)    - R (trajectory)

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
!        J.N Thepaut: 92-04-08 . loop indexes (IO scheme)
!        E.Bazile : 94-05-19 : Liquid Water and Ice.
!        Y.Seity : 04-02-18 : add rain, graupel and snow 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR5(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JLON
REAL(KIND=JPRB) :: ZPCP_R5,ZPCP_R2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPRCPTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTES R AND CP AND KAPPA.
!              ----------------------------

DO JLEV=1,KFLEV
  IF (YL%LACTIVE.AND.YI%LACTIVE.AND.YR%LACTIVE.AND.YS%LACTIVE.AND.YG%LACTIVE) &
   & THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) = -RD*(PQ(JLON,JLEV)+PQL(JLON,JLEV)+PQI(JLON,JLEV)+&
       & PQR(JLON,JLEV)+PQS(JLON,JLEV)+PQG(JLON,JLEV)) &
       & +  RV*PQ(JLON,JLEV)  
      PCP(JLON,JLEV)=-RCPD*(PQ(JLON,JLEV)+PQL(JLON,JLEV)+PQI(JLON,JLEV)+ &
       & PQR(JLON,JLEV)+PQS(JLON,JLEV)+PQG(JLON,JLEV)) &
       & +RCPV*PQ(JLON,JLEV)+RCW*(PQL(JLON,JLEV)+PQR(JLON,JLEV))&
       & +RCS*(PQI(JLON,JLEV)+PQS(JLON,JLEV)+PQG(JLON,JLEV))  
      ZPCP_R5=1.0_JPRB/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
!     PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP5(JLON,JLEV)&
!      &- (PR5(JLON,JLEV)/PCP5(JLON,JLEV)**2)*PCP(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)*ZPCP_R5 &
       & -PR5(JLON,JLEV)*ZPCP_R2*PCP(JLON,JLEV)  
    ENDDO
  ELSEIF (YL%LACTIVE.AND.YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) = -RD*(PQ(JLON,JLEV)+PQL(JLON,JLEV)+PQI(JLON,JLEV)) &
       & +  RV*PQ(JLON,JLEV)  
      PCP(JLON,JLEV)=-RCPD*(PQ(JLON,JLEV)+PQL(JLON,JLEV)+PQI(JLON,JLEV)) &
       & +RCPV*PQ(JLON,JLEV)+RCW*PQL(JLON,JLEV)+RCS*PQI(JLON,JLEV)  
      ZPCP_R5=1.0_JPRB/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
!     PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP5(JLON,JLEV)&
!      &- (PR5(JLON,JLEV)/PCP5(JLON,JLEV)**2)*PCP(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)*ZPCP_R5 &
       & -PR5(JLON,JLEV)*ZPCP_R2*PCP(JLON,JLEV)  
    ENDDO
  ELSEIF(YL%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) = -RD*(PQ(JLON,JLEV)+PQL(JLON,JLEV)) &
       & +  RV*PQ(JLON,JLEV)  
      PCP(JLON,JLEV)=-RCPD*(PQ(JLON,JLEV)+PQL(JLON,JLEV)) &
       & +RCPV*PQ(JLON,JLEV)+RCW*PQL(JLON,JLEV)  
      ZPCP_R5=1.0_JPRB/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
!     PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP5(JLON,JLEV)&
!      &- (PR5(JLON,JLEV)/PCP5(JLON,JLEV)**2)*PCP(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)*ZPCP_R5 &
       & -PR5(JLON,JLEV)*ZPCP_R2*PCP(JLON,JLEV)  
    ENDDO
  ELSEIF(YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) = -RD*(PQ(JLON,JLEV)+PQI(JLON,JLEV)) &
       & +  RV*PQ(JLON,JLEV)  
      PCP(JLON,JLEV)=-RCPD*(PQ(JLON,JLEV)+PQI(JLON,JLEV)) &
       & +RCPV*PQ(JLON,JLEV)+RCS*PQI(JLON,JLEV)  
      ZPCP_R5=1.0_JPRB/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
!     PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP5(JLON,JLEV)&
!      &- (PR5(JLON,JLEV)/PCP5(JLON,JLEV)**2)*PCP(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)*ZPCP_R5 &
       & -PR5(JLON,JLEV)*ZPCP_R2*PCP(JLON,JLEV)  
    ENDDO
  ELSE
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) = -RD*PQ(JLON,JLEV)+  RV*PQ(JLON,JLEV)
      PCP(JLON,JLEV)=-RCPD*PQ(JLON,JLEV)+RCPV*PQ(JLON,JLEV)
      ZPCP_R5=1.0_JPRB/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
!     PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP5(JLON,JLEV)&
!      &- (PR5(JLON,JLEV)/PCP5(JLON,JLEV)**2)*PCP(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)*ZPCP_R5 &
       & -PR5(JLON,JLEV)*ZPCP_R2*PCP(JLON,JLEV)  
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPRCPTL',1,ZHOOK_HANDLE)
END SUBROUTINE GPRCPTL

