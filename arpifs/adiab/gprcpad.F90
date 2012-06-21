SUBROUTINE GPRCPAD(KPROMA,KSTART,KPROF,KFLEV,PQ,PQI,PQL,PQR,PQS,PQG,&
 & PCP,PR,PKAP,PCP5,PR5)  

!**** *GPRCPAD* - Computes Cp, R and R/Cp from Q, adjoint

!     Purpose.
!     --------
!           COMPUTES CP AND R  AND R/CP FROM Q

!**   Interface.
!     ----------
!        *CALL* *GPRCPAD(..)*

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA               - dimensioning.
!          KSTART               - start of work.
!          KPROF                - depth of work.
!          KFLEV                - number of layers.

!        INPUT/OUTPUT:
!          PQ(KPROMA,KFLEV)     - specific humidity.
!          PQI(KPROMA,KFLEV)    - ice.
!          PQL(KPROMA,KFLEV)    - liquid water.
!          PCP(KPROMA,KFLEV)    - CP
!          PR(KPROMA,KFLEV)     - R

!        OUTPUT:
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
!        E.BAZILE : 94-05-27 : Liquid Water and Ice
!        J.N Thepaut: 94-09-14 . rewriting.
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQS(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQG(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR5(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JLON
REAL(KIND=JPRB) :: ZPCP_R5,ZPCP_R2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPRCPAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTES R AND CP AND KAPPA.
!              ----------------------------

DO JLEV=1,KFLEV
  IF (YL%LACTIVE.AND.YI%LACTIVE.AND.YR%LACTIVE.AND.YS%LACTIVE.AND.YG%LACTIVE) &
   & THEN
    DO JLON=KSTART,KPROF
      ZPCP_R5=1.0_JPRB/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
      PR(JLON,JLEV)=PR(JLON,JLEV)+PKAP(JLON,JLEV)*ZPCP_R5
      PCP(JLON,JLEV)=PCP(JLON,JLEV)-&
       & (PR5(JLON,JLEV)*ZPCP_R2)*PKAP(JLON,JLEV)  
      PKAP(JLON,JLEV)=0.0_JPRB
      PQI(JLON,JLEV)=PQI(JLON,JLEV)+(RCS-RCPD)*PCP(JLON,JLEV)
      PQI(JLON,JLEV)=PQI(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQS(JLON,JLEV)=PQS(JLON,JLEV)+(RCS-RCPD)*PCP(JLON,JLEV)
      PQS(JLON,JLEV)=PQS(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQG(JLON,JLEV)=PQG(JLON,JLEV)+(RCS-RCPD)*PCP(JLON,JLEV)
      PQG(JLON,JLEV)=PQG(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQL(JLON,JLEV)=PQL(JLON,JLEV)+(RCW-RCPD)*PCP(JLON,JLEV)
      PQL(JLON,JLEV)=PQL(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQR(JLON,JLEV)=PQR(JLON,JLEV)+(RCW-RCPD)*PCP(JLON,JLEV)
      PQR(JLON,JLEV)=PQR(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQ(JLON,JLEV) =PQ(JLON,JLEV)+(RCPV-RCPD)*PCP(JLON,JLEV)
      PCP(JLON,JLEV)=0.0_JPRB
      PQ(JLON,JLEV)=PQ(JLON,JLEV)+(RV-RD)*PR(JLON,JLEV)
    ENDDO
  ELSEIF (YL%LACTIVE.AND.YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      ZPCP_R5=1.0_JPRB/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
      PR(JLON,JLEV)=PR(JLON,JLEV)+PKAP(JLON,JLEV)*ZPCP_R5
      PCP(JLON,JLEV)=PCP(JLON,JLEV)-&
       & (PR5(JLON,JLEV)*ZPCP_R2)*PKAP(JLON,JLEV)  
      PKAP(JLON,JLEV)=0.0_JPRB
      PQI(JLON,JLEV)=PQI(JLON,JLEV)+(RCS-RCPD)*PCP(JLON,JLEV)
      PQI(JLON,JLEV)=PQI(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQL(JLON,JLEV)=PQL(JLON,JLEV)+(RCW-RCPD)*PCP(JLON,JLEV)
      PQL(JLON,JLEV)=PQL(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQ(JLON,JLEV) =PQ(JLON,JLEV)+(RCPV-RCPD)*PCP(JLON,JLEV)
      PCP(JLON,JLEV)=0.0_JPRB
      PQ(JLON,JLEV)=PQ(JLON,JLEV)+(RV-RD)*PR(JLON,JLEV)
      PR(JLON,JLEV)=0.0_JPRB
    ENDDO
  ELSEIF(YL%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      ZPCP_R5=1.0_JPRB/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
      PR(JLON,JLEV)=PR(JLON,JLEV)+PKAP(JLON,JLEV)*ZPCP_R5
      PCP(JLON,JLEV)=PCP(JLON,JLEV)-&
       & (PR5(JLON,JLEV)*ZPCP_R2)*PKAP(JLON,JLEV)  
      PKAP(JLON,JLEV)=0.0_JPRB
      PQL(JLON,JLEV)=PQL(JLON,JLEV)+(RCW-RCPD)*PCP(JLON,JLEV)
      PQL(JLON,JLEV)=PQL(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQ(JLON,JLEV) =PQ(JLON,JLEV)+(RCPV-RCPD)*PCP(JLON,JLEV)
      PCP(JLON,JLEV)=0.0_JPRB
      PQ(JLON,JLEV)=PQ(JLON,JLEV)+(RV-RD)*PR(JLON,JLEV)
      PR(JLON,JLEV)=0.0_JPRB
    ENDDO
  ELSEIF(YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      ZPCP_R5=1.0_JPRB/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
      PR(JLON,JLEV)=PR(JLON,JLEV)+PKAP(JLON,JLEV)*ZPCP_R5
      PCP(JLON,JLEV)=PCP(JLON,JLEV)-&
       & (PR5(JLON,JLEV)*ZPCP_R2)*PKAP(JLON,JLEV)  
      PKAP(JLON,JLEV)=0.0_JPRB
      PQI(JLON,JLEV)=PQI(JLON,JLEV)+(RCS-RCPD)*PCP(JLON,JLEV)
      PQI(JLON,JLEV)=PQI(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQ(JLON,JLEV) =PQ(JLON,JLEV)+(RCPV-RCPD)*PCP(JLON,JLEV)
      PCP(JLON,JLEV)=0.0_JPRB
      PQ(JLON,JLEV)=PQ(JLON,JLEV)+(RV-RD)*PR(JLON,JLEV)
      PR(JLON,JLEV)=0.0_JPRB
    ENDDO
  ELSE
    DO JLON=KSTART,KPROF
      ZPCP_R5=1.0_JPRB/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
      PR(JLON,JLEV)=PR(JLON,JLEV)+PKAP(JLON,JLEV)*ZPCP_R5
      PCP(JLON,JLEV)=PCP(JLON,JLEV)-&
       & (PR5(JLON,JLEV)*ZPCP_R2)*PKAP(JLON,JLEV)  
      PKAP(JLON,JLEV)=0.0_JPRB
      PQ(JLON,JLEV) =PQ(JLON,JLEV)+(RCPV-RCPD)*PCP(JLON,JLEV)
      PCP(JLON,JLEV)=0.0_JPRB
      PQ(JLON,JLEV)=PQ(JLON,JLEV)+(RV-RD)*PR(JLON,JLEV)
      PR(JLON,JLEV)=0.0_JPRB
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPRCPAD',1,ZHOOK_HANDLE)
END SUBROUTINE GPRCPAD

