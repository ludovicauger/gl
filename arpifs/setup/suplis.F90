SUBROUTINE SUPLIS(KNSMIN,KNSMAX,KDGLX,P_DDSINTA,LDPNM,PNM,P_DDPNM,P_DDA,P_DDI)

#ifdef DOC

!**** *SUPLIS* - Interface for Legendre polynoms computation.

!      Purpose.
!      --------
!         Computes Legendre polynoms for a set of latitudes.
!         Real PNM(m,n) are stored for all latitudes, for n
!          between 0 and KNSMAX, for m between 0 and KNSMIN (if LDPNM=.T.).
!         Double precision DDPNM are stored for the last latitude only.
!         The address of the Legendre Polynomial PNM(n,m) is :
!            PNM(.,IRDEB(m)+KNSMAX-n)

!**    Interface.
!      ----------
!        *CALL* *SUPLIS(KNSMIN,KNSMAX,KDGLX,DDSINTA,LDPNM,
!                       PNM,DDPNM,DDA,DDI)

!      Explicit arguments
!      ------------------

!       KNSMIN     - lower troncature.                        (input)
!       KNSMAX     - upper troncature.                        (input)
!       KDGLX      - number of latitudes where Legendre
!                     polynoms have to be computed.           (input)
!       DDSINTA    - sinus of the latitudes where Legendre    (input)
!                     polynoms have to be computed.
!       LDPNM      - .T. : PNM is computed.
!                    .F. : PNM is not computed.               (input)
!       PNM        - Legendre polynoms (real compacted data). (output)
!       DDPNM      - Legendre polynoms for the last latitude
!                     KDGLX (double precision not compacted
!                     data).                                  (output)
!       DDA        - Double precision (SQRT(2n+1)).           (output)
!       DDI        - Double precision (n).                    (output)

!      Implicit arguments
!      ------------------

!      Method.
!      -------
!         See documentation.

!      Reference.
!      ----------

!      Externals.
!      ---------
!         Calls SUPOL.
!         Called by SUDIL and SUROT.

!      Author.
!      -------
!         K. YESSAD (METEO-FRANCE/CNRM/GMAP).

!      Modifications.
!      --------------
!         Original : JUNE 1993.
!         K. YESSAD (APRIL 1998): replace some integer multiplications by
!           double precision multiplications to avoid integer floating point
!           exception (> 2**31) when using high truncations ( KNSMAX > 640 ) 
!           and 32 bits integers.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND2  ,ONLY : JPRH

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMIN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGLX 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDSINTA(KDGLX) 
LOGICAL           ,INTENT(IN)    :: LDPNM 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNM(KDGLX,(KNSMIN+1)*(KNSMIN+2)/2+(KNSMAX-KNSMIN)*(KNSMIN+1)) 
REAL(KIND=JPRH)   ,INTENT(INOUT) :: P_DDPNM(0:KNSMAX,0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(INOUT) :: P_DDA(0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(INOUT) :: P_DDI(0:KNSMAX) 
!     INPUT:
!     OUTPUT:
REAL(KIND=JPRH) :: Z_DLC(0:KNSMAX,0:KNSMAX)
REAL(KIND=JPRH) :: Z_DLD(0:KNSMAX,0:KNSMAX)
REAL(KIND=JPRH) :: Z_DLE(0:KNSMAX,0:KNSMAX)
REAL(KIND=JPRH) :: Z_DLB(0:KNSMAX)
REAL(KIND=JPRH) :: Z_DLF(0:KNSMAX)
REAL(KIND=JPRH) :: Z_DLG(0:KNSMAX)
REAL(KIND=JPRH) :: Z_DLH(0:KNSMAX)
INTEGER(KIND=JPIM) :: IRDEB(0:KNSMIN)

INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(PNM)
INTEGER(KIND=JPIM), PARAMETER :: JPKD=KIND(P_DDPNM)

INTEGER(KIND=JPIM) :: IQUAD, JGL, JM, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "supol.intfb.h"

!     ------------------------------------------------------------------

!*        1. Initialisations.
!            ----------------

IF (LHOOK) CALL DR_HOOK('SUPLIS',0,ZHOOK_HANDLE)
IQUAD=1

IF (LDPNM) THEN
  DO JM=0,KNSMIN
    IRDEB(JM)=1+(KNSMAX+1)*(KNSMAX+2)/2-(KNSMAX+1-JM)*(KNSMAX+2-JM)/2
  ENDDO
ENDIF
!     ------------------------------------------------------------------

!*        2. Computes Legendre Polynomials.
!            ------------------------------

DO JN=3,KNSMAX
  DO JM=2,JN-1
    Z_DLC(JN,JM)=SQRT((REAL(2*JN+1,JPKD)*REAL(JN+JM-1,JPKD)*&
     & REAL(JN+JM-3,JPKD))&
     & /(REAL(2*JN-3,JPKD)*REAL(JN+JM,JPKD)*REAL(JN+JM-2,JPKD)))  
    Z_DLD(JN,JM)=SQRT((REAL(2*JN+1,JPKD)*REAL(JN+JM-1,JPKD)*&
     & REAL(JN-JM+1,JPKD))&
     & /(REAL(2*JN-1,JPKD)*REAL(JN+JM,JPKD)*REAL(JN+JM-2,JPKD)))  
    Z_DLE(JN,JM)=SQRT(REAL((2*JN+1)*(JN-JM),JPKD)/REAL((2*JN-1)*(JN+JM),JPKD))
  ENDDO
ENDDO

DO JN=1,KNSMAX
  P_DDA(JN)=SQRT(REAL(2*JN+1,JPKD))
  Z_DLB(JN)=SQRT(REAL(2*JN+1,JPKD)/REAL(JN*(JN+1),JPKD))
  Z_DLF(JN)=REAL(2*JN-1,JPKD)/REAL(JN,JPKD)
  Z_DLG(JN)=REAL(JN-1,JPKD)/REAL(JN,JPKD)
  Z_DLH(JN)=SQRT(REAL(2*JN+1,JPKD)/REAL(2*JN,JPKD))
  P_DDI(JN)=REAL(JN,JPKD)
ENDDO

DO JGL=1,KDGLX

  CALL SUPOL(KNSMAX,P_DDSINTA(JGL),P_DDPNM,P_DDA,Z_DLB,Z_DLC,Z_DLD,Z_DLE,Z_DLF,Z_DLG,Z_DLH,P_DDI)

  IF (LDPNM) THEN
    DO JM=0,KNSMIN
      DO JN=JM,KNSMAX
        PNM(JGL,IRDEB(JM)+KNSMAX-JN)=REAL(P_DDPNM(JM,JN),JPKS)
      ENDDO
    ENDDO
  ENDIF

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUPLIS',1,ZHOOK_HANDLE)
END SUBROUTINE SUPLIS

