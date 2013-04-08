SUBROUTINE SUPLIC(KNSMIN,KNSMAX,KDGLX,LDF,PDDSINTA,PDDX,PDDY,PNM)

!**** *SUPLIC* - Interface for Legendre polynomials computation.
!                Optimised version of SUPLIS.

!      Purpose.
!      --------
!         Computes Legendre polynomials for a set of latitudes.
!         Real PNM(m,n) are stored for all latitudes, for n
!          between 0 and KNSMAX, for m between 0 and KNSMIN.
!         The address of the Legendre Polynomial PNM(n,m) is :
!            PNM(.,IRDEB(m)+KNSMAX-n)

!**    Interface.
!      ----------
!        *CALL* *SUPLIC(...)

!      Explicit arguments
!      ------------------

!       KNSMIN     - lower truncation.                                         (input)
!       KNSMAX     - upper truncation.                                         (input)
!       KDGLX      - number of latitudes where Legendre                        (input)
!                    polynomials have to be computed.
!       LDF        - computes quantities which do not depend on jgl            (input)
!       PDDSINTA   - sinus of the latitudes where Legendre                     (input)
!                    polynomials have to be computed.
!       PDDX       - some (0:KNSMAX) quantities (not jgl-dependent)            (in/out if LDF=T/F)
!       PDDY       - some (0:KNSMAX,0:KNSMAX) quantities (not jgl-dependent)   (in/out if LDF=T/F)
!       PNM        - Legendre polynomials (real compacted data).               (output)

!      Implicit arguments
!      ------------------

!      Method.
!      -------
!         See documentation.

!      Reference.
!      ----------

!      Externals.
!      ---------
!         Calls SUPOL35.
!         Called by SUDIL.

!      Author.
!      -------
!         K. YESSAD (METEO-FRANCE/CNRM/GMAP).
!         Original : MARCH 2013, after SUPLIS.

!      Modifications.
!      --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARKIND2  ,ONLY : JPRH
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMIN
INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMAX
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGLX
LOGICAL           ,INTENT(IN)    :: LDF
REAL(KIND=JPRH)   ,INTENT(IN)    :: PDDSINTA(KDGLX)
REAL(KIND=JPRH)   ,INTENT(INOUT) :: PDDX(0:KNSMAX,6)
REAL(KIND=JPRH)   ,INTENT(INOUT) :: PDDY(0:KNSMAX,0:KNSMAX,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNM(KDGLX,(KNSMIN+1)*(KNSMIN+2)/2+(KNSMAX-KNSMIN)*(KNSMIN+1)) 

!     ------------------------------------------------------------------

REAL(KIND=JPRH) :: ZDDPNM(0:KNSMAX,0:KNSMAX)
INTEGER(KIND=JPIM) :: IRDEB(0:KNSMIN)

INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(PNM)
INTEGER(KIND=JPIM), PARAMETER :: JPKD=KIND(ZDDPNM)
INTEGER(KIND=JPIM) :: JGL, JM, JN

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "supol35.h"
END INTERFACE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPLIC',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*        1. Initialisations.
!            ----------------

DO JM=0,KNSMIN
  IRDEB(JM)=1+(KNSMAX+1)*(KNSMAX+2)/2-(KNSMAX+1-JM)*(KNSMAX+2-JM)/2
ENDDO

IF (LDF) THEN
  DO JN=3,KNSMAX
    DO JM=2,JN-1
      PDDY(JM,JN,1)=SQRT((REAL(2*JN+1,JPKD)*REAL(JN+JM-1,JPKD)*&
       & REAL(JN+JM-3,JPKD))&
       & /(REAL(2*JN-3,JPKD)*REAL(JN+JM,JPKD)*REAL(JN+JM-2,JPKD)))  
      PDDY(JM,JN,2)=SQRT((REAL(2*JN+1,JPKD)*REAL(JN+JM-1,JPKD)*&
       & REAL(JN-JM+1,JPKD))&
       & /(REAL(2*JN-1,JPKD)*REAL(JN+JM,JPKD)*REAL(JN+JM-2,JPKD)))  
      PDDY(JM,JN,3)=SQRT(REAL((2*JN+1)*(JN-JM),JPKD)/REAL((2*JN-1)*(JN+JM),JPKD))
    ENDDO
  ENDDO

  DO JN=1,KNSMAX
    PDDX(JN,1)=SQRT(REAL(2*JN+1,JPKD))
    PDDX(JN,2)=SQRT(REAL(2*JN+1,JPKD)/REAL(JN*(JN+1),JPKD))
    PDDX(JN,3)=REAL(2*JN-1,JPKD)/REAL(JN,JPKD)
    PDDX(JN,4)=REAL(JN-1,JPKD)/REAL(JN,JPKD)
    PDDX(JN,5)=SQRT(REAL(2*JN+1,JPKD)/REAL(2*JN,JPKD))
    PDDX(JN,6)=REAL(JN,JPKD)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*        2. Computes Legendre Polynomials.
!            ------------------------------

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JGL)
DO JGL=1,KDGLX
  CALL SUPOL35(KNSMAX,PDDSINTA(JGL),ZDDPNM,PDDX(:,1),PDDX(:,2), &
   & PDDY(:,:,1),PDDY(:,:,2),PDDY(:,:,3),PDDX(:,3),PDDX(:,4),PDDX(:,5),PDDX(:,6))
  DO JM=0,KNSMIN
    DO JN=JM,KNSMAX
      PNM(JGL,IRDEB(JM)+KNSMAX-JN)=REAL(ZDDPNM(JM,JN),JPKS)
    ENDDO
  ENDDO
ENDDO
!$OMP END PARALLEL DO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPLIC',1,ZHOOK_HANDLE)
END SUBROUTINE SUPLIC
