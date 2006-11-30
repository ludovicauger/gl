SUBROUTINE JBVCOORD_INTERPOLATE (CDCONF,KNUMB,KSTGLO,&
 & PVORT0,PDIVT0,PHGTT0,PQT0,PO3T0,PSPT0,&
 & PVORT1,PDIVT1,PHGTT1,PQT1,PO3T1,PSPT1)  

!      JBVCOORD_INTERPOLATE - Interpolation to and from Jb vertical levels

!     Arguments :
!     -----------
!     Input:
!       CDCONF     - M=> FROM Jb vertical levels TO model levels
!                    N=> FROM model levels TO Jb vertical levels
!       KNUMB - number of elements for which computations
!               are performed (used in message passing version)
!       KSTGLO - global offset

!     Input:
!       PVORT0 - vorticity
!       PDIVT0 - divergence
!       PHGT0  - temperature
!       PQT0   - specific humidity
!       PO3T0  - ozone

!     Output:
!       PVORT1 - vorticity
!       PDIVT1 - divergence
!       PHGT1  - temperature
!       PQT1   - specific humidity
!       PO3T1  - ozone

!     Author:  M. Fisher    *ECMWF*
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 2000-03-09.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMFCEB  , ONLY : GPBUF_JBVCOORD
USE YOM_YGFL , ONLY : YO3

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHGTT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PO3T0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVORT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHGTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO3T1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPT1(NPROMA) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, IENDC, IPCT, IST, ISTC, IDIRECTION
REAL(KIND=JPRB) :: Z_LEVEL(NPROMA,NFLEVG,2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "sc2rdg.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCOORD_INTERPOLATE',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (CDCONF=='M') THEN
  IDIRECTION=1
ELSEIF (CDCONF=='N') THEN
  IDIRECTION=2
ELSE
  CALL ABOR1 ('BAD CDCONF IN JBVCOORD_INTERPOLATE')
ENDIF

IST   = 1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMB
IPCT  = 1

!       Read the fractional level numbers from the buffer

CALL SC2RDG(GPBUF_JBVCOORD,IPCT,KSTGLO,ISTC,IENDC,Z_LEVEL)

!       Interpolate

CALL TE_INTERP (PVORT0,PVORT1)
CALL TE_INTERP (PDIVT0,PDIVT1)
CALL TE_INTERP (PHGTT0,PHGTT1)

! == this part must probably be updated with a loop on 'jgfl' ==
! == quid in a dry model ??? ===================================
CALL TE_INTERP (PQT0  ,PQT1  )
IF (YO3%LSP) CALL TE_INTERP (PO3T0,PO3T1)
! ==============================================================

PSPT1(IST:IEND) = PSPT0(IST:IEND)

IF (LHOOK) CALL DR_HOOK('JBVCOORD_INTERPOLATE',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CONTAINS
SUBROUTINE TE_INTERP (PIN,POUT)

REAL(KIND=JPRB), INTENT(IN)  :: PIN (NPROMA,NFLEVG)
REAL(KIND=JPRB), INTENT(OUT) :: POUT(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZALPHA
INTEGER(KIND=JPIM) :: JROF, JLEV, IABOVE, IBELOW
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('JBVCOORD_INTERPOLATE:TE_INTERP',0,ZHOOK_HANDLE)
DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    IABOVE = MAX(INT(Z_LEVEL(JROF,JLEV,IDIRECTION)),1)
    IBELOW = MIN(IABOVE+1,NFLEVG)
    ZALPHA = Z_LEVEL(JROF,JLEV,IDIRECTION) - REAL(IABOVE,JPRB)

    IF (IABOVE == 1 .OR. IBELOW == NFLEVG) THEN
!---        linear interpolation
      POUT(JROF,JLEV) =    ZALPHA     *PIN(JROF,IBELOW) &
       & +(1.0_JPRB-ZALPHA)*PIN(JROF,IABOVE)  
    ELSE
!---        fit a cubic to the nearest 4 points
      POUT(JROF,JLEV) = &
       & - ZALPHA * (ZALPHA-1.0_JPRB) * (ZALPHA-2.0_JPRB) &
       & * PIN(JROF,IABOVE-1) / 6.0_JPRB &
       & + (ZALPHA+1.0_JPRB) * (ZALPHA-1.0_JPRB) * (ZALPHA-2.0_JPRB) &
       & * PIN(JROF,IABOVE) * 0.5_JPRB   &
       & - (ZALPHA+1.0_JPRB) * ZALPHA * (ZALPHA-2.0_JPRB) &
       & * PIN(JROF,IBELOW) * 0.5_JPRB &
       & + (ZALPHA+1.0_JPRB) * ZALPHA * (ZALPHA-1.0_JPRB) &
       & * PIN(JROF,IBELOW+1) / 6.0_JPRB  
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('JBVCOORD_INTERPOLATE:TE_INTERP',1,ZHOOK_HANDLE)
END SUBROUTINE TE_INTERP

!     ------------------------------------------------------------------
END SUBROUTINE JBVCOORD_INTERPOLATE
