SUBROUTINE JBVCOORD_INTERPOLATE_AD (CDCONF,KNUMB,KSTGLO,&
                 &PVORT0,PDIVT0,PHGTT0,PQT0,PO3T0,PSVT0,PSPT0,&
                 &PVORT1,PDIVT1,PHGTT1,PQT1,PO3T1,PSVT1,PSPT1)

!      JBVCOORD_INTERPOLATE - Interpolation to and from Jb vertical
!      levels - ADJOINT

!     Arguments :
!     -----------
!     Input:
!       CDCONF     - M=> FROM Jb vertical levels TO model levels
!                    N=> FROM model levels TO Jb vertical levels
!       KNUMB - number of elements for which computations
!               are performed (used in message passing version)
!       KSTGLO - global offset
!     Output:
!       PVORT0 - vorticity
!       PDIVT0 - divergence
!       PHGT0  - temperature
!       PQT0   - specific humidity
!       PO3T0  - ozone
!       PSVT0  - passive tracer
!
!     Input: 
!       PVORT1 - vorticity
!       PDIVT1 - divergence
!       PHGT1  - temperature
!       PQT1   - specific humidity
!       PO3T1  - ozone
!       PSVT1  - passive tracer

!     Author:  M. Fisher    *ECMWF*
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 2000-03-09.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA
USE YOMFCEB  , ONLY : GPBUF_JBVCOORD
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN) :: KNUMB, KSTGLO

CHARACTER(LEN=1), INTENT(IN) :: CDCONF


!     DUMMY REAL ARRAYS
REAL_B, INTENT(OUT) :: PVORT0(NPROMA,NFLEVG), PDIVT0(NPROMA,NFLEVG)
REAL_B, INTENT(OUT) :: PHGTT0(NPROMA,NFLEVG), PQT0  (NPROMA,NFLEVG)
REAL_B, INTENT(OUT) :: PO3T0 (NPROMA,NFLEVG), PSVT0 (NPROMA,NFLEVG,NFPASS)
REAL_B, INTENT(OUT) :: PSPT0 (NPROMA)

REAL_B, INTENT(IN)  :: PVORT1(NPROMA,NFLEVG), PDIVT1(NPROMA,NFLEVG)
REAL_B, INTENT(IN)  :: PHGTT1(NPROMA,NFLEVG), PQT1  (NPROMA,NFLEVG)
REAL_B, INTENT(IN)  :: PO3T1 (NPROMA,NFLEVG), PSVT1 (NPROMA,NFLEVG,NFPASS)
REAL_B, INTENT(IN)  :: PSPT1 (NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIRECTION, IEND, IENDC, IPCT, IST, ISTC, IDUM, JPASS

!     LOCAL REAL SCALARS
REAL_B :: Z_LEVEL(NPROMA,NFLEVG,2)

INTERFACE
#include "sc2rdg.h"
END INTERFACE
!     ------------------------------------------------------------------

IF (CDCONF=='M') THEN
  IDIRECTION=1
ELSE IF (CDCONF=='N') THEN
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

CALL TE_INTERP_AD (PVORT0,PVORT1)
CALL TE_INTERP_AD (PDIVT0,PDIVT1)
CALL TE_INTERP_AD (PHGTT0,PHGTT1)
CALL TE_INTERP_AD (PQT0  ,PQT1  )

IF (YO3%LSP) CALL TE_INTERP_AD (PO3T0,PO3T1)

DO JPASS=1,NFPASS
  CALL TE_INTERP_AD (PSVT0(:,:,JPASS),PSVT1(:,:,JPASS))
ENDDO

PSPT0(IST:IEND) = PSPT1(IST:IEND)

RETURN

CONTAINS
  SUBROUTINE TE_INTERP_AD (PIN_AD,POUT_AD)

    REAL_B, INTENT(OUT) :: PIN_AD (NPROMA,NFLEVG)
    REAL_B, INTENT(IN)  :: POUT_AD(NPROMA,NFLEVG)
    REAL_B :: ZALPHA
    INTEGER_M :: JROF, JLEV, IABOVE, IBELOW

    PIN_AD(IST:IEND,:) = _ZERO_

    DO JLEV=NFLEVG,1,-1
      DO JROF=IST,IEND
        IABOVE = MAX(INT(Z_LEVEL(JROF,JLEV,IDIRECTION)),1)
        IBELOW = MIN(IABOVE+1,NFLEVG)
        ZALPHA = Z_LEVEL(JROF,JLEV,IDIRECTION) - REAL(IABOVE,JPRB)
    
        IF (IABOVE == 1 .OR. IBELOW == NFLEVG) THEN
!---        adjoint of linear interpolation

          PIN_AD(JROF,IBELOW) = PIN_AD(JROF,IBELOW) &
                           &   +  ZALPHA    *POUT_AD(JROF,JLEV)
          PIN_AD(JROF,IABOVE) = PIN_AD(JROF,IABOVE) &
                           & +(_ONE_-ZALPHA)*POUT_AD(JROF,JLEV)
        ELSE
!---        adjoint of cubic fit to the nearest 4 points
          PIN_AD(JROF,IABOVE-1) = PIN_AD(JROF,IABOVE-1) &
              & - ZALPHA * (ZALPHA-1.0_JPRB) * (ZALPHA-2.0_JPRB) &
              &       * POUT_AD(JROF,JLEV) / 6.0_JPRB 
   
          PIN_AD(JROF,IABOVE) = PIN_AD(JROF,IABOVE) &
              & + (ZALPHA+1.0_JPRB) * (ZALPHA-1.0_JPRB) * (ZALPHA-2.0_JPRB) &
              &       * POUT_AD(JROF,JLEV) * 0.5_JPRB
   
          PIN_AD(JROF,IBELOW) = PIN_AD(JROF,IBELOW) &
              & - (ZALPHA+1.0_JPRB) * ZALPHA * (ZALPHA-2.0_JPRB) &
              &       * POUT_AD(JROF,JLEV) * 0.5_JPRB
   
          PIN_AD(JROF,IBELOW+1) = PIN_AD(JROF,IBELOW+1) &
              & + (ZALPHA+1.0_JPRB) * ZALPHA * (ZALPHA-1.0_JPRB) &
              &       * POUT_AD(JROF,JLEV) / 6.0_JPRB
        ENDIF
      ENDDO
    ENDDO

    RETURN
  END SUBROUTINE TE_INTERP_AD
END SUBROUTINE JBVCOORD_INTERPOLATE_AD
