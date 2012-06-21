SUBROUTINE JBVCORG (CDCONF,KGL1,KGL2,KNUMB,PLON,PLAT,&
                    &PVORT0,PDIVT0,PTT0,PQT0,PO3T0,PSVT0,PSPT0,&
                    &PVORT1,PDIVT1,PTT1,PQT1,PO3T1,PSVT1,PSPT1)

!      JBVCOR - Vertical correlations in gridpoint (wavelet) space

!     Arguments :
!     -----------
!     Input:
!       CDCONF - configuration 'P'=> *(V**(1/2)), 'Q' =>*(V**(-1/2))
!       KGL1, KGL2 - first and last latitude of computations
!       KNUMB - number of elements for which computations
!               are performed (used in message passing version)
!       PLON   - longitudes of gridpoints
!       PLAT   - latitudes of gridpoints
!       PVORT0 - zonal wind at time t
!       PDIVT0 - meridional wind at time t
!       PTT0   - temperature at time t
!       PQT0   - specific humidity at time t
!       PO3T0  - ozone at time t
!       PSVT0  - passive tracer at time t
!       PSPT0  - surface pressure variable at time t
!     Output:
!       PVORT1 - zonal wind at time t + dt
!       PDIVT1 - meridional wind at time t + dt
!       PTT1   - temperature at time t + dt
!       PQT1   - specific humidity at time t + dt
!       PO3T1  - ozone at time t + dt
!       PSVT1  - passive tracer at time t + dt
!       PSPT1  - surface pressure variable at time t + dt

!     Author:  M. Fisher  *ECMWF* (based on JGNR and JGVCOR)
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 98-06-02.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMSC2   , ONLY : NDIST    ,NDIEND
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,LSPO3
USE YOMJG    , ONLY : LNOQ

USE YOMWAVELET,ONLY : MSCALE   ,WAVELET_VCOR_STRUCT,&
                      &VCORVO, VCORTPS, VCORD, VCORQ, VCORO3


IMPLICIT NONE


CHARACTER (LEN=1),  INTENT(IN) :: CDCONF
INTEGER_M,            INTENT(IN) :: KGL1,KGL2,KNUMB

REAL_B, DIMENSION(NPROMA,NFLEVG), INTENT(IN)  :: PVORT0, PDIVT0,&
                                               &PTT0,   PQT0,&
                                               &PO3T0
REAL_B, DIMENSION(NPROMA),        INTENT(IN)  :: PSPT0,PLON,PLAT
REAL_B, DIMENSION(NPROMA,NFLEVG,NFPASS), INTENT(IN)  :: PSVT0

REAL_B, DIMENSION(NPROMA,NFLEVG), INTENT(OUT) :: PVORT1, PDIVT1,&
                                               &PTT1,   PQT1,&
                                               &PO3T1
REAL_B, DIMENSION(NPROMA),        INTENT(OUT) :: PSPT1
REAL_B, DIMENSION(NPROMA,NFLEVG,NFPASS), INTENT(OUT) :: PSVT1

INTEGER_M :: IST,IEND

REAL_B :: ZTPS0(NPROMA,NFLEVG+1),ZTPS1(NPROMA,NFLEVG+1)
REAL_B, ALLOCATABLE, DIMENSION(:,:,:) :: ZVCMAT, ZVCMATU

!     ------------------------------------------------------------------

IF (CDCONF /= 'P' .AND. CDCONF /= 'Q') THEN
  CALL ABOR1 ('JBVCORG CALLED WITH INVALID CDCONF')
ENDIF

IF (LMESSP) THEN
  IST   = 1
  IEND  = KNUMB
ELSE
  IST   = NDIST(KGL1)
  IEND  = NDIEND(KGL2)
ENDIF

ALLOCATE (ZVCMAT (IST:IEND,NFLEVG,  NFLEVG  ))
ALLOCATE (ZVCMATU(IST:IEND,NFLEVG+1,NFLEVG+1))

!                   Vorticity

CALL INTERP    (VCORVO(MSCALE), ZVCMAT)
CALL MULTBYMAT (ZVCMAT,NFLEVG,PVORT0,PVORT1)

!                 Divergence

CALL INTERP    (VCORD(MSCALE), ZVCMAT)
CALL MULTBYMAT (ZVCMAT,NFLEVG,PDIVT0,PDIVT1)

!                 Unbalanced Mass

CALL INTERP (VCORTPS(MSCALE), ZVCMATU)

ZTPS0(IST:IEND,1:NFLEVG) = PTT0(IST:IEND,1:NFLEVG)
ZTPS0(IST:IEND,NFLEVG+1) = PSPT0(IST:IEND)

CALL MULTBYMAT (ZVCMATU,NFLEVG+1,ZTPS0,ZTPS1)

PTT1 (IST:IEND,1:NFLEVG) = ZTPS1(IST:IEND,1:NFLEVG)
PSPT1(IST:IEND)          = ZTPS1(IST:IEND,NFLEVG+1)

!                 Specific humidity

IF (.NOT.LNOQ) THEN
  CALL INTERP    (VCORQ(MSCALE), ZVCMAT)
  CALL MULTBYMAT (ZVCMAT,NFLEVG,PQT0,PQT1)
ENDIF

!                 Ozone

IF (LSPO3) THEN
  CALL INTERP    (VCORO3(MSCALE), ZVCMAT)
  CALL MULTBYMAT (ZVCMAT,NFLEVG,PO3T0,PO3T1)
ENDIF

!                 Passive Tracer

PSVT1(IST:IEND,:,:) = _ZERO_

!     ------------------------------------------------------------------

DEALLOCATE (ZVCMAT )
DEALLOCATE (ZVCMATU)

RETURN

CONTAINS
SUBROUTINE INTERP (PVC, PVCMAT)

!         Interpolate the symmetric square roots or inverse
!         square roots of the vertical correlation matrices

TYPE (WAVELET_VCOR_STRUCT), INTENT(IN)  :: PVC
REAL_B, INTENT(OUT) :: PVCMAT(IST:IEND,PVC%NLEVS,PVC%NLEVS)

INTEGER_M :: INUMB
INUMB = IEND+1-IST

IF (CDCONF == 'P') THEN
  CALL SUHIFCE (PVC%LON0,  PVC%LATS, PVC%NLATS, PVC%NLONS,&
   &PLON(IST:IEND), PLAT(IST:IEND), INUMB,&
   &PVC%NPTOT, PVC%NLEVS*PVC%NLEVS,&
   &PVC%MATS, PVCMAT)
ELSE
  CALL SUHIFCE (PVC%LON0,  PVC%LATS, PVC%NLATS, PVC%NLONS,&
   &PLON(IST:IEND), PLAT(IST:IEND), INUMB,&
   &PVC%NPTOT, PVC%NLEVS*PVC%NLEVS,&
   &PVC%MATINVS, PVCMAT)
ENDIF
RETURN
END SUBROUTINE INTERP

SUBROUTINE MULTBYMAT (PMAT,KROWS,PVEC,PRESULT)

!         Matrix multiply


INTEGER_M, INTENT(IN) :: KROWS
REAL_B, DIMENSION(IST:IEND,KROWS,KROWS), INTENT(IN)  :: PMAT
REAL_B, DIMENSION(NPROMA,KROWS), INTENT(IN)  :: PVEC
REAL_B, DIMENSION(NPROMA,KROWS), INTENT(OUT) :: PRESULT

INTEGER_M :: JI,JJ

PRESULT(:,:) = _ZERO_

DO JJ=1,KROWS
  DO JI=1,KROWS
    PRESULT(IST:IEND,JI) =  PRESULT(IST:IEND,JI)&
     &+ PMAT(:,JI,JJ)*PVEC(IST:IEND,JJ)
  ENDDO
ENDDO

RETURN
END SUBROUTINE MULTBYMAT
END SUBROUTINE JBVCORG
