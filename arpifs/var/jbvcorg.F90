SUBROUTINE JBVCORG (CDCONF,KSCALE,KNUMB,PLON,PLAT,&
                    &PVORT0,PDIVT0,PTT0,PQT0,PO3T0,PSVT0,PSPT0,&
                    &PVORT1,PDIVT1,PTT1,PQT1,PO3T1,PSVT1,PSPT1)

!      JBVCOR - Vertical correlations in gridpoint (wavelet) space

!     Arguments :
!     -----------
!     Input:
!       CDCONF - configuration 'P'=> *(V**(-1/2)), 'Q' =>*(V**(1/2))
!                where V is the vertical correlation matrix
!       KSCALE - Wavelet scale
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

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,LSPO3
USE YOMJG    , ONLY : LNOQ

USE YOMWAVELET,ONLY : WAVELET_VCOR_STRUCT,&
                    & VCORVO, VCORTPS, VCORD, VCORQ, VCORO3

IMPLICIT NONE


CHARACTER (LEN=1),  INTENT(IN) :: CDCONF
INTEGER_M,          INTENT(IN) :: KSCALE, KNUMB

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

REAL_B :: ZTPS0(NPROMA,NFLEVG+1),ZTPS1(NPROMA,NFLEVG+1)
REAL_B, ALLOCATABLE, DIMENSION(:,:,:) :: ZVCMAT, ZVCMATU

!     ------------------------------------------------------------------

IF (CDCONF /= 'P' .AND. CDCONF /= 'Q') THEN
  CALL ABOR1 ('JBVCORG CALLED WITH INVALID CDCONF')
ENDIF

ALLOCATE (ZVCMAT (NFLEVG,  NFLEVG  ,KNUMB))
ALLOCATE (ZVCMATU(NFLEVG+1,NFLEVG+1,KNUMB))

!                   Vorticity

CALL INTERP    (VCORVO(KSCALE), ZVCMAT)
CALL MULTBYMAT (ZVCMAT,NFLEVG,PVORT0,PVORT1)

!                 Divergence

CALL INTERP    (VCORD(KSCALE), ZVCMAT)
CALL MULTBYMAT (ZVCMAT,NFLEVG,PDIVT0,PDIVT1)

!                 Unbalanced Mass

CALL INTERP (VCORTPS(KSCALE), ZVCMATU)

ZTPS0(1:KNUMB,1:NFLEVG) = PTT0 (1:KNUMB,1:NFLEVG)
ZTPS0(1:KNUMB,NFLEVG+1) = PSPT0(1:KNUMB)

CALL MULTBYMAT (ZVCMATU,NFLEVG+1,ZTPS0,ZTPS1)

PTT1 (1:KNUMB,1:NFLEVG) = ZTPS1(1:KNUMB,1:NFLEVG)
PSPT1(1:KNUMB)          = ZTPS1(1:KNUMB,NFLEVG+1)

!                 Specific humidity

IF (.NOT.LNOQ) THEN
  CALL INTERP    (VCORQ(KSCALE), ZVCMAT)
  CALL MULTBYMAT (ZVCMAT,NFLEVG,PQT0,PQT1)
ENDIF

!                 Ozone

IF (LSPO3) THEN
  CALL INTERP    (VCORO3(KSCALE), ZVCMAT)
  CALL MULTBYMAT (ZVCMAT,NFLEVG,PO3T0,PO3T1)
ENDIF

!                 Passive Tracer

PSVT1(1:KNUMB,:,:) = _ZERO_

!     ------------------------------------------------------------------

DEALLOCATE (ZVCMAT )
DEALLOCATE (ZVCMATU)

RETURN

CONTAINS
SUBROUTINE INTERP (PVC, PVCMAT)

!         Interpolate the symmetric square roots or inverse
!         square roots of the vertical correlation matrices

TYPE (WAVELET_VCOR_STRUCT) :: PVC
REAL_B, INTENT(OUT) :: PVCMAT(:,:,:)
INTEGER_M :: ISIZE

ISIZE=PVC%NLEVS*PVC%NLEVS

IF (CDCONF == 'P') THEN
  CALL JBMATINTERP (PVC%LON0G, PVC%NLON_OFFSET, PVC%DLON, &
                  & PVC%LATSG, PVC%NLAT_OFFSET, PVC%NLATSG, &
                  & PVC%NLATS, PVC%NLONS, &
                  & PLON, PLAT, KNUMB, PVC%NPTOT, ISIZE, &
                  & PVC%MATS, PVCMAT)
ELSE
  CALL JBMATINTERP (PVC%LON0G, PVC%NLON_OFFSET, PVC%DLON, &
                  & PVC%LATSG, PVC%NLAT_OFFSET, PVC%NLATSG, &
                  & PVC%NLATS, PVC%NLONS, &
                  & PLON, PLAT, KNUMB, PVC%NPTOT, ISIZE, &
                  & PVC%MATINVS, PVCMAT)
ENDIF

RETURN
END SUBROUTINE INTERP

SUBROUTINE MULTBYMAT (PMAT,KROWS,PVEC,PRESULT)

!         Matrix multiply


INTEGER_M, INTENT(IN)                             :: KROWS
REAL_B, DIMENSION(KROWS,KROWS,KNUMB), INTENT(IN)  :: PMAT
REAL_B, DIMENSION(NPROMA,KROWS), INTENT(IN)       :: PVEC
REAL_B, DIMENSION(NPROMA,KROWS), INTENT(OUT)      :: PRESULT

INTEGER_M :: JI,JJ,JGP

PRESULT(1:KNUMB,:) = _ZERO_

DO JGP=1,KNUMB
  DO JJ=1,KROWS
    DO JI=1,KROWS
      PRESULT(JGP,JI) =  PRESULT(JGP,JI)&
       &+ PMAT(JI,JJ,JGP)*PVEC(JGP,JJ)
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE MULTBYMAT
END SUBROUTINE JBVCORG
