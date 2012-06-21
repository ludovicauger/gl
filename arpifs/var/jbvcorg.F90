SUBROUTINE JBVCORG (CDCONF,KSCALE,KNUMB,PLON,PLAT,&
 & PVORT0,PDIVT0,PTT0,PQT0,PO3T0,PSPT0,&
 & PVORT1,PDIVT1,PTT1,PQT1,PO3T1,PSPT1)  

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
!       PSPT0  - surface pressure variable at time t
!     Output:
!       PVORT1 - zonal wind at time t + dt
!       PDIVT1 - meridional wind at time t + dt
!       PTT1   - temperature at time t + dt
!       PQT1   - specific humidity at time t + dt
!       PO3T1  - ozone at time t + dt
!       PSPT1  - surface pressure variable at time t + dt

!     Author:  M. Fisher  *ECMWF* (based on JGNR and JGVCOR)
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 98-06-02.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA

USE YOMWAVELET,ONLY : WAVELET_VCOR_STRUCT,&
 & VCORVO, VCORTPS, VCORD, VCORQ, VCORO3  
USE YOM_YGFL , ONLY : YQ,YO3

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
REAL(KIND=JPRB)                  :: PLON(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLAT(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PO3T0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVORT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO3T1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPT1(NPROMA) 
REAL(KIND=JPRB) :: ZTPS0(NPROMA,NFLEVG+1),ZTPS1(NPROMA,NFLEVG+1)
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:,:) :: ZVCMAT, ZVCMATU
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "jbmatinterp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCORG',0,ZHOOK_HANDLE)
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

IF (YQ%LSP) THEN
  CALL INTERP    (VCORQ(KSCALE), ZVCMAT)
  CALL MULTBYMAT (ZVCMAT,NFLEVG,PQT0,PQT1)
ENDIF

!                 Ozone

IF (YO3%LSP) THEN
  CALL INTERP    (VCORO3(KSCALE), ZVCMAT)
  CALL MULTBYMAT (ZVCMAT,NFLEVG,PO3T0,PO3T1)
ENDIF

!     ------------------------------------------------------------------

DEALLOCATE (ZVCMAT )
DEALLOCATE (ZVCMATU)

IF (LHOOK) CALL DR_HOOK('JBVCORG',1,ZHOOK_HANDLE)

CONTAINS
SUBROUTINE INTERP (YD_PVC, PVCMAT)

!         Interpolate the symmetric square roots or inverse
!         square roots of the vertical correlation matrices

TYPE (WAVELET_VCOR_STRUCT) :: YD_PVC
REAL(KIND=JPRB), INTENT(OUT) :: PVCMAT(:,:,:)
INTEGER(KIND=JPIM) :: ISIZE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('INTERP',0,ZHOOK_HANDLE)
ISIZE=YD_PVC%NLEVS*YD_PVC%NLEVS

IF (CDCONF == 'P') THEN
  CALL JBMATINTERP (YD_PVC%LON0G, YD_PVC%NLON_OFFSET, YD_PVC%DLON, &
   & YD_PVC%LATSG, YD_PVC%NLAT_OFFSET, YD_PVC%NLATSG, &
   & YD_PVC%NLATS, YD_PVC%NLONS, &
   & PLON, PLAT, KNUMB, YD_PVC%NPTOT, ISIZE, &
   & YD_PVC%MATS, PVCMAT)  
ELSE
  CALL JBMATINTERP (YD_PVC%LON0G, YD_PVC%NLON_OFFSET, YD_PVC%DLON, &
   & YD_PVC%LATSG, YD_PVC%NLAT_OFFSET, YD_PVC%NLATSG, &
   & YD_PVC%NLATS, YD_PVC%NLONS, &
   & PLON, PLAT, KNUMB, YD_PVC%NPTOT, ISIZE, &
   & YD_PVC%MATINVS, PVCMAT)  
ENDIF

IF (LHOOK) CALL DR_HOOK('INTERP',1,ZHOOK_HANDLE)
END SUBROUTINE INTERP

SUBROUTINE MULTBYMAT (PMAT,KROWS,PVEC,PRESULT)

!         Matrix multiply

INTEGER(KIND=JPIM), INTENT(IN)                             :: KROWS
REAL(KIND=JPRB), DIMENSION(KROWS,KROWS,KNUMB), INTENT(IN)  :: PMAT
REAL(KIND=JPRB), DIMENSION(NPROMA,KROWS), INTENT(IN)       :: PVEC
REAL(KIND=JPRB), DIMENSION(NPROMA,KROWS), INTENT(OUT)      :: PRESULT

INTEGER(KIND=JPIM) :: JI,JJ,JGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MULTBYMAT',0,ZHOOK_HANDLE)
PRESULT(1:KNUMB,:) = 0.0_JPRB

DO JGP=1,KNUMB
  DO JJ=1,KROWS
    DO JI=1,KROWS
      PRESULT(JGP,JI) =  PRESULT(JGP,JI)&
       & + PMAT(JI,JJ,JGP)*PVEC(JGP,JJ)  
    ENDDO
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('MULTBYMAT',1,ZHOOK_HANDLE)
END SUBROUTINE MULTBYMAT
END SUBROUTINE JBVCORG
