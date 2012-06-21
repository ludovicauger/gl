SUBROUTINE SUJBWAVVC (KGL1,KGL2,KNUMB,PLON,PLAT,&
                      &PVORT0,PDIVT0,PTT0,PQT0,PO3T0,PSVT0,PSPT0)

!      SUJBWAVVC - Calculate vertical correlations for wavelet Jb

!     Arguments :
!     -----------
!     Input:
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

!     Implicit Output: VCORVO, etc. vertical correlation structures

!     Author:  M. Fisher  *ECMWF* (based on JBVCORG)
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 98-06-23.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMSC2   , ONLY : NDIST    ,NDIEND
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,LSPO3
USE YOMJG    , ONLY : LNOQ
USE YOMCST   , ONLY : RPI

USE YOMWAVELET,ONLY : MSCALE   ,WAVELET_VCOR_STRUCT,&
                      &VCORVO, VCORTPS, VCORD, VCORQ, VCORO3


IMPLICIT NONE


INTEGER_M,            INTENT(IN) :: KGL1,KGL2,KNUMB

REAL_B, DIMENSION(NPROMA,NFLEVG), INTENT(IN)  :: PVORT0, PDIVT0,&
                                               &PTT0,   PQT0,&
                                               &PO3T0
REAL_B, DIMENSION(NPROMA),        INTENT(IN)  :: PSPT0,PLON,PLAT
REAL_B, DIMENSION(NPROMA,NFLEVG,NFPASS), INTENT(IN)  :: PSVT0

INTEGER_M :: IST,IEND

REAL_B :: ZTPS0(NPROMA,NFLEVG+1)

!     ------------------------------------------------------------------

IF (LMESSP) THEN
  IST   = 1
  IEND  = KNUMB
ELSE
  IST   = NDIST(KGL1)
  IEND  = NDIEND(KGL2)
ENDIF

!                   Vorticity

CALL UPDM (PVORT0,VCORVO(MSCALE)%MATS,VCORVO(MSCALE)%NLEVS,&
                  &VCORVO(MSCALE)%NLATS,VCORVO(MSCALE)%LATS,&
                  &VCORVO(MSCALE)%LON0,VCORVO(MSCALE)%NLONS,&
                  &VCORVO(MSCALE)%NSAMPS,VCORVO(MSCALE)%SAMPAV,&
                  &VCORVO(MSCALE)%NPTOT)

!                 Divergence

CALL UPDM (PDIVT0,VCORD (MSCALE)%MATS,VCORD (MSCALE)%NLEVS,&
                  &VCORD (MSCALE)%NLATS,VCORD (MSCALE)%LATS,&
                  &VCORD (MSCALE)%LON0,VCORD (MSCALE)%NLONS,&
                  &VCORD (MSCALE)%NSAMPS,VCORD (MSCALE)%SAMPAV,&
                  &VCORD (MSCALE)%NPTOT)

!                 Unbalanced Mass

ZTPS0(IST:IEND,1:NFLEVG) = PTT0(IST:IEND,1:NFLEVG)
ZTPS0(IST:IEND,NFLEVG+1) = PSPT0(IST:IEND)

CALL UPDM (ZTPS0, VCORTPS(MSCALE)%MATS,VCORTPS(MSCALE)%NLEVS,&
                  &VCORTPS(MSCALE)%NLATS,VCORTPS(MSCALE)%LATS,&
                  &VCORTPS(MSCALE)%LON0,VCORTPS(MSCALE)%NLONS,&
                  &VCORTPS(MSCALE)%NSAMPS,VCORTPS(MSCALE)%SAMPAV,&
                  &VCORTPS(MSCALE)%NPTOT)

!                 Specific humidity

IF (.NOT.LNOQ) THEN
  CALL UPDM (PQT0,VCORQ (MSCALE)%MATS,VCORQ (MSCALE)%NLEVS,&
   &VCORQ (MSCALE)%NLATS,VCORQ (MSCALE)%LATS,&
   &VCORQ (MSCALE)%LON0,VCORQ (MSCALE)%NLONS,&
   &VCORQ (MSCALE)%NSAMPS,VCORQ (MSCALE)%SAMPAV,&
   &VCORQ (MSCALE)%NPTOT)
ENDIF

!                 Ozone

IF (LSPO3) THEN
  CALL UPDM (PO3T0,VCORO3(MSCALE)%MATS,VCORO3(MSCALE)%NLEVS,&
   &VCORO3(MSCALE)%NLATS,VCORO3(MSCALE)%LATS,&
   &VCORO3(MSCALE)%LON0,VCORO3(MSCALE)%NLONS,&
   &VCORO3(MSCALE)%NSAMPS,VCORO3(MSCALE)%SAMPAV,&
   &VCORO3(MSCALE)%NPTOT)
ENDIF

!                 Passive Tracer

!     ------------------------------------------------------------------

RETURN

CONTAINS
SUBROUTINE UPDM (PVEC,PVCXMATS,KNLEVS,KNLATS,PVCXLATS,PVCXLON0,KNLONS,&
                &KNSAMPS,PVCXSAMPAV,KNPTOT)

!         Updates the covariance matrices in PVCXMATS


INTEGER_M, INTENT(IN)          :: KNLEVS,KNLATS,KNPTOT
INTEGER_M, DIMENSION(KNPTOT),INTENT(INOUT) ::     KNSAMPS
INTEGER_M, DIMENSION(KNLATS),INTENT(IN) :: KNLONS

REAL_B, DIMENSION(NPROMA,KNLEVS), INTENT(IN)    :: PVEC
REAL_B, DIMENSION(KNPTOT,KNLEVS,KNLEVS),&
                                       &INTENT(INOUT) :: PVCXMATS
REAL_B,    DIMENSION(KNPTOT,KNLEVS),INTENT(INOUT) ::PVCXSAMPAV
REAL_B,    DIMENSION(KNLATS),INTENT(IN) :: PVCXLATS, PVCXLON0

INTEGER_M :: INMAT, JPT, JMAT, ILAT(4), ILON(4), ILEVS, JI, JJ, IN,&
            &ILATS, ILATN, ILONSW, ILONNW, ILONSE, ILONNE, IMAT
REAL_B ::    ZLONMS, ZLONMN

ILEVS = KNLEVS

!         For each grid point, update the 4 nearest matrices

DO JPT=IST,IEND
  IF (PLAT(JPT) <= PVCXLATS(KNLATS)) THEN
    ILATS = KNLATS
    ILATN = KNLATS
  ELSE
    ILATS = 1
    DO WHILE (PLAT(JPT) < PVCXLATS(ILATS))
      ILATS = ILATS+1
    ENDDO
    ILATN = MAX(1,ILATS-1)
  ENDIF

  ZLONMS = PLON(JPT)
  DO WHILE (ZLONMS < PVCXLON0(ILATS))
    ZLONMS=ZLONMS+_TWO_*RPI
  ENDDO

  ZLONMN = PLON(JPT)
  DO WHILE (ZLONMN < PVCXLON0(ILATN))
    ZLONMN=ZLONMN+_TWO_*RPI
  ENDDO

  ILONSW = 1 + MOD( INT( (ZLONMS-PVCXLON0(ILATS))&
   &*KNLONS(ILATS)*_HALF_/RPI ), KNLONS(ILATS))
  ILONSE = 1 + MOD( ILONSW , KNLONS(ILATS) )

  IF (ILATS == ILATN) THEN
    INMAT= 2
    ILAT(1:2) = (/ ILATS,  ILATS  /)
    ILON(1:2) = (/ ILONSW, ILONSE /)
  ELSE
    ILONNW = 1 + MOD( INT( (ZLONMN-PVCXLON0(ILATN))&
     &*KNLONS(ILATN)*_HALF_/RPI ), KNLONS(ILATN))
    ILONNE = 1 + MOD( ILONNW , KNLONS(ILATN) )
    INMAT= 4
    ILAT = (/ ILATS,  ILATN,  ILATS,  ILATN  /)
    ILON = (/ ILONSW, ILONNW, ILONSE, ILONNE /)
  ENDIF

  DO JMAT=1,INMAT
!mf           IMAT=SUM(KNLONS(1:ILAT(JMAT)-1)) + ILON(JMAT)
    IMAT=ILON(JMAT)
    DO JJ=1,ILAT(JMAT)-1
      IMAT=IMAT+KNLONS(JJ)
    ENDDO

    KNSAMPS(IMAT)   = KNSAMPS(IMAT) + 1
    IN=KNSAMPS(IMAT)

!             Update the covariances using the running-mean formula
!             for covariances (with Bessel's correction).

    IF (IN > 1) THEN
      DO JJ=1,ILEVS
        DO JI=1,ILEVS
          PVCXMATS(IMAT,JI,JJ) = (REAL(IN-2,JPRB)/REAL(IN-1,JPRB))&
           &*PVCXMATS(IMAT,JI,JJ)&
           &+ (PVEC(JPT,JI)-PVCXSAMPAV(IMAT,JI))&
           &*(PVEC(JPT,JJ)-PVCXSAMPAV(IMAT,JJ))/REAL(IN,JPRB)
        ENDDO
      ENDDO
    ENDIF

!             Update the means using the running-mean formula

    PVCXSAMPAV(IMAT,:) = PVCXSAMPAV(IMAT,:)&
     &+ (PVEC(JPT,:)-PVCXSAMPAV(IMAT,:))/REAL(IN,JPRB)

  ENDDO
ENDDO

RETURN
END SUBROUTINE UPDM
END SUBROUTINE SUJBWAVVC
