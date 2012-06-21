SUBROUTINE SUJBWAVVC (KSCALE,KNUMB,PLON,PLAT,PVOR,PDIV,PT,PQ,PO3,PSV,PSP)

!      SUJBWAVVC - Calculate vertical correlations for wavelet Jb

!     NB: This routine does not give bit-identical results if you change
!     the number of processors. This is OK because it is only called when
!     calculating the Jb statistics.

!     Arguments :
!     -----------
!     Input:
!       KSCALE - Wavelet scale
!       KNUMB - number of elements for which computations are performed
!       PLON   - longitudes of gridpoints
!       PLAT   - latitudes of gridpoints
!       PVOR - zonal wind
!       PDIV - meridional wind
!       PT   - temperature
!       PQ   - specific humidity
!       PO3  - ozone
!       PSV  - passive tracer
!       PSP  - surface pressure

!     Implicit Output: VCORVO, etc. vertical correlation structures

!     Author:  M. Fisher  *ECMWF* (based on JBVCORG)
!     -------

!     Modifications:
!     --------------
!     ORIGINAL   1998-06-23.
!     M. Fisher :2000-08-24 - Distributed the matrices
!     M. Fisher :2001-10-09 - Reordered the calculation to avoid excessive
!                             message passing.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,LSPO3
USE YOMJG    , ONLY : LNOQ
USE YOMWAVELET,ONLY : VCORVO, VCORTPS, VCORD, VCORQ, VCORO3

INTEGER_M, INTENT(IN) :: KSCALE, KNUMB
REAL_B, DIMENSION(NPROMA,NFLEVG), INTENT(IN)  :: PVOR, PDIV,  PT,   PQ,  PO3
REAL_B, DIMENSION(NPROMA),        INTENT(IN)  :: PSP, PLON, PLAT
REAL_B, DIMENSION(NPROMA,NFLEVG,NFPASS), INTENT(IN)  :: PSV

REAL_B :: ZTPS0(NPROMA,NFLEVG+1)

!     ------------------------------------------------------------------

!                   Vorticity

CALL UPDM (PVOR,NFLEVG,VCORVO(KSCALE))

!                 Divergence

CALL UPDM (PDIV,NFLEVG,VCORD(KSCALE))

!                 Unbalanced Mass

ZTPS0(1:KNUMB,1:NFLEVG) = PT(1:KNUMB,:)
ZTPS0(1:KNUMB,NFLEVG+1) = PSP(1:KNUMB)

CALL UPDM (ZTPS0,NFLEVG+1,VCORTPS(KSCALE))

!                 Specific humidity

IF (.NOT.LNOQ) THEN
  CALL UPDM (PQ,NFLEVG,VCORQ(KSCALE))
ENDIF

!                 Ozone

IF (LSPO3) THEN
  CALL UPDM (PO3,NFLEVG,VCORO3(KSCALE))
ENDIF

!                 Passive Tracer

RETURN

CONTAINS
SUBROUTINE UPDM (PGPBUF,KNLEVG,PVC)

USE YOMCST   , ONLY : RPI
USE YOMMP    , ONLY : MYPROC, NPRCIDS, MYSETA, MYSETB
USE YOMCT0   , ONLY : NPROC,  NPRGPNS
USE YOMMPI   , ONLY : MREALT
USE YOMWAVELET,ONLY : WAVELET_VCOR_STRUCT, GRID_DEFINITION
USE MPL_MODULE


IMPLICIT NONE

INTEGER, INTENT(IN) :: KNLEVG
REAL_B, DIMENSION(NPROMA,KNLEVG), INTENT(IN) :: PGPBUF
TYPE (WAVELET_VCOR_STRUCT):: PVC

!     ------------------------------------------------------------------

INTEGER_M :: ILM, JGP, ILATN, JJ, JI, JLAT, JLON
REAL_B    :: ZLONGP, ZLATGP, ZCOLUMN(KNLEVG)

!     Loop over gridpoints

DO JGP=1,KNUMB
  ZLONGP=PLON(JGP)
  ZLATGP=PLAT(JGP)

!         Find which matrix is updated by the gridpoint

  ILATN = 1
  DO JLAT=1,PVC%NLATS-1
    IF (ZLATGP > 0.5_JPRB*( PVC%LATSG(JLAT+PVC%NLAT_OFFSET  ) &
                           +PVC%LATSG(JLAT+PVC%NLAT_OFFSET+1))) EXIT
    ILATN=ILATN+1
  ENDDO

  ILM=SUM(PVC%NLONS(1:ILATN-1))+1
  DO JLON=1,PVC%NLONS(ILATN)-1
    IF (ABS( PVC%LON0G(ILATN+PVC%NLAT_OFFSET) &
      &     +REAL(JLON-1+PVC%NLON_OFFSET(ILATN),JPRB)*PVC%DLON(ILATN) &
      &     -ZLONGP) <=0.5_JPRB*PVC%DLON(ILATN)  .OR.  &
      & ABS( PVC%LON0G(ILATN+PVC%NLAT_OFFSET) &
      &     +REAL(JLON-1+PVC%NLON_OFFSET(ILATN),JPRB)*PVC%DLON(ILATN) &
      &     -ZLONGP) >=2.0_JPRB*RPI-0.5*PVC%DLON(ILATN) ) EXIT
    ILM=ILM+1
  ENDDO

!         Update the matrix using a running mean formula

  PVC%NSAMPS(ILM) = PVC%NSAMPS(ILM) + 1

  ZCOLUMN(:) = PGPBUF(JGP,:)

!OCL NOVREC
  DO JJ=1,KNLEVG
    DO JI=1,KNLEVG
      PVC%MATS(JI,JJ,ILM) =                            &
         &   (REAL(PVC%NSAMPS(ILM)-1,JPRB)/REAL(PVC%NSAMPS(ILM),JPRB))  &
         &  *PVC%MATS(JI,JJ,ILM)                        &
         & + (ZCOLUMN(JI)-PVC%SAMPAV(JI,ILM))   &
         &  *(ZCOLUMN(JJ)-PVC%SAMPAV(JJ,ILM))   &
         &  *( REAL(PVC%NSAMPS(ILM)-1,JPRB) &
         &    /(REAL(PVC%NSAMPS(ILM),JPRB)*REAL(PVC%NSAMPS(ILM),JPRB)))
    ENDDO
  ENDDO

  PVC%SAMPAV(:,ILM) = PVC%SAMPAV(:,ILM)            &
      & + (ZCOLUMN(:)-PVC%SAMPAV(:,ILM))/REAL(PVC%NSAMPS(ILM),JPRB)
ENDDO

RETURN
END SUBROUTINE UPDM

END SUBROUTINE SUJBWAVVC
