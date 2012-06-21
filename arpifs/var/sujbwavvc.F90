SUBROUTINE SUJBWAVVC (KSCALE,KNUMB,PLON,PLAT,PVOR,PDIV,PT,PQ,PO3,PSP)

!      SUJBWAVVC - Calculate vertical correlations for wavelet Jb

!     NB: This routine does not give bit-identical results if you change
!     the number of processors. This is OK because it is only called when
!     calculating the Jb statistics.

!     Arguments :
!     -----------
!     Input:
!       KSCALE - Wavelet scale
!       KNUMB - number of elements for which computations are performed
!       PVOR - zonal wind
!       PDIV - meridional wind
!       PT   - temperature
!       PQ   - specific humidity
!       PO3  - ozone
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMWAVELET,ONLY : VCORVO, VCORTPS, VCORD, VCORQ, VCORO3
USE YOM_YGFL , ONLY : YQ,YO3

INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PO3(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP(NPROMA) 

REAL(KIND=JPRB) :: ZTPS0(NPROMA,NFLEVG+1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!                   Vorticity

IF (LHOOK) CALL DR_HOOK('SUJBWAVVC',0,ZHOOK_HANDLE)
CALL UPDM (PVOR,NFLEVG,VCORVO(KSCALE))

!                 Divergence

CALL UPDM (PDIV,NFLEVG,VCORD(KSCALE))

!                 Unbalanced Mass

ZTPS0(1:KNUMB,1:NFLEVG) = PT(1:KNUMB,:)
ZTPS0(1:KNUMB,NFLEVG+1) = PSP(1:KNUMB)

CALL UPDM (ZTPS0,NFLEVG+1,VCORTPS(KSCALE))

!                 Specific humidity

IF (YQ%LSP) THEN
  CALL UPDM (PQ,NFLEVG,VCORQ(KSCALE))
ENDIF

!                 Ozone

IF (YO3%LSP) THEN
  CALL UPDM (PO3,NFLEVG,VCORO3(KSCALE))
ENDIF

IF (LHOOK) CALL DR_HOOK('SUJBWAVVC',1,ZHOOK_HANDLE)

CONTAINS
SUBROUTINE UPDM (PGPBUF,KNLEVG,YD_PVC)

USE YOMWAVELET,ONLY : WAVELET_VCOR_STRUCT

IMPLICIT NONE

REAL(KIND=JPRB), DIMENSION(NPROMA,KNLEVG), INTENT(IN)    :: PGPBUF
INTEGER(KIND=JPIM),                        INTENT(IN)    :: KNLEVG
TYPE (WAVELET_VCOR_STRUCT),                INTENT(INOUT) :: YD_PVC

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IGPTOMAT(NPROMA)
INTEGER(KIND=JPIM) :: ILM, JGP, ILATN, JJ, JI, JLAT, JLON, INS
REAL(KIND=JPRB)    :: ZLONGP, ZLATGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sujbgptomat.intfb.h"

IF (LHOOK) CALL DR_HOOK('UPDM',0,ZHOOK_HANDLE)

!       Identify which matrix each gridpoint updates

CALL SUJBGPTOMAT (KSCALE,KNUMB,YD_PVC,PLON,PLAT,IGPTOMAT)

!     Loop over gridpoints


DO JGP=1,KNUMB
  ILM = IGPTOMAT(JGP) 
  INS = YD_PVC%NSAMPS(ILM) + 1

  DO JJ=1,KNLEVG
    DO JI=1,KNLEVG
      YD_PVC%MATS(JI,JJ,ILM) = YD_PVC%MATS(JI,JJ,ILM)*(REAL(INS-1,JPRB)/REAL(INS,JPRB))  &
       & + (PGPBUF(JGP,JI)-YD_PVC%SAMPAV(JI,ILM))   &
       &  *(PGPBUF(JGP,JJ)-YD_PVC%SAMPAV(JJ,ILM))   &
       &  *(REAL(INS-1,JPRB)/(REAL(INS,JPRB)*REAL(INS,JPRB)))  
    ENDDO
  ENDDO

  YD_PVC%NSAMPS(ILM) = INS
  YD_PVC%SAMPAV(:,ILM) = YD_PVC%SAMPAV(:,ILM)            &
   & + (PGPBUF(JGP,:)-YD_PVC%SAMPAV(:,ILM))/REAL(INS,JPRB)  
ENDDO

IF (LHOOK) CALL DR_HOOK('UPDM',1,ZHOOK_HANDLE)
END SUBROUTINE UPDM

END SUBROUTINE SUJBWAVVC
