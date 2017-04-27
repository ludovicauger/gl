SUBROUTINE JBVCOORD_INTERPOLATE_AD(YDGEOMETRY,CDCONF,KNUMB,KSTGLO,PGP3JB,PGP2JB,YD_JB_STRUCT)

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
!       Input/Output:
!       PGP3JB - 3d gridpoint fields (=transform of SPA3JB)
!       PGP2JB - 2d gridpoint fields (=transform of SPA2JB)

!     Author:  M. Fisher    *ECMWF*
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 2000-03-09.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        E.Holm        20-Oct-2005 Introduce PGP3JB and PGP2JB
!        M.Fisher      15-Feb-2013 CVA_DATA
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMCVA   , ONLY : CVA_DATA

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
CHARACTER(LEN=1)    ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGP3JB(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,CVA_DATA%NVA3D)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGP2JB(YDGEOMETRY%YRDIM%NPROMA,CVA_DATA%NVA2D)
TYPE(TYPE_JB_STRUCT),INTENT(IN)    :: YD_JB_STRUCT

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JFLD, IST, ISTC, IEND, IENDC, IDIRECTION
REAL(KIND=JPRB) :: ZINTER(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
 &  Z_LEVEL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCOORD_INTERPOLATE_AD',0,ZHOOK_HANDLE)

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

!       Read the fractional level numbers from the buffer

Z_LEVEL (:,:,1) = YD_JB_STRUCT%JB_DATA%GPBUF_JBVCOORD (:,                          1:  YDGEOMETRY%YRDIMV%NFLEVG, &
 &                                                     1+(KSTGLO-1)/YDGEOMETRY%YRDIM%NPROMA)
Z_LEVEL (:,:,2) = YD_JB_STRUCT%JB_DATA%GPBUF_JBVCOORD (:, YDGEOMETRY%YRDIMV%NFLEVG+1:2*YDGEOMETRY%YRDIMV%NFLEVG, &
 &                                                     1+(KSTGLO-1)/YDGEOMETRY%YRDIM%NPROMA)


!       Interpolate all fields in PGP3JB

DO JFLD = 1, CVA_DATA%NVA3D
  CALL TE_INTERP_AD (ZINTER,PGP3JB(:,:,JFLD))
  PGP3JB(:,:,JFLD)=ZINTER(:,:)
ENDDO

IF (LHOOK) CALL DR_HOOK('JBVCOORD_INTERPOLATE_AD',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CONTAINS
SUBROUTINE TE_INTERP_AD (PIN_AD,POUT_AD)

REAL(KIND=JPRB), INTENT(OUT) :: PIN_AD (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB), INTENT(IN)  :: POUT_AD(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZALPHA
INTEGER(KIND=JPIM) :: JROF, JLEV, IABOVE, IBELOW
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('JBVCOORD_INTERPOLATE_AD:TE_INTERP_AD',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)

PIN_AD(IST:IEND,:) = 0.0_JPRB

DO JLEV=NFLEVG,1,-1
  DO JROF=IST,IEND
    IABOVE = MAX(INT(Z_LEVEL(JROF,JLEV,IDIRECTION)),1)
    IBELOW = MIN(IABOVE+1,NFLEVG)
    ZALPHA = Z_LEVEL(JROF,JLEV,IDIRECTION) - REAL(IABOVE,JPRB)
    
    IF (IABOVE == 1 .OR. IBELOW == NFLEVG) THEN
!---        adjoint of linear interpolation

      PIN_AD(JROF,IBELOW) = PIN_AD(JROF,IBELOW)&
       & +  ZALPHA    *POUT_AD(JROF,JLEV)  
      PIN_AD(JROF,IABOVE) = PIN_AD(JROF,IABOVE)&
       & +(1.0_JPRB-ZALPHA)*POUT_AD(JROF,JLEV)  
    ELSE
!---        adjoint of cubic fit to the nearest 4 points
      PIN_AD(JROF,IABOVE-1) = PIN_AD(JROF,IABOVE-1)&
       & - ZALPHA * (ZALPHA-1.0_JPRB) * (ZALPHA-2.0_JPRB)&
       & * POUT_AD(JROF,JLEV) / 6.0_JPRB   
   
      PIN_AD(JROF,IABOVE) = PIN_AD(JROF,IABOVE)&
       & + (ZALPHA+1.0_JPRB) * (ZALPHA-1.0_JPRB) * (ZALPHA-2.0_JPRB)&
       & * POUT_AD(JROF,JLEV) * 0.5_JPRB  
   
      PIN_AD(JROF,IBELOW) = PIN_AD(JROF,IBELOW)&
       & - (ZALPHA+1.0_JPRB) * ZALPHA * (ZALPHA-2.0_JPRB)&
       & * POUT_AD(JROF,JLEV) * 0.5_JPRB  
   
      PIN_AD(JROF,IBELOW+1) = PIN_AD(JROF,IBELOW+1)&
       & + (ZALPHA+1.0_JPRB) * ZALPHA * (ZALPHA-1.0_JPRB)&
       & * POUT_AD(JROF,JLEV) / 6.0_JPRB  
    ENDIF
  ENDDO
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('JBVCOORD_INTERPOLATE_AD:TE_INTERP_AD',1,ZHOOK_HANDLE)
END SUBROUTINE TE_INTERP_AD

!     ------------------------------------------------------------------
END SUBROUTINE JBVCOORD_INTERPOLATE_AD

