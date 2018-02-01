SUBROUTINE SUSCAL_JB(YDGEOMETRY,YDJBCTLVEC,YD_JB_STRUCT,YDCVA_DATA)

!**** *SUSCAL_JB*  - Initialize scalar product for Jb

!     Purpose.
!     --------
!           Initialize scalar product used for Jb

!**   Interface.
!     ----------
!        CALL SUSCAL_JB (YDJBCTLVEC,YD_JB_STRUCT)


!        Explicit arguments :
!        --------------------
!           YDJBCTLVEC     - (OUT)   The diagonal of the scalar product weight matrix
!           YD_JB_STRUCT   - (INOUT) Jb structure

!        Implicit arguments :
!        --------------------
!        Too many

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mike Fisher 2015-09-09 (split out from SUSCAL)

!     Modifications.
!     --------------

!    ----------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : NCONF, NCNTVAR, LGUESS
USE YOMCVA   , ONLY : CVA_DATA_TYPE
USE YOMVAR   , ONLY : LINITCV
USE YOMMP0   , ONLY : MY_REGION_NS, MY_REGION_EW
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)
USE JB_CONTROL_VECTORS_BASE_MOD, ONLY: JB_CONTROL_VECTOR

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT),INTENT(INOUT) :: YD_JB_STRUCT
TYPE(CVA_DATA_TYPE) ,INTENT(IN)    :: YDCVA_DATA

TYPE(JB_CONTROL_VECTOR), POINTER :: YDJBCTLVEC

INTEGER(KIND=JPIM) :: JLEV, JSCALE, JLON,&
 & ISTLON, IENDLON, ILATG, JGLAT, IOFF1, IOFF2, IOFF3, JFLD

REAL(KIND=JPRB) :: ZGAW
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "abor1.intfb.h"
#include "scaljgg.intfb.h"
#include "scaljgs.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSCAL_JB',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA, NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)

!      -----------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

CALL GSTATS(1830,0)
YD_JB_STRUCT%JB_DATA%SPJB = 1.0_JPRB

!*       1.5   3-D VARIATIONAL JOB

IF (NCONF == 131 .AND. LGUESS) THEN
!        COMPUTE INNER PRODUCT FOR JG - grid point computations
  IF (NCNTVAR == 1) THEN
    IF (YD_JB_STRUCT%WJBCONF%LJBWAVELET) CALL ABOR1 ('WAVELET JB IS INCOMPATIBLE WITH NCNTVAR==1')
    CALL SCALJGG (YDGEOMETRY,YD_JB_STRUCT)
  ENDIF

!        COMPUTE INNER PRODUCT FOR JG - spectral space computations

  IF (.NOT. YD_JB_STRUCT%WJBCONF%LJBWAVELET) CALL SCALJGS (YDGEOMETRY,YD_JB_STRUCT)
ENDIF


CALL GSTATS(1830,1)

!      -----------------------------------------------------------

!*       2.05  Initialize scalar product array.
!              --------------------------------

IF (LINITCV) THEN
  IF (YD_JB_STRUCT%WJBCONF%LJBWAVELET) THEN
    YDJBCTLVEC%DATA = 0.0_JPRB

    DO JSCALE=1,YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1
      IOFF1=0
      IOFF3=0
      ILATG=YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%NPTRFLOFF
      DO JGLAT=YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%NFRSTLAT(MY_REGION_NS),&
         & YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%NLSTLAT(MY_REGION_NS)  

        ILATG=ILATG+1
        ISTLON  = YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%NSTA(ILATG,MY_REGION_EW)
        IENDLON = ISTLON-1 + YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%NONL(ILATG,MY_REGION_EW)
        ZGAW = YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%GW(JGLAT)/YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%NLOENG(JGLAT)
 
        DO JLON=ISTLON,IENDLON

          IOFF2=0
          DO JFLD=1,YDCVA_DATA%NVA3D
            DO JLEV=1,NFLEVG
              YDJBCTLVEC%DATA(YDJBCTLVEC%IBGN_SCALE(JSCALE)+IOFF1+IOFF2+IOFF3) = ZGAW
              IOFF2=IOFF2+NPROMA
            ENDDO
          ENDDO
          DO JFLD=1,YDCVA_DATA%NVA2D
            YDJBCTLVEC%DATA(YDJBCTLVEC%IBGN_SCALE(JSCALE)+IOFF1+IOFF2+IOFF3) = ZGAW
            IOFF2=IOFF2+NPROMA
          ENDDO

          IOFF1=IOFF1+1

          IF (MOD(IOFF1,NPROMA)==0) THEN
            IOFF1=0
            IOFF3=IOFF3 + NPROMA*(NFLEVG*YDCVA_DATA%NVA3D+YDCVA_DATA%NVA2D)
          ENDIF

        ENDDO
      ENDDO
    ENDDO
  ELSE
    YDJBCTLVEC%DATA=YD_JB_STRUCT%JB_DATA%SPJB
  ENDIF
ENDIF

!      -----------------------------------------------------------
9910 FORMAT(' >> Subroutine SUSCAL_JB <<')
9915 FORMAT(' - write SCALP in unit IESCA= ',I3)
!      -----------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSCAL_JB',1,ZHOOK_HANDLE)
END SUBROUTINE SUSCAL_JB
