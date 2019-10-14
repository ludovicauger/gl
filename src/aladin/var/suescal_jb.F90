SUBROUTINE SUESCAL_JB (YDGEOMETRY, YDJBCTLVEC,YD_JB_STRUCT)

!**** *SUESCAL_JB*  - Initialize scalar product for Jb

!     Purpose.
!     --------
!           Initialize scalar product used for Jb

!**   Interface.
!     ----------
!        CALL SUESCAL_JB (YDGEOMETRY, YDJBCTLVEC,YD_JB_STRUCT)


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
!        Documentation of TL and AD for ALADIN

!     Author.
!     -------
!      Abdenour AMBAR 2018-03-09 (Split out from SUESCAL and based on SUSCAL_JB)

!     Modifications.
!     --------------
!
!    ----------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : NCONF    ,NCNTVAR  ,LGUESS   ,LNHDYN
USE YOMVAR   , ONLY : LINITCV
USE YOMJG    , ONLY : TYPE_JB_STRUCT  ! WJBCONF%LJBWAVELET, JB_DATA%SPJB
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)
USE CONTROL_VECTORS_COMM_MOD
USE JB_CONTROL_VECTORS_BASE_MOD, ONLY: JB_CONTROL_VECTOR

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),       INTENT(IN)   :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT), INTENT(INOUT):: YD_JB_STRUCT

TYPE(JB_CONTROL_VECTOR), POINTER :: YDJBCTLVEC

INTEGER(KIND=JPIM) :: IESCA, IN, II

INTEGER(KIND=JPIM) :: JJ

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
#include "abor1.intfb.h"
#include "scaljgg.intfb.h"
#include "escaljgs.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUESCAL_JB',0,ZHOOK_HANDLE)
ASSOCIATE( YDDIM=>YDGEOMETRY%YRDIM, YRLEP=>YDGEOMETRY%YRELAP, &
 & YRLAP=>YDGEOMETRY%YRLAP, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDVAB=>YDGEOMETRY%YRVAB)

ASSOCIATE( NFLEVL=>YDDIMV%NFLEVL, &
 & NUMP=>YDDIM%NUMP, NSPEC2=>YDDIM%NSPEC2, &
 & NPSP=>YDMP%NPSP, MYLEVS=>YDMP%MYLEVS)
!     ------------------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

CALL GSTATS(1830,0)

IF (LNHDYN) THEN
  ! * NH model not yet coded for NPDVAR=2; NVDVAR=3 or 4.
  !   for 3D model configurations calling SUESCAL (i.e. 131, 401, 501, 601, 801)
  CALL ABOR1('SUESCAL_JB: NH model not yet coded for the current configuration!')
ENDIF

YD_JB_STRUCT%JB_DATA%SPJB=1.0_JPRB

!*       1.4   3-D VARIATIONAL JOB

IF (NCONF == 131.AND.LGUESS)THEN
!        COMPUTE INNER PRODUCT FOR JG - grid point computations

  IF (NCNTVAR == 1) THEN
    CALL SCALJGG (YDGEOMETRY,YD_JB_STRUCT)
  ENDIF
!        COMPUTE INNER PRODUCT FOR JG - spectral space computations

  IF (.NOT. YD_JB_STRUCT%WJBCONF%LJBWAVELET) CALL ESCALJGS (YDGEOMETRY,YD_JB_STRUCT)
ENDIF

!*       1.5   FORECAST MODEL ENTROPY JOB
   !!! This was commented in CY43T2 due to crushes in conf 601 
!IF (NCONF==601 ) THEN
!  WRITE (NULOUT,*) 'UNPREDICTABLE COMPONENTS JOB: SCALAR PRODUCT IS SPECTRAL INNER PRODUCT'
!  NCNTVAR=2
!  CALL ESCALJGS (YDGEOMETRY,YD_JB_STRUCT)
!  NCNTVAR=1
!ENDIF
CALL GSTATS(1830,1)

!      -----------------------------------------------------------

!*       2.05  Initialize scalar product array.
!              --------------------------------

IF (LINITCV) THEN
  IF (YD_JB_STRUCT%WJBCONF%LJBWAVELET) THEN
    II=SIZE(YDJBCTLVEC%DATA)
    DO JJ=1,II
    YDJBCTLVEC%DATA(JJ)=1.0_JPRB
    ENDDO
  ELSE
    YDJBCTLVEC%DATA=YD_JB_STRUCT%JB_DATA%SPJB
  ENDIF
ENDIF

!     ------------------------------------------------------------------
9910 FORMAT(' >> Subroutine SUESCAL_JB <<')
9915 FORMAT(' - write SCALP in unit IESCA= ',I3)
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUESCAL_JB',1,ZHOOK_HANDLE)
END SUBROUTINE SUESCAL_JB
