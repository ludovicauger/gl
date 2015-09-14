SUBROUTINE SQRTB(YDGEOMETRY,YDLAP,YDLEP,YDSPEC,YDCV,YD_JB_STRUCT)

!**** *CVARU3*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM X TO X'

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU3*
!        OUTPUT: YDVAZX

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *CVARGPTL*- division by forecast errors - grid-point space
!             *JGNRS*  - division by forecast errors spectral space
!             *JGCOR*  - multiplication by SQRT of correlations (multitasked)

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      W. HECKLEY    *ECMWF*   07:06:93

!     MODIFICATIONS.
!     --------------
!      01-09-14 E.Holm       Move forecast error division to STEPOTL
!      02-08-05 Y.Tremolet   Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher      17-Mar-2004 Wavelet Jb
!      L.Isaksen     01-July2004 Replace stepo call by cvargptl call
!      M.Hamrud      08-Jan-2013 Remve JBSTRUCT%CONFIG%NGEOCOR == 2 option
!      M.Fisher      15-Feb-2013 JB_CONTROL_VECTORS
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMCT0   , ONLY : LELAM, NCONF
USE YEMVARGP , ONLY : LEVARGP
USE YOMGRIB  , ONLY : NGRBQ, NGRBO3
USE YEMLAP   , ONLY : TLEP
USE YOMLAP   , ONLY : TLAP
USE JB_CONTROL_VECTORS_MOD, ONLY : JB_CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD, ONLY :ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)          :: YDGEOMETRY
TYPE(TLEP),              INTENT(IN)    :: YDLEP
TYPE(TLAP),              INTENT(IN)    :: YDLAP
TYPE(SPECTRAL_FIELD),    INTENT(INOUT) :: YDSPEC
TYPE(JB_CONTROL_VECTOR), INTENT(INOUT) :: YDCV 
TYPE(TYPE_JB_STRUCT)   , INTENT(IN)    :: YD_JB_STRUCT

INTEGER(KIND=JPIM) :: ILV,JLV,ISCALE,IPTJB,JFIELD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "jgcor.intfb.h"
#include "jgnrs.intfb.h"
#include "cvargptl.intfb.h"
#include "spec_imzero.intfb.h"

!     ------------------------------------------------------------------

!*    1.    DIVIDE BY FORECAST ERRORS
!           -------------------------

IF (LHOOK) CALL DR_HOOK('SQRTB',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & MYLEVS=>YDMP%MYLEVS)

CALL SPEC_IMZERO(YDSPEC)

IF (NCONF  ==  131.AND. LELAM) THEN
  IF (YD_JB_STRUCT%CONFIG%LSPFCE.AND.(.NOT.LEVARGP)) THEN
    CALL JGNRS(YDGEOMETRY%YRMP,YDSPEC,YD_JB_STRUCT)
  ELSE
    ISCALE=0
    CALL CVARGPTL(YDGEOMETRY,'G',ISCALE,YD_JB_STRUCT,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)
  ENDIF
ELSE
  IF (YD_JB_STRUCT%CONFIG%LSPFCE) THEN
    CALL JGNRS(YDGEOMETRY%YRMP,YDSPEC,YD_JB_STRUCT)
  ELSE
    ISCALE=0
    CALL CVARGPTL(YDGEOMETRY,'G',ISCALE,YD_JB_STRUCT,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)
    IF (YD_JB_STRUCT%JB_DATA%LJGNRSGP) THEN
      DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
        IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
        IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ .OR.&
          & YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
          DO JLV=1,NFLEVL
            ILV=MYLEVS(JLV)
            YDSPEC%SP3D(JLV,:,IPTJB)=YDSPEC%SP3D(JLV,:,IPTJB)/&
                                & YD_JB_STRUCT%JB_DATA%FCEMN3D(ILV,IPTJB)
          ENDDO
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED OVER 
!           M FOR STRETCHED ROTATED COORDITATES  (NGEOCOR.EQ.2) OR
!           SUBSET OF SPECTRAL COEFFICIENTS FOR ALL OTHER CASES
!           ---------------------------------------------------

IF(YD_JB_STRUCT%CONFIG%NGEOCOR == 1) THEN
  CALL JGCOR(YDGEOMETRY,YDLAP,YDLEP,.TRUE.,1,NSPEC2,YDCV,YDSPEC,YD_JB_STRUCT)
ELSEIF(YD_JB_STRUCT%CONFIG%NGEOCOR == 2)THEN
  CALL ABOR1("SQRTB:YD_JB_STRUCT%CONFIG%NGEOCOR == 2 NO LONGER SUPPORTED")
ELSE
  CALL ABOR1('UNAUTHORIZED YD_JB_STRUCT%CONFIG%NGEOCOR IN SQRTB')
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SQRTB',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTB
