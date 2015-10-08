SUBROUTINE SQRTBIN(YDGEOMETRY,YDLAP,YDLEP,YDCV,YDSPEC,PGP3,PGP2,YD_JB_STRUCT)

!**** *CVARU3I*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM X' TO X

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU3I*

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *CVARGPTL* - division by forecast errors - grid-point space
!             *JGNRSI* - division by forecast errors spectral space
!             *JGCORI*- multiplication by SQRT of correlations (multitasked)

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      W. HECKLEY    *ECMWF*   93-07-06

!     MODIFICATIONS.
!     --------------
!      01-09-14 E.Holm       Move forecast error division to STEPOTL
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher      17-03-2004 Wavelet Jb
!      Y.Bouteloup   28-02-2005 Change call to stepotl (see below for explanation)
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
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)          :: YDGEOMETRY
TYPE(TLEP),              INTENT(IN)    :: YDLEP
TYPE(TLAP),              INTENT(IN)    :: YDLAP
TYPE(JB_CONTROL_VECTOR), INTENT(IN)    :: YDCV 
TYPE(SPECTRAL_FIELD),    INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB),         INTENT(OUT)   :: PGP3(:,:,:),PGP2(:,:,:)
TYPE(TYPE_JB_STRUCT),    INTENT(IN)    :: YD_JB_STRUCT

INTEGER(KIND=JPIM) :: ILV,JLV,ISCALE,IPTJB,JFIELD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cvargptl.intfb.h"
#include "jgcori.intfb.h"
#include "jgnrsi.intfb.h"
#include "spec_imzero.intfb.h"

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED OVER 
!           M FOR STRETCHED ROTATED COORDINATES  (NGEOCOR.EQ.2) OR
!           SUBSET OF SPECTRAL COEFFICIENTS FOR ALL OTHER CASES
!           ---------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SQRTBIN',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & MYLEVS=>YDMP%MYLEVS)

IF(YD_JB_STRUCT%CONFIG%NGEOCOR == 1) THEN
  CALL JGCORI(YDGEOMETRY,YDLAP,YDLEP,.TRUE.,1,NSPEC2,YDCV,YDSPEC,YD_JB_STRUCT)
ELSEIF(YD_JB_STRUCT%CONFIG%NGEOCOR == 2)THEN
  CALL ABOR1("SQRTB:YD_JB_STRUCT%CONFIG%NGEOCOR == 2 NO LONGER SUPPORTED")
ENDIF

!     ------------------------------------------------------------------

!*    3.    DE-NORMALISATION BY FORECAST ERRORS
!*          AND VERTICAL PROJECTIONS (OPTIONAL)
!*          -----------------------------------

IF (NCONF  ==  131.AND. LELAM) THEN
  IF (YD_JB_STRUCT%CONFIG%LSPFCE.AND.(.NOT.LEVARGP)) THEN
    CALL JGNRSI(YDGEOMETRY%YRMP,YDSPEC,YD_JB_STRUCT)
  ELSE
    ISCALE=0
    CALL CVARGPTL(YDGEOMETRY,'X',ISCALE,YD_JB_STRUCT,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,PGP3,PGP2)
  ENDIF
ELSE
  IF (YD_JB_STRUCT%CONFIG%LSPFCE) THEN
    CALL JGNRSI(YDGEOMETRY%YRMP,YDSPEC,YD_JB_STRUCT)
  ELSE
    IF (YD_JB_STRUCT%JB_DATA%LJGNRSGP) THEN
      DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
        IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
        IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ .OR.&
          & YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
          DO JLV=1,NFLEVL
            ILV=MYLEVS(JLV)
            YDSPEC%SP3D(JLV,:,IPTJB)=YDSPEC%SP3D(JLV,:,IPTJB)*&
                       & YD_JB_STRUCT%JB_DATA%FCEMN3D(ILV,IPTJB)
          ENDDO
        ENDIF
      ENDDO
    ENDIF
    ISCALE=0
    CALL CVARGPTL(YDGEOMETRY,'X',ISCALE,YD_JB_STRUCT,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,PGP3,PGP2)
  ENDIF
ENDIF

CALL SPEC_IMZERO(YDSPEC)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SQRTBIN',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTBIN
