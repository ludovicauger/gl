SUBROUTINE SQRTBINAD(YDGEOMETRY,YDCV,YDSPEC,PGP3,PGP2,YD_JB_STRUCT)

!**** *CVARU3IAD*    - TRANSFORMATION OF MODEL FIELDS  *ADJOINT*

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM X' TO X

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU3IAD*

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      W. HECKLEY    *ECMWF*   93-06-07

!     MODIFICATIONS.
!     --------------
!      02-08-05 Y.Tremolet   Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher      17-Mar-2004 Wavelet Jb
!      L.Isaksen     01-July2004 Replace stepo call by cvargpad call
!      M.Hamrud      08-Jan-2013 Remve JBSTRUCT%CONFIG%NGEOCOR == 2 option
!      M.Fisher      15-Feb-2013 JB_CONTROL_VECTORS
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden       May 2016  Remove redundant geometry arguments 
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMCT0   , ONLY : LELAM, NCONF
USE YEMVARGP , ONLY : LEVARGP
USE YOM_GRIB_CODES  , ONLY : NGRBQ, NGRBO3
USE JB_CONTROL_VECTORS_MOD, ONLY : JB_CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE

TYPE(GEOMETRY)         ,INTENT(IN)    :: YDGEOMETRY
TYPE(JB_CONTROL_VECTOR),INTENT(INOUT) :: YDCV 
TYPE(SPECTRAL_FIELD)   ,INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB)        ,INTENT(INOUT) :: PGP3(:,:,:), PGP2(:,:,:)
TYPE(TYPE_JB_STRUCT)   ,INTENT(IN)    :: YD_JB_STRUCT

INTEGER(KIND=JPIM) :: ILV,JLV,ISCALE,IPTJB,JFIELD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "jgcoriad.intfb.h"
#include "jgnrsi.intfb.h"
#include "cvargpad.intfb.h"
#include "spec_imzero.intfb.h"

!     ------------------------------------------------------------------

!*    3.    DE-NORMALISATION BY FORECAST ERRORS
!*          AND VERTICAL PROJECTIONS (OPTIONAL)
!*          -----------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTBINAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & MYLEVS=>YDMP%MYLEVS)

CALL SPEC_IMZERO(YDSPEC)

IF (NCONF  ==  131.AND. LELAM) THEN
   CALL JGNRSI(YDGEOMETRY%YRMP,YDSPEC,YD_JB_STRUCT)
ELSE
  IF (YD_JB_STRUCT%CONFIG%LSPFCE) THEN
    CALL JGNRSI(YDGEOMETRY%YRMP,YDSPEC,YD_JB_STRUCT)
  ELSE
    ISCALE=0
    CALL CVARGPAD(YDGEOMETRY,'X',ISCALE,YD_JB_STRUCT,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,PGP3,PGP2)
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
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED
!           ---------------------------------------------------

IF(YD_JB_STRUCT%CONFIG%NGEOCOR == 1) THEN
  CALL JGCORIAD(YDGEOMETRY,.TRUE.,1,NSPEC2,YDCV,YDSPEC,YD_JB_STRUCT)
ELSEIF(YD_JB_STRUCT%CONFIG%NGEOCOR == 2) THEN
  CALL ABOR1("SQRTB:YD_JB_STRUCT%CONFIG%NGEOCOR == 2 NO LONGER SUPPORTED")
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SQRTBINAD',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTBINAD
