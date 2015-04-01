SUBROUTINE SQRTBINAD(YDLAP,YDLEP,YDCV,YDSPEC,PGP3,PGP2)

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCT0   , ONLY : LELAM, NCONF
USE YEMVARGP , ONLY : LEVARGP
USE YOMMP    , ONLY : YRMP
USE YOMGRIB  , ONLY : NGRBQ, NGRBO3
USE YEMLAP   , ONLY : TLEP
USE YOMLAP   , ONLY : TLAP
USE JB_CONTROL_VECTORS_MOD, ONLY : JB_CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE

TYPE(TLEP),              INTENT(IN)    :: YDLEP
TYPE(TLAP),              INTENT(IN)    :: YDLAP
TYPE(JB_CONTROL_VECTOR), INTENT(INOUT) :: YDCV 
TYPE(SPECTRAL_FIELD),    INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB),         INTENT(INOUT) :: PGP3(:,:,:),PGP2(:,:,:)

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
ASSOCIATE(NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVL=>YRDIMV%NFLEVL, &
 & MYLEVS=>YRMP%MYLEVS)

CALL SPEC_IMZERO(YDSPEC)

IF (NCONF  ==  131.AND. LELAM) THEN
  IF (JB_STRUCT%CONFIG%LSPFCE.AND.(.NOT.LEVARGP)) THEN
    CALL JGNRSI(YDSPEC)
  ELSE
    ISCALE=0
    CALL CVARGPAD('X',ISCALE,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,PGP3,PGP2)
  ENDIF
ELSE
  IF (JB_STRUCT%CONFIG%LSPFCE) THEN
    CALL JGNRSI(YDSPEC)
  ELSE
    ISCALE=0
    CALL CVARGPAD('X',ISCALE,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,PGP3,PGP2)
    IF (JB_STRUCT%JB_DATA%LJGNRSGP) THEN
      DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
        IPTJB=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
        IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ .OR. &
          & JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
          DO JLV=1,NFLEVL
            ILV=MYLEVS(JLV)
            YDSPEC%SP3D(JLV,:,IPTJB)=YDSPEC%SP3D(JLV,:,IPTJB)* &
                        & JB_STRUCT%JB_DATA%FCEMN3D(ILV,IPTJB)
          ENDDO
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED
!           ---------------------------------------------------

IF(JB_STRUCT%CONFIG%NGEOCOR == 1) THEN
  CALL JGCORIAD(YDLAP,YDLEP,.TRUE.,1,NSPEC2,YDCV,YDSPEC)
ELSEIF(JB_STRUCT%CONFIG%NGEOCOR == 2) THEN
  CALL ABOR1("SQRTB:JB_STRUCT%CONFIG%NGEOCOR == 2 NO LONGER SUPPORTED")
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SQRTBINAD',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTBINAD
