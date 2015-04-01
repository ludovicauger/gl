SUBROUTINE JGCORAD(YDLAP,YDLEP,LDTOUQ,KSPSTA,KSPEND,YDCV,YDSPEC)

!**** *JGCORAD*    - INTERFACE TO MULTIPLICATION/DIVISION
!*                   BY SQRT OF CORRELATION MATRIX

!     PURPOSE.
!     --------

!        MULTIPLICATION/DIVISION OF NORMALISED
!        BACKGROUND ERRORS IN SPECTRAL SPACE BY
!        SQRT OF CORRELATION MATRIX

!**   INTERFACE.
!     ----------

!        *CALL* *JGCORAD*

!        INPUT:
!                LDTOUQ : .TRUE. The Q field may be modified
!                         .FALSE. The Q field is not touched
!                KSPSTA : First spectral coefficients handled
!                KSPEND : Last spectral columns handled

!     METHOD.
!     -------
!        For each zonal wave number M, multiply by square root of
!              1) horizontal correlations
!              2) vertical correlations

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      F. Bouttier   *CNRM/GMAP*
!      ORIGINAL     94-10-07

!     MODIFICATIONS.
!     --------------
!      Y.Tremolet   02-08-05  Use control_vectors.
!      M.Hamrud     03-08-01  GFL introduction
!      C.Fischer    03-09-30  GFL introduction for Aladin
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      M.Fisher      17-Mar-2004 Wavelet Jb
!      M.Hamrud      08-Jan-2013 Remve JBSTRUCT%CONFIG%NGEOCOR == 2 option
!      M.Fisher      15-Feb-2013 JB_CONTROL_VECTORS and CVA_DATA
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YEMLAP   , ONLY : TLEP
USE YOMLAP   , ONLY : TLAP
USE YOMJG    , ONLY : JB_STRUCT
USE YOMMP0   , ONLY : NPRTRV
USE YOMCT0   , ONLY : NCONF, LELAM
USE YOMMP    , ONLY : YRMP
USE YOMCVA   , ONLY : CVA_DATA
USE JB_CONTROL_VECTORS_MOD, ONLY : JB_CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLEP),              INTENT(IN)    :: YDLEP
TYPE(TLAP),              INTENT(IN)    :: YDLAP
LOGICAL,                 INTENT(IN)    :: LDTOUQ 
INTEGER(KIND=JPIM),      INTENT(IN)    :: KSPSTA 
INTEGER(KIND=JPIM),      INTENT(IN)    :: KSPEND 
TYPE(JB_CONTROL_VECTOR), INTENT(IN)    :: YDCV 
TYPE(SPECTRAL_FIELD),    INTENT(INOUT) :: YDSPEC

REAL(KIND=JPRB) :: ZSP3DG(YRDIMV%NFLEVG,YRMP%NSPEC2V,CVA_DATA%NVA3D)
REAL(KIND=JPRB) :: ZSP2DG(YRMP%NSPEC2V,CVA_DATA%NVA2D)
REAL(KIND=JPRB) :: ZSP(YRDIM%NSPEC2,CVA_DATA%NVA2D)

INTEGER(KIND=JPIM) :: JSCALE
LOGICAL :: LLSELECT3D(CVA_DATA%NVA3D), LLSELECT2D(CVA_DATA%NVA2D)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "ejghcor.intfb.h"
#include "jbvcor_waveletad.intfb.h"
#include "jghcor.intfb.h"
#include "jgvcor.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGCORAD',0,ZHOOK_HANDLE)
ASSOCIATE(NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLSUR=>YRDIMV%NFLSUR, &
 & NPSP=>YRMP%NPSP, NSPEC2V=>YRMP%NSPEC2V)

!     ------------------------------------------------------------------

IF (JB_STRUCT%WJBCONF%LJBWAVELET .AND. JB_STRUCT%CONFIG%NGEOCOR == 1) THEN

  YDSPEC=0.0_JPRB

  DO JSCALE=1,JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1
    CALL JBVCOR_WAVELETAD (JSCALE,YDCV,YDSPEC%SP3D,YDSPEC%SP2D)
  ENDDO

!*    1.    HOMOGENEOUS ISOTROPIC CORRELATIONS ON WORK SPHERE
!           -------------------------------------------------

ELSEIF(JB_STRUCT%CONFIG%NGEOCOR == 1)THEN
  YDSPEC=YDCV%data

  IF (LELAM .AND. NCONF/100 == 1) YDSPEC%SP1D(:,:) = 0.0_JPRB

!       1.1  Multiply by horizontal & vertical correlations

  IF (NPRTRV > 1) THEN
!         Transpose spectral data to vertical columns

    LLSELECT3D(:)=.TRUE.
    LLSELECT2D(:)=.TRUE.
    IF (NPSP==1) ZSP=YDSPEC%SP2D
    CALL TRMTOS (PSPSEL3D=YDSPEC%SP3D,PSPSEL2D=ZSP, &
               & PSPSEL3DG=ZSP3DG,PSPSEL2DG=ZSP2DG, &
               & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D) 


!                 JGVCOR is self-adjoint

    CALL JGVCOR(YDLAP,YDLEP,ZSP3DG,ZSP2DG,1,NSPEC2V,.TRUE.)

!         Transpose spectral data back to level structure

    CALL TRSTOM (PSPSEL3DG=ZSP3DG,PSPSEL2DG=ZSP2DG, &
               & PSPSEL3D=YDSPEC%SP3D,PSPSEL2D=ZSP, &
               & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)
    IF (NPSP==1) YDSPEC%SP2D=ZSP

  ELSE
      CALL JGVCOR(YDLAP,YDLEP,YDSPEC%SP3D,YDSPEC%SP2D,KSPSTA,KSPEND,.TRUE.)
  ENDIF

!                 JGHCOR is self-adjoint

  IF (LELAM) THEN
    CALL EJGHCOR(LDTOUQ,YDSPEC%SP3D,YDSPEC%SP2D,KSPSTA,KSPEND,YDLAP%NVALUE,YDLEP%MVALUE)
  ELSE
    CALL JGHCOR(LDTOUQ,YDSPEC%SP3D,YDSPEC%SP2D,KSPSTA,KSPEND,YDLAP%NVALUE)
  ENDIF
!*    2.    HOMOGENEOUS ISOTROPIC CORRELS ON DESTRETCHED SPHERE
!           ---------------------------------------------------

ELSEIF(JB_STRUCT%CONFIG%NGEOCOR == 2)THEN
  CALL ABOR1("JGHCORAD:JB_STRUCT%CONFIG%NGEOCOR == 2 NO LONGER SUPPORTED")
ELSE
  CALL ABOR1('UNAUTHORIZED JB_STRUCT%CONFIG%NGEOCOR IN JGCORAD')
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('JGCORAD',1,ZHOOK_HANDLE)
END SUBROUTINE JGCORAD
