SUBROUTINE JGCORIAD(YDGEOMETRY,YDLAP,YDLEP,LDTOUQ,KSPSTA,KSPEND,YDCV,YDSPEC,YD_JB_STRUCT)

!**** *JGCORIAD*    - INTERFACE TO MULTIPLICATION/DIVISION
!*                    BY SQRT OF INVERSE CORRELATION MATRIX

!     PURPOSE.
!     --------

!        MULTIPLICATION/DIVISION OF NORMALISED
!        BACKGROUND ERRORS IN SPECTRAL SPACE BY
!        SQRT OF INVERSE CORRELATION MATRIX

!**   INTERFACE.
!     ----------

!        *CALL* *JGCORIAD*

!        INPUT:
!                LDTOUQ : .TRUE. The Q field may be modified
!                         .FALSE. The Q field is not touched
!                KSPSTA : First spectral coefficients handled
!                KSPEND : Last spectral columns handled

!     METHOD.
!     -------
!        For each zonal wave number M, divide by square root of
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
!      Y.Tremolet   02-08-05 Use control_vectors.
!      M.Hamrud     03-08-01 GFL introduction
!      C.Fischer    03-09-30 GFL introduction for Aladin
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      M.Fisher      17-Mar-2004 Wavelet Jb
!      A.Deckmyn     01-Oct-2008 LAM-wavelet Jb
!      M.Fisher      15-Feb-2013 JB_CONROL_VECTORS and CVA_DATA
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YEMLAP   , ONLY : TLEP
USE YOMLAP   , ONLY : TLAP
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMMP0   , ONLY : NPRTRV
USE YOMCT0   , ONLY : NCONF, LELAM
USE YOMCVA   , ONLY : CVA_DATA
USE JB_CONTROL_VECTORS_MOD, ONLY : JB_CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)          :: YDGEOMETRY
TYPE(TLEP),              INTENT(IN)    :: YDLEP
TYPE(TLAP),              INTENT(IN)    :: YDLAP
LOGICAL,                 INTENT(IN)    :: LDTOUQ 
INTEGER(KIND=JPIM),      INTENT(IN)    :: KSPSTA 
INTEGER(KIND=JPIM),      INTENT(IN)    :: KSPEND 
TYPE(JB_CONTROL_VECTOR), INTENT(INOUT) :: YDCV 
TYPE(SPECTRAL_FIELD),    INTENT(INOUT) :: YDSPEC
TYPE(TYPE_JB_STRUCT),    INTENT(IN)    :: YD_JB_STRUCT

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSP3DG(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRMP%NSPEC2V,CVA_DATA%NVA3D)
REAL(KIND=JPRB) :: ZSP2DG(YDGEOMETRY%YRMP%NSPEC2V,CVA_DATA%NVA2D)
REAL(KIND=JPRB) :: ZSP(YDGEOMETRY%YRDIM%NSPEC2,CVA_DATA%NVA2D)
REAL(KIND=JPRB), ALLOCATABLE :: ZGP2(:,:,:),ZGP3(:,:,:)

INTEGER(KIND=JPIM) :: JSCALE
LOGICAL :: LLSELECT3D(CVA_DATA%NVA3D), LLSELECT2D(CVA_DATA%NVA2D)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "ejghcori.intfb.h"
#include "jbvcor_waveletinad.intfb.h"
#include "jghcori.intfb.h"
#include "jgvcor.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"
#include "ejbwav_gp2wav.intfb.h"
#include "ejbwav_h2v.intfb.h"
#include "ejbwav_hcori.intfb.h"
#include "ejbwav_vcori.intfb.h"
#include "ejbwav_wav2cv.intfb.h"
#include "etransdir_jbad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGCORIAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & NPSP=>YDMP%NPSP, NSPEC2V=>YDMP%NSPEC2V)

!     ------------------------------------------------------------------

IF (YD_JB_STRUCT%WJBCONF%LJBWAVELET .AND. YD_JB_STRUCT%CONFIG%NGEOCOR == 1) THEN
  IF (.NOT. LELAM) THEN
!           1.1  Loop over wavelet scales, applying vertical correlation

    YDCV%DATA(:) = 0.0_JPRB

    DO JSCALE=YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1,1,-1
      CALL JBVCOR_WAVELETINAD(YDGEOMETRY,JSCALE,YDCV,YDSPEC%SP3D,YDSPEC%SP2D,YD_JB_STRUCT)
    ENDDO
  ELSE ! LAM wavelets
! we have to go via GP!
    ALLOCATE(ZGP3(NPROMA,CVA_DATA%NVA3D*NFLEVG,NGPBLKS))
    ALLOCATE(ZGP2(NPROMA,CVA_DATA%NVA2D,NGPBLKS))
    YDSPEC%SP1D=0.0_JPRB
    CALL ETRANSDIR_JBAD(YDGEOMETRY,0,YDSPEC%SP3D, YDSPEC%SP2D, YDSPEC%SP1D,ZGP3,ZGP2,YD_JB_STRUCT)
    CALL EJBWAV_GP2WAV(YDGEOMETRY,ZGP2,ZGP3)
    DEALLOCATE(ZGP2,ZGP3)
    CALL EJBWAV_HCORI
    CALL EJBWAV_H2V(YDGEOMETRY%YRDIMV)
    CALL EJBWAV_VCORI(YDGEOMETRY%YRDIMV)
    CALL EJBWAV_WAV2CV(YDGEOMETRY%YRDIMV,YDCV%DATA,SIZE(YDCV%DATA))
  ENDIF

!*    1.    HOMOGENEOUS ISOTROPIC CORRELATIONS ON WORK SPHERE
!           -------------------------------------------------

ELSEIF(YD_JB_STRUCT%CONFIG%NGEOCOR == 1)THEN

!       1.4  Multiply by horizontal horizontal correlations
!            JGHCORI is self-adjoint

  IF (LELAM) THEN
    CALL EJGHCORI(YDGEOMETRY,LDTOUQ,YDSPEC%SP3D,YDSPEC%SP2D,KSPSTA,KSPEND,YDLAP%NVALUE,YDLEP%MVALUE,YD_JB_STRUCT)
  ELSE
    CALL JGHCORI(YDGEOMETRY,LDTOUQ,YDSPEC%SP3D,YDSPEC%SP2D,KSPSTA,KSPEND,YDLAP%NVALUE,YD_JB_STRUCT)
  ENDIF 

  IF (NPRTRV > 1) THEN

!         1.1  Transpose spectral data to vertical columns

    LLSELECT3D(:)=.TRUE.
    LLSELECT2D(:)=.TRUE.
    IF (NPSP==1) ZSP=YDSPEC%SP2D
    CALL TRMTOS(YDGEOMETRY,PSPSEL3D=YDSPEC%SP3D,PSPSEL2D=ZSP,&
               & PSPSEL3DG=ZSP3DG,PSPSEL2DG=ZSP2DG,&
               & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)

!         1.2  Multiply by vertical correlations

!              EJGVCORI is self-adjoint too

!              JGVCOR is self-adjoint

    CALL JGVCOR(YDGEOMETRY,YDLAP,YDLEP,ZSP3DG,ZSP2DG,1,NSPEC2V,.FALSE.,YD_JB_STRUCT)

!         1.3  Transpose spectral data back to level structure

    CALL TRSTOM(YDGEOMETRY,PSPSEL3DG=ZSP3DG,PSPSEL2DG=ZSP2DG,&
               & PSPSEL3D=YDSPEC%SP3D,PSPSEL2D=ZSP,&
               & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)
    IF (NPSP==1) YDSPEC%SP2D=ZSP

  ELSE
      CALL JGVCOR(YDGEOMETRY,YDLAP,YDLEP,YDSPEC%SP3D,YDSPEC%SP2D,KSPSTA,KSPEND,.FALSE.,YD_JB_STRUCT)
  ENDIF

  IF (LELAM .AND. NCONF/100 == 1) YDSPEC%SP1D(:,:) = 0.0_JPRB

  YDCV%DATA=YDSPEC

!*    2.    HOMOGENEOUS ISOTROPIC CORRELS ON DESTRETCHED SPHERE
!           ---------------------------------------------------

ELSEIF(YD_JB_STRUCT%CONFIG%NGEOCOR == 2)THEN
  CALL ABOR1("JGCORIAD:YD_JB_STRUCT%CONFIG%NGEOCOR == 2 NO LONGER SUPPORTED")
ELSE
  CALL ABOR1('UNAUTHORIZED YD_JB_STRUCT%CONFIG%NGEOCOR IN JGCOR')
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('JGCORIAD',1,ZHOOK_HANDLE)
END SUBROUTINE JGCORIAD
