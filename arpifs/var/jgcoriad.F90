SUBROUTINE JGCORIAD(LDTOUQ,KSPSTA,KSPEND,YD_PCV)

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
!        JGHCORIAD, JGVCORI, JGHCOSIAD

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        F. Bouttier   *CNRM/GMAP*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL     94-10-07
!        L. Isaksen   95-06-06 Reordering of spectral arrays
!        Mats Hamrud  95-12-15 Remove NFGM .ne. 1, cleaning
!        L. Isaksen   96-05-05 Adapted for Message Passing
!        E.Holm       97-08-20 Ozone included
!        S. Issara    97-05-20 ALADIN 3DVAR
!        M. Siroka    98-05-04 phasing new Jb + ALADIN
!        Y.Tremolet   02-08-05 Use control_vectors.
!        M.Hamrud     03-08-01 GFL introduction
!        C.Fischer    03-09-30 GFL introduction for Aladin
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        M.Fisher      17-Mar-2004 Wavelet Jb
!        K. Yessad     08-Feb-2005 NH in ARPEGE
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,&
 & NSPEC2   ,NUMP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,&
 & SPSP     ,SPA3     ,SPA2    ,SPGFL    ,SPA1  
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
USE YOMJG    , ONLY : NGEOCOR
USE YOMCT0   , ONLY : NCONF     ,NPRTRV   ,LELAM
USE YOMMP    , ONLY : NSPEC2V
USE YOMWAVELET,ONLY : LJBWAVELET, N_WAVELET_SCALES
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE YOM_YGFL , ONLY : YGFL      ,YQ       ,YO3

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDTOUQ 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEND 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PCV 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSPVORG(NFLEVG,NSPEC2V), ZSPDIVG(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V),   ZSPGFLG(NFLEVG,NSPEC2V,YGFL%NUMSPFLDS)
REAL(KIND=JPRB) :: ZSPSP(NSPEC2V)

REAL(KIND=JPRB) :: ZDUML_SPD(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUML_SVD(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUML_SVDAUX(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUMG_SPD(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZDUMG_SVD(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZDUMG_SVDAUX(NFLEVG,NSPEC2V)

INTEGER(KIND=JPIM) :: JMLOC , IDIM, IM, ISP2END, ISP2STA, ISURDIM, JSCALE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "ejghcori.intfb.h"
#include "ejgvcori.intfb.h"
#include "jbvcor_waveletinad.intfb.h"
#include "jghcori.intfb.h"
#include "jgvcori.intfb.h"
#include "jghcosiad.intfb.h"
#include "spa2cv.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGCORIAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (LJBWAVELET .AND. NGEOCOR == 1) THEN

!           1.1  Loop over wavelet scales, applying vertical correlation

  YD_PCV%initcv(:) = 0.0_JPRB

  DO JSCALE=N_WAVELET_SCALES+1,1,-1
    CALL JBVCOR_WAVELETINAD (JSCALE,YD_PCV,SPA3,SPA2)
  ENDDO

!*    1.    HOMOGENEOUS ISOTROPIC CORRELATIONS ON WORK SPHERE
!           -------------------------------------------------

ELSEIF(NGEOCOR == 1)THEN

!       1.4  Multiply by horizontal horizontal correlations
!            JGHCORI is self-adjoint

  IF (LELAM) THEN
    CALL EJGHCORI(LDTOUQ,SPVOR,SPDIV,SPT,SPGFL,SPSP,KSPSTA,KSPEND,NVALUE)
  ELSE
    CALL JGHCORI(LDTOUQ,SPVOR,SPDIV,SPT,SPGFL,SPSP,KSPSTA,KSPEND,NVALUE)
  ENDIF 

  IF (NPRTRV > 1) THEN

!         1.1  Transpose spectral data to vertical columns

    CALL TRMTOS(&
     & SPVOR,SPDIV,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,SPGFL,SPSP,&
     & ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZSPGFLG,ZSPSP,&
     & 1,.FALSE.)  

!         1.2  Multiply by vertical correlations

    IF (LELAM) THEN
!              EJGVCORI is self-adjoint too

      CALL EJGVCORI(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,1,NSPEC2V)
    ELSE
!              JGVCORI is self-adjoint

      CALL JGVCORI(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,1,NSPEC2V)
    ENDIF

!         1.3  Transpose spectral data back to level structure

    CALL TRSTOM(&
     & ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZSPGFLG,ZSPSP,&
     & SPVOR,SPDIV,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,SPGFL,SPSP,&
     & 1,.FALSE.,.FALSE.)  
  ELSE
    IF (LELAM) THEN
      CALL EJGVCORI(SPVOR,SPDIV,SPT,SPGFL,SPSP,KSPSTA,KSPEND)
    ELSE
      CALL JGVCORI(SPVOR,SPDIV,SPT,SPGFL,SPSP,KSPSTA,KSPEND)
    ENDIF
  ENDIF

  IF (LELAM .AND. NCONF/100 == 1) SPA1(:,:) = 0.0_JPRB

  CALL SPA2CV(SPA3,SPA2,SIZE(YD_PCV%initcv),YD_PCV%initcv,0)

!*    2.    HOMOGENEOUS ISOTROPIC CORRELS ON DESTRETCHED SPHERE
!           ---------------------------------------------------

ELSEIF(NGEOCOR == 2)THEN

!       2.1 Work array dimensioning and overdimensioning

  IDIM=3*NFLEVL
  IF(LDTOUQ .AND. YQ%LSP) IDIM=IDIM+NFLEVL
  IF(YO3%LSP) IDIM=IDIM+NFLEVL
  ISURDIM=1-MOD(IDIM,2)
  IDIM=IDIM+ISURDIM

!        2.2  Multitasking loop on M

  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ISP2STA=NASM0(IM)
    ISP2END=NASM0(IM)+2*(NSMAX+1-IM)-1

!         2.4  Horizontal correls on destretched sphere

    CALL JGHCOSIAD(LDTOUQ,IDIM,IM,ISP2STA,ISP2END)

!         2.3  Vertical correls on work sphere (not for nonsep case)

    CALL JGVCORI(SPVOR,SPDIV,SPT,SPGFL,SPSP,ISP2STA,ISP2END)

  ENDDO

  CALL SPA2CV(SPA3,SPA2,SIZE(YD_PCV%initcv),YD_PCV%initcv,0)

ELSE
  CALL ABOR1('UNAUTHORIZED NGEOCOR IN JGCOR')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('JGCORIAD',1,ZHOOK_HANDLE)
END SUBROUTINE JGCORIAD
