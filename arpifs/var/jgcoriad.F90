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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,&
 & NSPEC2   ,NUMP
USE YOMSPJB  , ONLY : SPVORJB  ,SPDIVJB  ,SPTJB    ,&
 & SPSPJB   ,SPA3JB   ,SPA2JB  ,SPGFLJB  ,SPA1JB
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
REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V),ZSPGFLG(NFLEVG,NSPEC2V,YGFL%NUMSPFLDSJB)
REAL(KIND=JPRB) :: ZSPSPG(NSPEC2V)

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
    CALL JBVCOR_WAVELETINAD (JSCALE,YD_PCV,SPA3JB,SPA2JB)
  ENDDO

!*    1.    HOMOGENEOUS ISOTROPIC CORRELATIONS ON WORK SPHERE
!           -------------------------------------------------

ELSEIF(NGEOCOR == 1)THEN

!       1.4  Multiply by horizontal horizontal correlations
!            JGHCORI is self-adjoint

  IF (LELAM) THEN
    CALL EJGHCORI(LDTOUQ,SPVORJB,SPDIVJB,SPTJB,SPGFLJB,SPSPJB,KSPSTA,KSPEND,&
     & NVALUE)
  ELSE
    CALL JGHCORI(LDTOUQ,SPVORJB,SPDIVJB,SPTJB,SPGFLJB,SPSPJB,KSPSTA,KSPEND,&
     & NVALUE)
  ENDIF 

  IF (NPRTRV > 1) THEN

!         1.1  Transpose spectral data to vertical columns

    CALL TRMTOS(PSPVOR=SPVORJB,PSPDIV=SPDIVJB,PSPT=SPTJB,PSPGFL=SPGFLJB,&
     & PSPSP=SPSPJB,PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,&
     & PSPTG=ZSPTG,PSPGFLG=ZSPGFLG,PSPSPG=ZSPSPG)

!         1.2  Multiply by vertical correlations

    IF (LELAM) THEN
!              EJGVCORI is self-adjoint too

      CALL EJGVCORI(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,1,NSPEC2V)
    ELSE
!              JGVCORI is self-adjoint

      CALL JGVCORI(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,1,NSPEC2V)
    ENDIF

!         1.3  Transpose spectral data back to level structure

    CALL TRSTOM(PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,PSPGFLG=ZSPGFLG,&
     & PSPSPG=ZSPSPG,&
     & PSPVOR=SPVORJB,PSPDIV=SPDIVJB,PSPT=SPTJB,PSPGFL=SPGFLJB,PSPSP=SPSPJB)
  ELSE
    IF (LELAM) THEN
      CALL EJGVCORI(SPVORJB,SPDIVJB,SPTJB,SPGFLJB,SPSPJB,KSPSTA,KSPEND)
    ELSE
      CALL JGVCORI(SPVORJB,SPDIVJB,SPTJB,SPGFLJB,SPSPJB,KSPSTA,KSPEND)
    ENDIF
  ENDIF

  IF (LELAM .AND. NCONF/100 == 1) SPA1JB(:,:) = 0.0_JPRB

  CALL SPA2CV(SPA3JB,SPA2JB,SIZE(YD_PCV%initcv),YD_PCV%initcv,0)

!*    2.    HOMOGENEOUS ISOTROPIC CORRELS ON DESTRETCHED SPHERE
!           ---------------------------------------------------

ELSEIF(NGEOCOR == 2)THEN

!       2.1 Work array dimensioning and overdimensioning

  IDIM=3*NFLEVL
  IF(LDTOUQ .AND. YQ%LSPJB) IDIM=IDIM+NFLEVL
  IF(YO3%LSPJB) IDIM=IDIM+NFLEVL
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

    CALL JGVCORI(SPVORJB,SPDIVJB,SPTJB,SPGFLJB,SPSPJB,ISP2STA,ISP2END)

  ENDDO

  CALL SPA2CV(SPA3JB,SPA2JB,SIZE(YD_PCV%initcv),YD_PCV%initcv,0)

ELSE
  CALL ABOR1('UNAUTHORIZED NGEOCOR IN JGCOR')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGCORIAD',1,ZHOOK_HANDLE)
END SUBROUTINE JGCORIAD
