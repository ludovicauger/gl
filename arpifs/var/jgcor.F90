SUBROUTINE JGCOR(LDTOUQ,KSPSTA,KSPEND,PVAZX)

!**** *JGCOR*    - INTERFACE TO MULTIPLICATION/DIVISION
!*                 BY SQRT OF CORRELATION MATRIX

!     PURPOSE.
!     --------

!        MULTIPLICATION/DIVISION OF NORMALISED
!        BACKGROUND ERRORS IN SPECTRAL SPACE BY
!        SQRT OF CORRELATION MATRIX

!**   INTERFACE.
!     ----------

!        *CALL* *JGCOR*

!        INPUT:
!                LDTOUQ : .TRUE. The Q field may be modified
!                         .FALSE. The Q field is not touched
!                KSPSTA : First spectral coefficients handled
!                KSPEND : Last spectral columns handled
!        OUTPUT:
!                PVAZX

!     METHOD.
!     -------
!        For each spectral coefficient multiply by square root of
!              1) horizontal correlations
!              2) vertical correlations

!     EXTERNALS.
!     ----------
!        JGHCOR, JGVCOR, JGHCOS

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        F. Bouttier   *CNRM/GMAP*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL     94-10-07
!        L. Isaksen   95-06-06  Reordering of spectral arrays
!        Mats Hamrud  95-12-15  Remove NFGM .ne. 1, cleaning
!        L. Isaksen   96-05-05  Adapted for Message Passing
!        F.Bouttier   96-16-12  John Derber's balance option
!        E.Holm       97-08-20  Ozone included
!        S.Issara     97-05-09  3DVAR ALADIN
!        M.Siroka     98-05-04  phasing new Jb + ALADIN
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,&
            &NSPEC2   ,NUMP     ,LSPO3    ,NS3D     ,NS2D
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
            &SPO3     ,SPSP     ,SPA3     ,SPA2
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
USE YOMJG    , ONLY : LNOQ     ,NGEOCOR
USE YOMCT0   , ONLY : NCONF    ,NPRTRV   ,LELAM
USE YOMMUL   , ONLY : M
USE YOMMP    , ONLY : NSPEC2V
USE YOMWAVELET,ONLY : LJBWAVELET, N_WAVELET_SCALES, MSCALE
USE YEMSP    , ONLY : SPA1
USE YOMCAIN  , ONLY : CAININ
USE YEMECAIN , ONLY : ECAININ
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KSPEND
INTEGER_M :: KSPSTA



TYPE (distributed_vector), INTENT(OUT) :: PVAZX
LOGICAL LDTOUQ

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, ICOUNT, IDIM, IM, ISP2END, ISP2STA, ISURDIM, JSCALE


INTERFACE
#include "jghcor.h"
#include "jgvcor.h"
#include "ejghcor.h"
#include "ejgvcor.h"
#include "trmtos.h"
#include "trstom.h"
END INTERFACE

REAL_B :: ZSPVORG(NFLEVG,NSPEC2V), ZSPDIVG(NFLEVG,NSPEC2V)
REAL_B :: ZSPTG(NFLEVG,NSPEC2V),   ZSPQG(NFLEVG,NSPEC2V)
REAL_B :: ZSPO3G(NFLEVG,NSPEC2V),  ZSPSP(NSPEC2V)

REAL_B, ALLOCATABLE :: ZSPA3(:,:,:),ZSPA2(:,:)

!     ------------------------------------------------------------------

!*    1.    HOMOGENEOUS ISOTROPIC CORRELATIONS ON WORK SPHERE
!           -------------------------------------------------

IF (LJBWAVELET .AND. NGEOCOR == 1) THEN

!           1.1  Multiply by horizontal correlations

  CALL JGHCOR(LDTOUQ,SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,KSPSTA,KSPEND,NVALUE)

!           1.2  Loop over wavelet scales, applying vertical correlation

  ALLOCATE (ZSPA3(NFLSUR,NSPEC2,NS3D))
  ALLOCATE (ZSPA2(NSPEC2,NS2D))

  ZSPA3(:,:,:) = SPA3(:,:,:)
  ZSPA2(:,:)   = SPA2(:,:)

  DO JSCALE=1,N_WAVELET_SCALES+1
    MSCALE=JSCALE
    SPA3(:,:,:) = ZSPA3(:,:,:)
    SPA2(:,:)   = ZSPA2(:,:)
    CALL WAVXFORM (JSCALE,SPA3,SPA2)
    CALL STEPO ('0AA00PAG0')
    CALL CAININ (PVAZX,JSCALE)
  ENDDO

  DEALLOCATE (ZSPA3)
  DEALLOCATE (ZSPA2)

ELSEIF(NGEOCOR == 1)THEN

!           1.1  Multiply by horizontal correlations

  IF (LELAM) THEN
    CALL EJGHCOR(LDTOUQ,SPVOR,SPDIV,SPT,SPQ,SPSP,KSPSTA,KSPEND,NVALUE)
  ELSE
    CALL JGHCOR(LDTOUQ,SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,KSPSTA,KSPEND,NVALUE)
  ENDIF
  IF (NPRTRV > 1) THEN

!           1.2  Transpose spectral data to vertical columns

    IBUFLEN=MAX( ((5*NFLSUR+1)*NSPEC2) , (5*NFLEVG+1)*NSPEC2V )

    CALL TRMTOS(SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,&
     &ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSP,&
     &IBUFLEN,1,.FALSE.)

!           1.3  Multiply by vertical correlations

    IF (LELAM) THEN
      CALL EJGVCOR(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPSP,1,NSPEC2V)
    ELSE
      CALL JGVCOR(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSP,1,NSPEC2V)
    ENDIF
!           1.4  Transpose spectral data back to level structure

    CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSP,&
     &SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,&
     &IBUFLEN,1,.FALSE.,.FALSE.)
  ELSE
    IF (LELAM) THEN
      CALL EJGVCOR(SPVOR,SPDIV,SPT,SPQ,SPSP,KSPSTA,KSPEND)
    ELSE
      CALL JGVCOR(SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,KSPSTA,KSPEND)
    ENDIF
  ENDIF

  IF (LELAM) THEN
    IF (NCONF/100 == 1) SPA1(:,:) = _ZERO_
    CALL ECAININ  (PVAZX)
  ELSE
    CALL CAININ  (PVAZX)
  ENDIF

!*    2.    HOMOGENEOUS ISOTROPIC CORRELS ON DESTRETCHED SPHERE
!           ---------------------------------------------------

ELSEIF(NGEOCOR == 2)THEN

!        2.1 Work array dimensioning and overdimensioning

  IDIM=3*NFLEVL
  IF(LDTOUQ .AND. .NOT.LNOQ) IDIM=IDIM+NFLEVL
  IF(LSPO3) IDIM=IDIM+NFLEVL
  ISURDIM=1-MOD(IDIM,2)
  IDIM=IDIM+ISURDIM

!        2.2  Multitasking loop on M

  DO
    ICOUNT=INCINT(M,1)
    IF(ICOUNT > NUMP) EXIT
    IM=MYMS(ICOUNT)
    ISP2STA=NASM0(IM)
    ISP2END=NASM0(IM)+2*(NSMAX+1-IM)-1

!         2.3  Horizontal correls on destretched sphere

    CALL JGHCOS(LDTOUQ,IDIM,IM,ISP2STA,ISP2END)

!         2.4  Vertical correls on work sphere (not for nonsep case)

    CALL JGVCOR(SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,ISP2STA,ISP2END)

  ENDDO

  CALL CAININ  (PVAZX)

ELSE
  CALL ABOR1('UNAUTHORIZED NGEOCOR IN JGCOR')
ENDIF

RETURN
END SUBROUTINE JGCOR
