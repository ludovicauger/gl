SUBROUTINE JGCORAD(LDTOUQ,KSPSTA,KSPEND,PVAZG)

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
!        JGHCORAD, JGVCOR, JGHCOSAD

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
!        E. Holm      97-08-20  Ozone included
!        S. Issara    97-05-16  3DVAR ALADIN
!        M. Siroka    98-05-04  phasing new Jb + ALADIN
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,&
            &NSPEC2   ,NUMP     ,LSPO3    ,NS3D     ,NS2D
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
            &SPO3     ,SPSP     ,SPA3     ,SPA2
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
USE YOMJG    , ONLY : LNOQ     ,NGEOCOR
USE YOMCT0   , ONLY : NCONF    ,LMESSP   ,LELAM
USE YOMMUL   , ONLY : M
USE YOMMP    , ONLY : NSPEC2V
USE YOMWAVELET,ONLY : LJBWAVELET, N_WAVELET_SCALES, MSCALE
USE YEMSP    , ONLY : SPA1
USE YOMCAIN  , ONLY : CAININAD
USE YEMECAIN , ONLY : ECAININAD
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KSPEND
INTEGER_M :: KSPSTA



TYPE (distributed_vector), INTENT(INOUT) :: PVAZG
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

IF (LJBWAVELET .AND. NGEOCOR == 1) THEN

  ALLOCATE (ZSPA3(NFLSUR,NSPEC2,NS3D))
  ALLOCATE (ZSPA2(NSPEC2,NS2D))

  ZSPA3(:,:,:) = _ZERO_
  ZSPA2(:,:)   = _ZERO_

  DO JSCALE=N_WAVELET_SCALES+1,1,-1
    MSCALE=JSCALE
    SPA3(:,:,:) = _ZERO_
    SPA2(:,:)   = _ZERO_
    CALL CAININAD (PVAZG,JSCALE)
    CALL STEPOAD ('0AA00PAG0')
    CALL WAVXFORM (JSCALE,SPA3,SPA2)

    ZSPA3(:,:,:) = ZSPA3(:,:,:) + SPA3(:,:,:)
    ZSPA2(:,:)   = ZSPA2(:,:)   + SPA2(:,:)
  ENDDO

  SPA3(:,:,:) = ZSPA3(:,:,:)
  SPA2(:,:)   = ZSPA2(:,:)

  DEALLOCATE (ZSPA3)
  DEALLOCATE (ZSPA2)

!                 JGHCOR is self-adjoint

  CALL JGHCOR(LDTOUQ,SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,KSPSTA,KSPEND,NVALUE)


!*    1.    HOMOGENEOUS ISOTROPIC CORRELATIONS ON WORK SPHERE
!           -------------------------------------------------

ELSEIF(NGEOCOR == 1)THEN
  IF (LELAM) THEN
    CALL ECAININAD (PVAZG)
    IF (NCONF/100 == 1) SPA1(:,:) = _ZERO_
  ELSE
    CALL CAININAD (PVAZG)
  ENDIF

!       1.1  Multiply by horizontal & vertical correlations

  IF (LMESSP) THEN

!         Transpose spectral data to vertical columns

    IBUFLEN=MAX( ((5*NFLSUR+1)*NSPEC2) , (5*NFLEVG+1)*NSPEC2V )

    CALL TRMTOS(SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,&
     &ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSP,&
     &IBUFLEN,1,.FALSE.)

    IF (LELAM) THEN
!                 EJGVCOR is self-adjoint too

      CALL EJGVCOR(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPSP,1,NSPEC2V)
    ELSE
!                 JGVCOR is self-adjoint

      CALL JGVCOR(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSP,1,NSPEC2V)
    ENDIF

!         Transpose spectral data back to level structure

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

!                 JGHCOR is self-adjoint

  IF (LELAM) THEN
    CALL EJGHCOR(LDTOUQ,SPVOR,SPDIV,SPT,SPQ,SPSP,KSPSTA,KSPEND,NVALUE)
  ELSE
    CALL JGHCOR(LDTOUQ,SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,KSPSTA,KSPEND,NVALUE)
  ENDIF
!*    2.    HOMOGENEOUS ISOTROPIC CORRELS ON DESTRETCHED SPHERE
!           ---------------------------------------------------

ELSEIF(NGEOCOR == 2)THEN

  CALL CAININAD (PVAZG)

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

!        2.4  Vertical correls on work sphere (not for nonsep case)

    CALL JGVCOR(SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,ISP2STA,ISP2END)

!        2.3  Horizontal correls on destretched sphere

    CALL JGHCOSAD(LDTOUQ,IDIM,IM,ISP2STA,ISP2END)

  ENDDO

ELSE
  CALL ABOR1('UNAUTHORIZED NGEOCOR IN JGCORAD')
ENDIF

RETURN
END SUBROUTINE JGCORAD


