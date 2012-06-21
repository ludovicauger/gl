SUBROUTINE JGCORAD(LDTOUQ,KSPSTA,KSPEND,KDIM,PCV)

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
!        Y.Tremolet   02-08-05  Use control_vectors.
!        M.Hamrud     03-08-01  GFL introduction
!        C.Fischer    03-09-30  GFL introduction for Aladin
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,&
            &NSPEC2   ,NUMP     ,NS3D     ,NS2D
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPGFL    ,&
            &SPSP     ,SPA3     ,SPA2     ,SPA1
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
USE YOMJG    , ONLY : NGEOCOR
USE YOMCT0   , ONLY : NCONF    ,LELAM
USE YOMMP    , ONLY : NSPEC2V
USE YOMWAVELET,ONLY : LJBWAVELET, N_WAVELET_SCALES, VCORVO
USE CONTROL_VECTORS
USE YOM_YGFL , ONLY : YGFL      ,YQ       ,YO3

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KSPSTA,KSPEND,KDIM
REAL_B, INTENT(IN) :: PCV(KDIM)
LOGICAL, INTENT(IN) :: LDTOUQ

REAL_B :: ZSPVORG(NFLEVG,NSPEC2V), ZSPDIVG(NFLEVG,NSPEC2V)
REAL_B :: ZSPTG(NFLEVG,NSPEC2V),   ZSPGFLG(NFLEVG,NSPEC2V,YGFL%NUMSPFLDS)
REAL_B :: ZSPSP(NSPEC2V)

REAL_B, ALLOCATABLE :: ZSPA3(:,:,:),ZSPA2(:,:)

INTEGER_M :: JMLOC , IDIM, IM, ISP2END, ISP2STA, ISURDIM, JSCALE

INTERFACE
#include "jghcor.h"
#include "jgvcor.h"
#include "ejghcor.h"
#include "ejgvcor.h"
#include "trmtos.h"
#include "trstom.h"
END INTERFACE




!     ------------------------------------------------------------------

IF (LJBWAVELET .AND. NGEOCOR == 1) THEN

  ALLOCATE (ZSPA3(NFLSUR,NSPEC2,NS3D))
  ALLOCATE (ZSPA2(NSPEC2,NS2D))

  ZSPA3(:,:,:) = _ZERO_
  ZSPA2(:,:)   = _ZERO_

  DO JSCALE=N_WAVELET_SCALES+1,1,-1
    SPA3(:,:,:) = _ZERO_
    SPA2(:,:)   = _ZERO_
    CALL CV2SPA(KDIM,PCV,SPA3,SPA2,JSCALE)
    IF (VCORVO(JSCALE)%NPTOTG == 1) THEN
      CALL JBVCORG_SP ('P',JSCALE)
    ELSE
      CALL JBVCOR_WAVELETAD ('P',JSCALE)
    ENDIF
    CALL WAVXFORM (JSCALE,SPA3,SPA2)

    ZSPA3(:,:,:) = ZSPA3(:,:,:) + SPA3(:,:,:)
    ZSPA2(:,:)   = ZSPA2(:,:)   + SPA2(:,:)
  ENDDO

  SPA3(:,:,:) = ZSPA3(:,:,:)
  SPA2(:,:)   = ZSPA2(:,:)

  DEALLOCATE (ZSPA3)
  DEALLOCATE (ZSPA2)

!*    1.    HOMOGENEOUS ISOTROPIC CORRELATIONS ON WORK SPHERE
!           -------------------------------------------------

ELSEIF(NGEOCOR == 1)THEN
  CALL CV2SPA(KDIM,PCV,SPA3,SPA2,0)

  IF (LELAM .AND. NCONF/100 == 1) SPA1(:,:) = _ZERO_

!       1.1  Multiply by horizontal & vertical correlations


!         Transpose spectral data to vertical columns

  CALL TRMTOS(SPVOR,SPDIV,SPT,SPGFL,SPSP,&
   &ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,&
   &1,.FALSE.)

  IF (LELAM) THEN
!                 EJGVCOR is self-adjoint too

    CALL EJGVCOR(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,1,NSPEC2V)
  ELSE
!                 JGVCOR is self-adjoint

    CALL JGVCOR(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,1,NSPEC2V)
  ENDIF

!         Transpose spectral data back to level structure

  CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,&
   &SPVOR,SPDIV,SPT,SPGFL,SPSP,&
   &1,.FALSE.,.FALSE.)

!                 JGHCOR is self-adjoint

  IF (LELAM) THEN
    CALL EJGHCOR(LDTOUQ,SPVOR,SPDIV,SPT,SPGFL,SPSP,KSPSTA,KSPEND,NVALUE)
  ELSE
    CALL JGHCOR(LDTOUQ,SPVOR,SPDIV,SPT,SPGFL,SPSP,KSPSTA,KSPEND,NVALUE)
  ENDIF
!*    2.    HOMOGENEOUS ISOTROPIC CORRELS ON DESTRETCHED SPHERE
!           ---------------------------------------------------

ELSEIF(NGEOCOR == 2)THEN

  CALL CV2SPA(KDIM,PCV,SPA3,SPA2,0)

!        2.1 Work array dimensioning and overdimensioning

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

!        2.4  Vertical correls on work sphere (not for nonsep case)

    CALL JGVCOR(SPVOR,SPDIV,SPT,SPGFL,SPSP,ISP2STA,ISP2END)

!        2.3  Horizontal correls on destretched sphere

    CALL JGHCOSAD(LDTOUQ,IDIM,IM,ISP2STA,ISP2END)

  ENDDO

ELSE
  CALL ABOR1('UNAUTHORIZED NGEOCOR IN JGCORAD')
ENDIF

RETURN
END SUBROUTINE JGCORAD
