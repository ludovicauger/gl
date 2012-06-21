SUBROUTINE JGCORIAD(LDTOUQ,KSPSTA,KSPEND,KDIM,PCV)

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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,&
            &NSPEC2   ,NUMP     ,NS3D     ,NS2D
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,&
            &SPSP     ,SPA3     ,SPA2    ,SPGFL    ,SPA1
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
USE YOMJG    , ONLY : NGEOCOR
USE YOMCT0   , ONLY : NCONF     ,NPRTRV   ,LELAM
USE YOMMP    , ONLY : NSPEC2V
USE YOMWAVELET,ONLY : LJBWAVELET, N_WAVELET_SCALES, VCORVO
USE CONTROL_VECTORS
USE YOM_YGFL , ONLY : YGFL      ,YQ       ,YO3

IMPLICIT NONE

LOGICAL, INTENT(IN) :: LDTOUQ
INTEGER_M, INTENT(IN) :: KSPSTA, KSPEND, KDIM
REAL_B, INTENT(OUT) :: PCV(KDIM)

REAL_B :: ZSPVORG(NFLEVG,NSPEC2V), ZSPDIVG(NFLEVG,NSPEC2V)
REAL_B :: ZSPTG(NFLEVG,NSPEC2V),   ZSPGFLG(NFLEVG,NSPEC2V,YGFL%NUMSPFLDS)
REAL_B :: ZSPSP(NSPEC2V)

REAL_B, ALLOCATABLE :: ZSPA3(:,:,:),ZSPA2(:,:)

INTEGER_M :: JMLOC , IDIM, IM, ISP2END, ISP2STA, ISURDIM, JSCALE

INTERFACE
#include "jghcori.h"
#include "jgvcori.h"
#include "ejghcori.h"
#include "ejgvcori.h"
#include "trmtos.h"
#include "trstom.h"
END INTERFACE

!     ------------------------------------------------------------------

IF (LJBWAVELET .AND. NGEOCOR == 1) THEN

!           1.1  Loop over wavelet scales, applying vertical correlation

  ALLOCATE (ZSPA3(NFLSUR,NSPEC2,NS3D))
  ALLOCATE (ZSPA2(NSPEC2,NS2D))

  ZSPA3(:,:,:) = SPA3(:,:,:)
  ZSPA2(:,:)   = SPA2(:,:)

  DO JSCALE=N_WAVELET_SCALES+1,1,-1
    SPA3(:,:,:) = ZSPA3(:,:,:)
    SPA2(:,:)   = ZSPA2(:,:)
    CALL WAVXFORM (JSCALE,SPA3,SPA2)
    IF (VCORVO(JSCALE)%NPTOTG == 1) THEN
      CALL JBVCORG_SP ('Q',JSCALE)
    ELSE
      CALL JBVCOR_WAVELETAD ('Q',JSCALE)
    ENDIF
    CALL SPA2CV(SPA3,SPA2,KDIM,PCV,JSCALE)
  ENDDO

  DEALLOCATE (ZSPA3)
  DEALLOCATE (ZSPA2)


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

    CALL TRMTOS(SPVOR,SPDIV,SPT,SPGFL,SPSP,&
     &ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,&
     &1,.FALSE.)

!         1.2  Multiply by vertical correlations

    IF (LELAM) THEN
!              EJGVCORI is self-adjoint too

      CALL EJGVCORI(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,1,NSPEC2V)
    ELSE
!              JGVCORI is self-adjoint

      CALL JGVCORI(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,1,NSPEC2V)
    ENDIF

!         1.3  Transpose spectral data back to level structure

    CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,&
     &SPVOR,SPDIV,SPT,SPGFL,SPSP,&
     &1,.FALSE.,.FALSE.)
  ELSE
    IF (LELAM) THEN
      CALL EJGVCORI(SPVOR,SPDIV,SPT,SPGFL,SPSP,KSPSTA,KSPEND)
    ELSE
      CALL JGVCORI(SPVOR,SPDIV,SPT,SPGFL,SPSP,KSPSTA,KSPEND)
    ENDIF
  ENDIF

  IF (LELAM .AND. NCONF/100 == 1) SPA1(:,:) = _ZERO_

  CALL SPA2CV(SPA3,SPA2,KDIM,PCV,0)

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

  CALL SPA2CV(SPA3,SPA2,KDIM,PCV,0)

ELSE
  CALL ABOR1('UNAUTHORIZED NGEOCOR IN JGCOR')
ENDIF

RETURN
END SUBROUTINE JGCORIAD
