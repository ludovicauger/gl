SUBROUTINE ERELSPE(KPDG,POCE,PREL,PSPCM)

#ifdef DOC
!**** *ERELSPE*

!     PURPOSE.
!     --------

!        This routine calculates a spectral orography from an orography on
!     a grid. The new orography minimizes a cost function which is not
!     uniform over the region.

!**   INTERFACE.
!     ----------

!    *CALL* *ERELSPE ( KPDG, POCE, PREL, PSPCM )*

!       *KPDG*        - Number of grid points
!       *PREL*        - Orography
!       *POCE*        - Fraction of ocean
!       *PSPCM*       - Threshold used to define ocean on the grid

!     METHOD.
!     -------

!        The function to minimize is the weighted average of the square
!     differences between the actual (grid point) and the spectrally
!     expanded orography.
!        This routine calls the minimization subroutine *M1QN3* which uses
!     the gradient of the function with respect to the spectral coefficients.

!     EXTERNALS.
!     ----------

!        INIPZ
!        SIMREL
!        APLM1G
!        ESPEREE
!        EREESPE
!        ECHKREL

!     AUTHOR.
!     -------

!        P. Le Moigne :  95/02/28

!     MODIFICATIONS.
!     --------------

!        L. Gerard, 970617 : reactivation pour AL06
!        D. Giard , 980122 : updating, debugging
!        P. Le Moigne , 980929 : minimization parallelized.
!        D. Giard , 990611 : biperiodisation already performed
!        V. Ivanovici, 990921 : call of ECHKREL
!        D. Giard, 000915 : PREL as input only
!    R. El Khatib : 01-12-06 Cleaning sm variables
!         03-04-07: C. Fischer - use control_vector type (phasing for CY26)

#endif

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV    ,XENM
USE YOMDIM   , ONLY : NSEFRE   ,NSPEC2
USE YOMGEM   , ONLY : NGPTOT
USE YOMLAP   , ONLY : NSPINDX
USE YOMCLA   , ONLY : LNEWORO3 ,NDIAOR
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPDG

!     DUMMY REAL SCALARS
REAL_B :: PSPCM

!     DUMMY ARRAYS
REAL_B :: POCE(KPDG),PREL(KPDG)


!     LOCAL ARRAYS
REAL_B :: ZRNM(NSPEC2),ZREV(NGPTOT)
TYPE(control_vector) :: ZXRNM,ZXSNM

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBID, IMODE, IRZ, ITERMAX, JS

!     LOCAL REAL SCALARS
REAL_B :: ZDF1, ZF, ZRXMIN


!     ------------------------------------------------------------------

!*    1. SAVING THE ACTUAL OROGRAPHY FOR C+I+E DOMAIN
!        --------------------------------------------

ZREV(:)=XREV(:)

!     ------------------------------------------------------------------

!*    2. DEFINING THE WEIGHTS
!        --------------------

CALL INIPZ(POCE,PSPCM,KPDG)

!     ------------------------------------------------------------------

!*    3. OPTIMIZING THE SPECTRAL OROGRAPHY
!        ---------------------------------

!*    COMPUTE INITIAL SPECTRAL COEFFICIENTS FOR OROGRAPHY

CALL EREESPE(1,1,ZRNM,ZREV)

!     Reorder from model state form to control variable form
!cf: this is now useless since in control_vector type, the coeff are ordered
! the same way in the state and control vector spaces (zrnm could be cleaned).
! Anyhow, this copy is nothing else than a call cain under camouflage.

!DO JS=1,NSEFRE
!  XRNM(JS)=ZRNM(NSPINDX(JS))
!ENDDO
XRNM(:)=ZRNM(:)

!*    COMPUTE THE USUAL ENVELOPE OROGRAPHY IF REQUIRED

IF (LNEWORO3 .AND. NDIAOR == 2) THEN
  LNEWORO3=.FALSE.

!*    SAVE GRID-POINT OROGRAPHY

  ZREV(:)=XREV(:)

!*    CALCULATION OF THE FUNCTION FOR THE INITIAL ARGUMENT

  ZF  = _ZERO_
  IBID= 0
  CALL ALLOCATE_CTLVEC(ZXRNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
  CALL ALLOCATE_CTLVEC(ZXSNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
  ZXRNM=XRNM
  ZXSNM=XSNM

  CALL SIMREL(IBID,NSEFRE,ZXRNM,ZF,ZXSNM,0)

!cf: the simple assignment should be enough, since 923 is monoprocessor,
! but there is a call abort in assign_cv_ar for the (global) case ...
! Anyhow, I keep the simple way, hoping that SIZE(xrnm)==zxrnm%nsizel here.
! The alternative way (via allgather_ctlvec) can be found in aplm1g.
  XRNM=ZXRNM
  XSNM=ZXSNM
  CALL DEALLOCATE_CTLVEC(ZXRNM)
  CALL DEALLOCATE_CTLVEC(ZXSNM)

  WRITE(NULOUT,9001 ) ZF

!*    FIRST MINIMISATION WITHOUT NEW TERM

  ZRXMIN = 3.E-5_JPRB
  ZDF1   = ZF
  IMODE  = 0
  ITERMAX= 600
  IRZ= 4*NSEFRE + NSEFRE*(NSEFRE+1)/2 + 1000
  IF (IRZ > 1000000 ) IRZ= 6*NSEFRE + 1000

  CALL APLM1G(ZF,ZRXMIN,ZDF1,IMODE,ITERMAX,IRZ)

!*    DISTANCE BETWEEN MEAN AND (FITTED) INITIAL OROGRAPHIES

  CALL ECHKREL(1)

!*    Reorder from model state form to control variable form
!cf: useless with control_vector type

!  DO JS=1,NSEFRE
!    XRNM(JS)=ZRNM(NSPINDX(JS))
!  ENDDO
  XRNM(:)=ZRNM(:)

  XREV(:)=ZREV(:)

  LNEWORO3=.TRUE.
ENDIF

IF (NDIAOR == 1) CALL ECHKREL(1) 

!*    CALCULATION OF THE FUNCTION FOR THE INITIAL ARGUMENT

ZF  = _ZERO_
IBID= 0
CALL ALLOCATE_CTLVEC(ZXRNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
CALL ALLOCATE_CTLVEC(ZXSNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
ZXRNM=XRNM
ZXSNM=XSNM

CALL SIMREL(IBID,NSEFRE,ZXRNM,ZF,ZXSNM,0)

!cf: see my comment above concerning the ctl_vec to array assignment
XRNM=ZXRNM
XSNM=ZXSNM
CALL DEALLOCATE_CTLVEC(ZXRNM)
CALL DEALLOCATE_CTLVEC(ZXSNM)

WRITE(NULOUT,9002 ) ZF

!*    MINIMISATION 

ZRXMIN = 3.E-5_JPRB
ZDF1   = ZF
IMODE  = 0
ITERMAX= 600
IRZ= 4*NSEFRE + NSEFRE*(NSEFRE+1)/2 + 1000
IF (IRZ > 1000000 ) IRZ= 6*NSEFRE + 1000

CALL APLM1G(ZF,ZRXMIN,ZDF1,IMODE,ITERMAX,IRZ)

!*    DISTANCE BETWEEN MEAN AND FINAL OROGRAPHIES

IF (NDIAOR >= 1) CALL ECHKREL(2)

!*    RETURN TO GRID-POINT SPACE
!     First reorder from control variable form to model state form
!cf: useless with control_vector type

!DO JS=1,NSEFRE
!  ZRNM(NSPINDX(JS))=XRNM(JS)
!ENDDO
ZRNM(:)=XRNM(:)

CALL ESPEREE(1,1,ZRNM,XREV)

!     ------------------------------------------------------------------

9001 FORMAT(' INITIAL VALUE FOR STD ENVELOPE ',E12.5)
9002 FORMAT(' INITIAL VALUE ',E12.5)

RETURN
END SUBROUTINE ERELSPE
