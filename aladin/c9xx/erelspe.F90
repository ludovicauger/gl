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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        L. Gerard, 970617 : reactivation pour AL06
!        D. Giard , 980122 : updating, debugging
!        P. Le Moigne , 980929 : minimization parallelized.
!        D. Giard , 990611 : biperiodisation already performed
!        V. Ivanovici, 990921 : call of ECHKREL
!        D. Giard, 000915 : PREL as input only
!    R. El Khatib : 01-12-06 Cleaning sm variables
!         03-04-07: C. Fischer - use control_vector type (phasing for CY26)

#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV    
USE YOMDIM   , ONLY : NSEFRE   ,NSPEC2
USE YOMGEM   , ONLY : NGPTOT
USE YOMCLA   , ONLY : LNEWORO3 ,NDIAOR
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KPDG! UNDETERMINED INTENT 
REAL(KIND=JPRB)                  :: POCE(KPDG) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PREL(KPDG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSPCM ! UNDETERMINED INTENT
!     DUMMY ARRAYS
REAL(KIND=JPRB) :: ZRNM(NSPEC2),ZREV(NGPTOT)
TYPE(control_vector) :: YL_ZXRNM,YL_ZXSNM

INTEGER(KIND=JPIM) :: IBID, IMODE, IRZ, ITERMAX

REAL(KIND=JPRB) :: ZDF1, ZF, ZRXMIN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "aplm1g.intfb.h"
#include "echkrel.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "inipz.intfb.h"
#include "simrel.intfb.h"

!     ------------------------------------------------------------------

!*    1. SAVING THE ACTUAL OROGRAPHY FOR C+I+E DOMAIN
!        --------------------------------------------

IF (LHOOK) CALL DR_HOOK('ERELSPE',0,ZHOOK_HANDLE)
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

  ZF  = 0.0_JPRB
  IBID= 0
  CALL ALLOCATE_CTLVEC(YL_ZXRNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
  CALL ALLOCATE_CTLVEC(YL_ZXSNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
  YL_ZXRNM=XRNM
  YL_ZXSNM=XSNM

  CALL SIMREL(IBID,NSEFRE,YL_ZXRNM,ZF,YL_ZXSNM,0)

!cf: the simple assignment should be enough, since 923 is monoprocessor,
! but there is a call abort in assign_cv_ar for the (global) case ...
! Anyhow, I keep the simple way, hoping that SIZE(xrnm)==zxrnm%nsizel here.
! The alternative way (via allgather_ctlvec) can be found in aplm1g.
  XRNM=YL_ZXRNM
  XSNM=YL_ZXSNM
  CALL DEALLOCATE_CTLVEC(YL_ZXRNM)
  CALL DEALLOCATE_CTLVEC(YL_ZXSNM)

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

ZF  = 0.0_JPRB
IBID= 0
CALL ALLOCATE_CTLVEC(YL_ZXRNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
CALL ALLOCATE_CTLVEC(YL_ZXSNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
YL_ZXRNM=XRNM
YL_ZXSNM=XSNM

CALL SIMREL(IBID,NSEFRE,YL_ZXRNM,ZF,YL_ZXSNM,0)

!cf: see my comment above concerning the ctl_vec to array assignment
XRNM=YL_ZXRNM
XSNM=YL_ZXSNM
CALL DEALLOCATE_CTLVEC(YL_ZXRNM)
CALL DEALLOCATE_CTLVEC(YL_ZXSNM)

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

IF (LHOOK) CALL DR_HOOK('ERELSPE',1,ZHOOK_HANDLE)
END SUBROUTINE ERELSPE
