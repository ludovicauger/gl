SUBROUTINE CVAR2 (YDGMV,YDGMV5,YDVAZX)

!     CVAR2 : Transformation of model fields

!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background

!     Externals:
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!      Mike Fisher 2001-12-03   Omega-equation balance operator
!      Y.Tremolet  2002-08-05   Use control_vectors.
!      D. Dee      2003-12-12   Variational bias correction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher    17-Mar-2004  Wavelet Jb 
!      Y.Tremolet    18-Mar-2004 Model error change of variable
!      Y.Tremolet    10-Jun-2004 Initial condition optional in control vector
!      Y.Tremolet    27-Jul-2004 Improve model error
!      P.Burton :  29-09-04 LVARBC cleanup
!      C. Fischer    21-May-2005 Really loop on lam1d cv component and 
!                                scale by its mean wind std dev
!      Elias Holm    08-10-20   Interface cvar3 includes gridpoint fields.
!      M.Fisher 15-Feb-2013 CVA_DATA
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGMV   , ONLY : TGMV
USE YOMGMV5  , ONLY : TGMV5
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCVA   , ONLY : CVA_DATA
USE YOMGEM   , ONLY : YRGEM
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV,  LVARBC,  LTSCV
USE YOMSATS  , ONLY : TOVSCVX, TOVSCVER, NVATOVLEN
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMO  , ONLY : NOBNTV
USE YOMTS    , ONLY : TSCVX, TSCVER
USE YOMMP    , ONLY : YRMP
USE YEMLAP   , ONLY : YRLEP
USE YOMLAP   , ONLY : YRLAP
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE VARBC_TABLE,ONLY: YVARBC
USE VARBC_SETUP,ONLY: NOBGROUP, NOBPARAM
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(TGMV5), INTENT(INOUT) :: YDGMV5
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
INTEGER(KIND=JPIM) :: II,JJ,JF,JS,IL,JG,IBEG,IEND,INGPBLKS
REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:), ZGP2(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#include "abor1.intfb.h"
#include "cvarbc.intfb.h"
#include "sbsbgs.intfb.h"
#include "grid2spec.intfb.h"
#include "cvar3.intfb.h"
#include "sqrtq.intfb.h"
#include "spec_concat.intfb.h"

!     ------------------------------------------------------------------

!     1.    Convert X into X-Xb : subtract background
!           ------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & MYLEVS=>YRMP%MYLEVS)
IF (JB_STRUCT%JB_DATA%LSUBBG) CALL SBSBGS

!     3.    Apply B matrix
!           --------------

! Parameters to be estimated

IF (LVARBC) THEN ! Obs bias parameters
  IF (NOBPARAM/=SIZE(YDVAZX%PARAMS)) &
   & CALL ABOR1('CVAR2: Parameter section of control variable wrong length')
  CALL CVARBC
  IBEG = 1
  DO JG = 1, NOBGROUP
    IEND = IBEG + YVARBC(JG)%NPARAM - 1
    YDVAZX%PARAMS(IBEG:IEND) = YVARBC(JG)%APARAMS
    IBEG = IEND + 1
  ENDDO
ENDIF

! MEAN WIND (LAM)

IF (YDVAZX%LAM1D) THEN
  II=0
  DO JF=1,CVA_DATA%NVA1D
    DO JS=1,NFLEVL
      IL=MYLEVS(JS)
      II=II+1
      IF (JB_STRUCT%JB_DATA%TMEANUVER(IL,JF)/=0.) THEN
        YDVAZX%LAMCV(II) = JB_STRUCT%JB_DATA%SPJB%SP1D(JS,JF) /&
                        & JB_STRUCT%JB_DATA%TMEANUVER(IL,JF)
      ELSE
        YDVAZX%LAMCV(II) = 0.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ENDIF

! TOVS control variable

IF (YDVAZX%LTOVSCV) THEN
  II=0
  DO JF=1,CVA_DATA%NVATOVV
    DO JS=1,NVATOVLEN
      II=II+1
      IF (TOVSCVER(JS,JF)/=RMDI) THEN
        YDVAZX%TOVSCV(II) = TOVSCVX(JS,JF) / TOVSCVER(JS,JF)
      ELSE
        YDVAZX%TOVSCV(II) = 0.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ENDIF
! TS control variable

IF (YDVAZX%LTSCV) THEN
  II=0
    DO JS=1,NOBNTV
      II=II+1
      IF (TSCVER/=RMDI) THEN
        YDVAZX%TSCV(II) = TSCVX(JS) / TSCVER
      ELSE
        YDVAZX%TSCV(II) = 0.0_JPRB
      ENDIF
  ENDDO
ENDIF

! Model Error

IF (YDVAZX%NMODERR>0) THEN
  IL=SPCTLMODERR%NSPSIZEL
  DO JJ=1,NDIM_MODERR
    CALL GRID2SPEC(GPMODERR(JJ),SPGPMODERR)
    CALL SPEC_CONCAT(SPMODERR(JJ),SPGPMODERR,SPCTLMODERR)
    CALL SQRTQ(SPCTLMODERR)
    II=(JJ-1)*IL
    YDVAZX%MODERR(II+1:II+IL)=SPCTLMODERR
  ENDDO
ENDIF

! Initial condition
IF (YDVAZX%LINITCV) THEN
  INGPBLKS = (NGPTOT+NPROMA-1)/NPROMA

  ALLOCATE (ZGP3(NPROMA,NFLEVG*CVA_DATA%NVA3D,INGPBLKS))
  ALLOCATE (ZGP2(NPROMA,CVA_DATA%NVA2D,INGPBLKS))
  ZGP3(:,:,:)=0.0_JPRB
  ZGP2(:,:,:)=0.0_JPRB

  CALL CVAR3(YDGMV,YDGMV5,YRLAP,YRLEP,JB_STRUCT%JB_DATA%SPJB,YDVAZX%INITCV,ZGP3,ZGP2)

  DEALLOCATE (ZGP3)
  DEALLOCATE (ZGP2)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVAR2',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2
