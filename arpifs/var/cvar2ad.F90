SUBROUTINE CVAR2AD (YDGMV,YDGMV5,YDVAZG)

!     CVAR2AD : Transformation of model fields, adjoint

!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background, adjoint

!     Externals:
!     ----------

!     Author.     W. HECKLEY    *ECMWF*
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
!      C. Fischer    21-May-2005 Really loop on lam1d cv component 
!                                  and scale by its mean wind std dev
!      Elias Holm    08-10-20  Interface cvar3ad includes gridpoint fields.
!      M.FIsher 15-Feb-2013 CVA_DATA
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGMV   , ONLY : TGMV
USE YOMGMV5  , ONLY : TGMV5
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVA   , ONLY : CVA_DATA
USE YOMGEM   , ONLY : YRGEM
USE YOMJG    , ONLY : JB_STRUCT
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LVARBC, LTSCV
USE YOMSATS  , ONLY : TOVSCVX, TOVSCVER, NVATOVLEN
USE YOMDIMO  , ONLY : NOBNTV
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE YOMTS    , ONLY : TSCVX, TSCVER
USE YOMMP    , ONLY : YRMP
USE YEMLAP   , ONLY : YRLEP
USE YOMLAP   , ONLY : YRLAP
USE VARBC_TABLE,ONLY: YVARBC
USE VARBC_SETUP,ONLY: NOBGROUP, NOBPARAM
USE CONTROL_VECTORS
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=)

IMPLICIT NONE

TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(TGMV5), INTENT(INOUT) :: YDGMV5
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG 
INTEGER(KIND=JPIM) :: II,JJ,JF,JS,IL,JG,IBEG,IEND,INGPBLKS
REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:), ZGP2(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cvarbcad.intfb.h"
#include "cvar3ad.intfb.h"
#include "sqrtqad.intfb.h"
#include "grid2specad.intfb.h"
#include "spec_split.intfb.h"

!     ------------------------------------------------------------------

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2AD',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & MYLEVS=>YRMP%MYLEVS)

!     3.    Square root of correlation operator
!           -----------------------------------

! Initial condition

IF (YDVAZG%LINITCV) THEN
  INGPBLKS = (NGPTOT+NPROMA-1)/NPROMA
  ALLOCATE (ZGP3(NPROMA,NFLEVG*CVA_DATA%NVA3D,INGPBLKS))
  ALLOCATE (ZGP2(NPROMA,CVA_DATA%NVA2D,INGPBLKS))

  CALL CVAR3AD(YDGMV,YDGMV5,YRLAP,YRLEP,JB_STRUCT%JB_DATA%SPJB,YDVAZG%INITCV,ZGP3,ZGP2)

  DEALLOCATE (ZGP3)
  DEALLOCATE (ZGP2)
ELSE
  JB_STRUCT%JB_DATA%SPJB=0.0_JPRB
ENDIF

! Model Error
IF (YDVAZG%NMODERR>0) THEN
  IL=SPCTLMODERR%NSPSIZEL
  DO JJ=1,NDIM_MODERR
    II=(JJ-1)*IL
    SPCTLMODERR=YDVAZG%MODERR(II+1:II+IL)
    CALL SQRTQAD(SPCTLMODERR)
    GPMODERR(JJ)=0.0_JPRB
    CALL SPEC_SPLIT(SPCTLMODERR,SPMODERR(JJ),SPGPMODERR)
    CALL GRID2SPECAD(GPMODERR(JJ),SPGPMODERR)
  ENDDO
ENDIF

! Parameters to be estimated
IF (LVARBC) THEN ! Obs bias parameters
  IF (NOBPARAM/=SIZE(YDVAZG%PARAMS)) &
   & CALL ABOR1('CVAR2AD: Parameter section of control variable wrong length')
  IBEG = 1
  DO JG = 1, NOBGROUP
    IEND = IBEG + YVARBC(JG)%NPARAM - 1
    YVARBC(JG)%APARAMS = YDVAZG%PARAMS(IBEG:IEND)
    IBEG = IEND + 1
  ENDDO
  CALL CVARBCAD
ENDIF

! MEAN WIND (LAM)

IF (YDVAZG%LAM1D) THEN
  II=0
  DO JF=1,CVA_DATA%NVA1D
    DO JS=1,NFLEVL
      IL=MYLEVS(JS)
      II=II+1
      IF (JB_STRUCT%JB_DATA%TMEANUVER(IL,JF)/=0.) THEN
        JB_STRUCT%JB_DATA%SPJB%SP1D(JS,JF)= &
                        & JB_STRUCT%JB_DATA%SPJB%SP1D(JS,JF) + &
                        & YDVAZG%LAMCV(II)/JB_STRUCT%JB_DATA%TMEANUVER(IL,JF)
      ENDIF
    ENDDO
  ENDDO
ENDIF

! TOVS control variable

IF (YDVAZG%LTOVSCV) THEN
  II=0
  DO JF=1,CVA_DATA%NVATOVV
    DO JS=1,NVATOVLEN
      II=II+1
      IF (TOVSCVER(JS,JF)/=RMDI) THEN
        TOVSCVX(JS,JF) = TOVSCVX(JS,JF) + YDVAZG%TOVSCV(II) / TOVSCVER(JS,JF)
      ENDIF
    ENDDO
  ENDDO
ENDIF

! TS control variable

IF (YDVAZG%LTSCV) THEN
  II=0
    DO JS=1,NOBNTV
      II=II+1
      IF (TSCVER/=RMDI) THEN
        TSCVX(JS) = TSCVX(JS) + YDVAZG%TSCV(II) / TSCVER
      ENDIF
    ENDDO
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVAR2AD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2AD
