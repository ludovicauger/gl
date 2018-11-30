SUBROUTINE CVAR2(YDGEOMETRY,YDGFL,YDGMV,YDGMV5,YDVAZX,YD_BG,YD_TRAJEC,YDVARBC,YD_JB_STRUCT)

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
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object

!     ------------------------------------------------------------------

USE GEOMETRY_MOD, ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE YOMGFL   , ONLY : TGFL
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMCVA   , ONLY : CVA_DATA
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV,  LVARBC,  LTSCV, LCVALPHA
USE YOMSATS  , ONLY : TOVSCVX, TOVSCVER, NVATOVLEN
USE YOMDIMO  , ONLY : NOBNTV
USE YOMTS    , ONLY : TSCVX, TSCVER
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE YOMTRAJ  , ONLY : TRAJ_TYPE
USE YOMALPHA, ONLY : ALPHA_CV
USE CONTROL_VECTORS
IMPLICIT NONE

TYPE(GEOMETRY),       INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) ,          INTENT(INOUT) :: YDGFL
TYPE(TGMV) ,          INTENT(INOUT) :: YDGMV
TYPE(TGMV),           INTENT(INOUT) :: YDGMV5
TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDVAZX 
TYPE(FIELDS),         INTENT(IN)    :: YD_BG
TYPE(TRAJ_TYPE),         INTENT(IN)    :: YD_TRAJEC
TYPE(CLASS_VARBC),    INTENT(INOUT) :: YDVARBC
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

INTEGER(KIND=JPIM) :: II,JJ,JF,JS,IL,JG,IBEG,IEND,INGPBLKS
REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:), ZGP2(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sbsbgs.intfb.h"
#include "grid2spec.intfb.h"
#include "cvar3.intfb.h"
#include "sqrtq.intfb.h"
#include "spec_concat.intfb.h"

!     ------------------------------------------------------------------

!     1.    Convert X into X-Xb : subtract background
!           ------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, &
 & YDELAP=>YDGEOMETRY%YRELAP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & MYLEVS=>YDMP%MYLEVS)
IF (YD_JB_STRUCT%JB_DATA%LSUBBG) CALL SBSBGS(YDGEOMETRY,YDGMV,YDGMV5,YDGFL,YD_BG,YD_JB_STRUCT)

!     3.    Apply B matrix
!           --------------

! Parameters to be estimated

! Obs bias parameters
IF (LVARBC) CALL YDVARBC%PARAM_GET(YD_JB_STRUCT%JB_DATA%LSUBBG,YDVAZX%PARAMS,LDCVAR=.TRUE.)

! MEAN WIND (LAM)

IF (YDVAZX%LAM1D) THEN
  II=0
  DO JF=1,CVA_DATA%NVA1D
    DO JS=1,NFLEVL
      IL=MYLEVS(JS)
      II=II+1
      IF (YD_JB_STRUCT%JB_DATA%TMEANUVER(IL,JF)/=0.) THEN
        YDVAZX%LAMCV(II) = YD_JB_STRUCT%JB_DATA%SPJB%SP1D(JS,JF) /&
                        & YD_JB_STRUCT%JB_DATA%TMEANUVER(IL,JF)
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
    CALL GRID2SPEC(YDGEOMETRY,GPMODERR(JJ),SPGPMODERR)
    CALL SPEC_CONCAT(SPMODERR(JJ),SPGPMODERR,SPCTLMODERR)
    CALL SQRTQ(YDGEOMETRY,SPCTLMODERR)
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

  CALL CVAR3(YDGEOMETRY,YDGMV,YDGMV5,YDLAP,YDELAP,YD_JB_STRUCT%JB_DATA%SPJB,YDVAZX%INITCV,ZGP3,ZGP2,&
           & YD_BG,YD_TRAJEC,YD_JB_STRUCT)

  DEALLOCATE (ZGP3)
  DEALLOCATE (ZGP2)
ENDIF

IF (LCVALPHA) THEN
  IF (CVA_DATA%NALPHA>0) THEN
    IL=ALPHA_CV%NSPSIZEL
    YDVAZX%ALPHA(1:IL) = ALPHA_CV
  ENDIF 
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVAR2',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2
