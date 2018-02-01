SUBROUTINE CVAR2AD(YDGEOMETRY,YDGMV,YDGMV5,YGFL,YDVAZG,YD_BG,YD_TRAJ,YDVARBC,YD_JB_STRUCT,YDTCV,YDTCV_BGC)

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
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object

!     ------------------------------------------------------------------

USE YOM_YGFL     , ONLY : TYPE_GFLD
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVA   , ONLY : CVA_DATA
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMANCS  , ONLY : RMDI
USE YOMVAR   , ONLY : LTOVSCV, LVARBC
USE YOMDIMO  , ONLY : NOBNTV
USE YOMMODERR, ONLY : NDIM_MODERR, SPMODERR, GPMODERR, SPCTLMODERR, SPGPMODERR
USE YOMTRAJ  , ONLY : TRAJ_TYPE
USE CONTROL_VECTORS_MOD
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=)
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE TOVSCV_MOD,ONLY : TOVSCV
USE TOVSCV_BGC_MOD,ONLY : TOVSCV_BGC
IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)          ,INTENT(INOUT) :: YDGMV
TYPE(TGMV)          ,INTENT(INOUT) :: YDGMV5
TYPE(TYPE_GFLD)     ,INTENT(INOUT) :: YGFL
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG 
TYPE(FIELDS)        ,INTENT(IN)    :: YD_BG
TYPE(FIELDS)        ,INTENT(IN)    :: YD_TRAJ
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC
TYPE(TYPE_JB_STRUCT),INTENT(INOUT) :: YD_JB_STRUCT
TYPE(TOVSCV),OPTIONAL        ,INTENT(INOUT) :: YDTCV
TYPE(TOVSCV_BGC),OPTIONAL    ,INTENT(IN)    :: YDTCV_BGC

INTEGER(KIND=JPIM) :: II,JJ,JF,JS,IL,INGPBLKS
REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:), ZGP2(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cvar3ad.intfb.h"
#include "sqrtqad.intfb.h"
#include "grid2specad.intfb.h"
#include "spec_split.intfb.h"

!     ------------------------------------------------------------------

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LHOOK) CALL DR_HOOK('CVAR2AD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & MYLEVS=>YDMP%MYLEVS)
!     3.    Square root of correlation operator
!           -----------------------------------

! Initial condition

IF (YDVAZG%LINITCV) THEN
  INGPBLKS = (NGPTOT+NPROMA-1)/NPROMA
  ALLOCATE (ZGP3(NPROMA,NFLEVG*CVA_DATA%NVA3D,INGPBLKS))
  ALLOCATE (ZGP2(NPROMA,CVA_DATA%NVA2D,INGPBLKS))

  CALL CVAR3AD(YDGEOMETRY,YDGMV,YDGMV5,YGFL,YD_JB_STRUCT%JB_DATA%SPJB,YDVAZG%INITCV,ZGP3,ZGP2,&
             & YD_BG,YD_TRAJ,YD_JB_STRUCT)

  DEALLOCATE (ZGP3)
  DEALLOCATE (ZGP2)
ELSE
  YD_JB_STRUCT%JB_DATA%SPJB=0.0_JPRB
ENDIF

! Model Error
IF (YDVAZG%NMODERR>0) THEN
  IL=SPCTLMODERR%NSPSIZEL
  DO JJ=1,NDIM_MODERR
    II=(JJ-1)*IL
    SPCTLMODERR=YDVAZG%MODERR(II+1:II+IL)
    CALL SQRTQAD(YDGEOMETRY,SPCTLMODERR)
    GPMODERR(JJ)=0.0_JPRB
    CALL SPEC_SPLIT(SPCTLMODERR,SPMODERR(JJ),SPGPMODERR)
    CALL GRID2SPECAD(YDGEOMETRY,GPMODERR(JJ),SPGPMODERR)
  ENDDO
ENDIF

! Parameters to be estimated

! Obs bias parameters
IF (LVARBC) THEN
  CALL YDVARBC%PARAM_SET(YDVAZG%PARAMS)
  CALL YDVARBC%CHAVARAD(YD_JB_STRUCT%JB_DATA%LSUBBG)
ENDIF

! MEAN WIND (LAM)

IF (YDVAZG%LAM1D) THEN
  II=0
  DO JF=1,CVA_DATA%NVA1D
    DO JS=1,NFLEVL
      IL=MYLEVS(JS)
      II=II+1
      IF (YD_JB_STRUCT%JB_DATA%TMEANUVER(IL,JF)/=0.) THEN
        YD_JB_STRUCT%JB_DATA%SPJB%SP1D(JS,JF)=&
                        & YD_JB_STRUCT%JB_DATA%SPJB%SP1D(JS,JF) +&
                        & YDVAZG%LAMCV(II)/YD_JB_STRUCT%JB_DATA%TMEANUVER(IL,JF)
      ENDIF
    ENDDO
  ENDDO
ENDIF

! TOVS control variable

IF (YDVAZG%LTOVSCV) THEN
  IF(.NOT.PRESENT(YDTCV)) CALL ABOR1('CVAR2AD - YDTCV NOT PRESENT')
  II=0
  DO JF=1,YDTCV%NVATOVV
    DO JS=1,YDTCV%NVATOVLEN
      II=II+1
      IF (YDTCV_BGC%TOVSCVER(JS,JF)/=RMDI) THEN
        YDTCV%TOVSCVX(JS,JF) = YDTCV%TOVSCVX(JS,JF) + YDVAZG%TOVSCV(II) / YDTCV_BGC%TOVSCVER(JS,JF)
      ENDIF
    ENDDO
  ENDDO
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVAR2AD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR2AD
