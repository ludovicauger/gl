#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!> Handle 3d error covariances for the IFS model

module error_covariance_3d_mod
use YOMJG, only : JB_STRUCT, TYPE_JB_STRUCT

implicit none
private

public :: error_covariance_3d, create, delete, mult, invmult

! ------------------------------------------------------------------------------

type :: error_covariance_3d
  type(TYPE_JB_STRUCT), pointer :: jbs
end type error_covariance_3d

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine create(self, geom, ctlvars)
use parkind1, only : jprb
use YOMJG, only : JB_STRUCT
use YOMCT0, only : LELAM
use geometry_mod, only : geometry
use variables_mod
use yomhook,    only : lhook, dr_hook

implicit none
type(error_covariance_3d), intent(inout) :: self
type(geometry), intent(in) ::geom
type(variables), intent(inout) :: ctlvars

LOGICAL, PARAMETER :: LPOOPS=.true.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sujb.intfb.h"
#include "sualspajb.intfb.h"
#include "suejbwavelet.intfb.h"
#include "sujbwavelet0.intfb.h"
#include "sujbwavtrans.intfb.h"
#include "sualges.intfb.h"
#include "suelges.intfb.h"
#include "sujbchvar.intfb.h"
#include "suejbbal.intfb.h"
#include "sujbbal.intfb.h"
#include "suejbwavelet_bmatrix.intfb.h"
#include "suejbcov.intfb.h"
#include "sujbwavelet.intfb.h"
#include "sujbcov.intfb.h"
#include "sualctv.intfb.h"
#include "suinfce.intfb.h"
#include "suscal.intfb.h"
#include "suescal.intfb.h"

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:CREATE',0,ZHOOK_HANDLE)

allocate(self%jbs)
JB_STRUCT => self%jbs

call SUJB(self%jbs)
CALL SUALSPAJB(self%jbs%JB_DATA%SPJB)

IF (self%jbs%WJBCONF%LJBWAVELET) THEN
  IF (LELAM) THEN
    CALL SUEJBWAVELET
    self%jbs%WJBCONF%N_WAVELET_SCALES=0
  ELSE
    CALL SUJBWAVELET0
    CALL SUJBWAVTRANS
  ENDIF
ELSE
  self%jbs%WJBCONF%N_WAVELET_SCALES=0
ENDIF

CALL SUALGES
IF (LELAM) CALL SUELGES

CALL SUJBCHVAR

IF (.NOT.self%jbs%CONFIG%LJBENER) THEN
  IF(LELAM) THEN
    CALL SUEJBBAL('STABAL96  ')
  ELSE
    CALL SUJBBAL('STABAL96  ')
  ENDIF
ENDIF

IF(LELAM) THEN
  IF (self%jbs%WJBCONF%LJBWAVELET) THEN
    CALL SUEJBWAVELET_BMATRIX
  ELSE
    CALL SUEJBCOV
  ENDIF
ELSE
  IF (self%jbs%WJBCONF%LJBWAVELET) THEN
    CALL SUJBWAVELET
  ELSE
    CALL SUJBCOV
  ENDIF
ENDIF

CALL SUALCTV
CALL SUINFCE(LPOOPS)

!-- NB: There should be one instance of YRSCALP per Jb.
!-- This needs fixing! ~Mike
IF (LELAM) THEN
  CALL SUESCAL
ELSE
  CALL SUSCAL
ENDIF
  
call variables_create(ctlvars)

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:CREATE',1,ZHOOK_HANDLE)
end subroutine create

! ------------------------------------------------------------------------------

subroutine delete(self)
use parkind1, only : jprb
use yomhook,    only : lhook, dr_hook
use yomjg, only : DEALLOCATE_JB_STRUCT

implicit none
type(error_covariance_3d), intent(inout) :: self

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:DELETE',0,ZHOOK_HANDLE)

CALL DEALLOCATE_JB_STRUCT (self%jbs)
DEALLOCATE(self%jbs)
self%jbs => NULL()

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:DELETE',1,ZHOOK_HANDLE)
end subroutine delete

! ------------------------------------------------------------------------------

subroutine mult(self,dx1,dx2)
use parkind1, only : jpim, jprb
use YOMJG, only : JB_STRUCT
use CONTROL_VECTORS
USE YOMDIM   , ONLY : NPROMA, NFLEVG
USE YOMGEM   , ONLY : NGPTOT
USE YOMCVA   , ONLY : NVA2D, NVA3D
use fields_mod, only : fields, fields_copy, fields_set, fields_save, &
                     & fields_zeros
use yomhook,    only : lhook, dr_hook

implicit none
type(error_covariance_3d), intent(in) :: self
type(fields), intent(in)    :: dx1
type(fields), intent(inout) :: dx2

type(CONTROL_VECTOR) :: YL_CONTROL_VECTOR
INTEGER(KIND=JPIM) :: INGPBLKS, JJ, JF
REAL(KIND=JPRB), ALLOCATABLE :: ZGP2(:,:,:), ZGP3(:,:,:)
CHARACTER(LEN=9)   :: CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "jbtomodel.intfb.h"
#include "jbtomodelad.intfb.h"
#include "cvar3in.intfb.h"
#include "cvar3inad.intfb.h"
#include "sualspa.intfb.h"
#include "sualspa1.intfb.h"
#include "dealspa.intfb.h"
#include "transinvh.intfb.h"
#include "transinvhad.intfb.h"

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:MULT',0,ZHOOK_HANDLE)

JB_STRUCT => self%jbs

CALL ALLOCATE_CTLVEC(YL_CONTROL_VECTOR)

INGPBLKS = (NGPTOT+NPROMA-1)/NPROMA

ALLOCATE (ZGP3(NPROMA,NFLEVG*NVA3D,INGPBLKS))
ALLOCATE (ZGP2(NPROMA,NVA2D,INGPBLKS))

call fields_copy(dx2,dx1)   ! dx2=dx1
call fields_set(dx2) ! copy dx2 to IFS arrays

!     Allocate spectral arrays, from suyomb:446
CALL SUALSPA
CALL SUALSPA1

! Generate the spectral fields from gridpoint

CLCONF(1:9)='0AAX00000'
CALL TRANSINVHAD(CLCONF)

IF (YL_CONTROL_VECTOR%LINITCV) THEN
  CALL GSTATS(1448,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jj)
  DO JJ=1,SIZE(YL_CONTROL_VECTOR%data)
    YL_CONTROL_VECTOR%data(jj) = 0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JF)
  DO JF=1,NFLEVG*NVA3D
    ZGP3(:,JF,:)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1448,1)

  ZGP2(:,:,:)=0.0_JPRB

  CALL JBTOMODELAD(JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)
  CALL CVAR3INAD(YL_CONTROL_VECTOR,JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)
  CALL FIELDS_ZEROS(dx2)
  CALL CVAR3IN(YL_CONTROL_VECTOR,JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)
  CALL JBTOMODEL(JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)
ELSE
  JB_STRUCT%JB_DATA%SPJB=0.0_JPRB
  CALL GSTATS(1445,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JF)
  DO JF=1,NFLEVG*NVA3D
    ZGP3(:,JF,:)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1445,1)
  ZGP2=0.0_JPRB
  CALL JBTOMODEL(JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)
ENDIF

! convert spectral back to gridpoint
CLCONF(1:9)='0AAX00000'
CALL TRANSINVH(CLCONF)

call fields_save(dx2) ! copy IFS arrays to dx2

DEALLOCATE (ZGP3)
DEALLOCATE (ZGP2)
CALL DEALLOCATE_CTLVEC(YL_CONTROL_VECTOR)

!     Dellocate spectral arrays.
CALL DEALSPA

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:MULT',1,ZHOOK_HANDLE)
end subroutine mult

! ------------------------------------------------------------------------------

subroutine invmult(self,dx1,dx2)
use parkind1, only : jprb
use fields_mod, only : fields
use yomhook,    only : lhook, dr_hook

implicit none
type(error_covariance_3d), intent(in) :: self
type(fields), intent(in)    :: dx1
type(fields), intent(inout) :: dx2

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:INVMULT',0,ZHOOK_HANDLE)

JB_STRUCT => self%jbs
call ABOR1("IFS error_covariance_3d_mod: invmult not implemented")

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:INVMULT',1,ZHOOK_HANDLE)
end subroutine invmult

! ------------------------------------------------------------------------------

end module error_covariance_3d_mod
