!> Handle 3d error covariances for the IFS model

module error_covariance_3d_mod
use YOMJG, only : JB_STRUCT, TYPE_JB_STRUCT
use CONTROL_VECTORS_DATA_MIX, only : CTLVEC_STRUCT, CONTROL_VECTOR_DATA_STRUCT
use YOMCVA, only : CVA_STRUCT, SCALP_STRUCT_TYPE, SCALP_STRUCT, &
                 & CVA_DATA_TYPE, CVA_DATA
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), &
                              & ALLOCATE_SPEC, DEALLOCATE_SPEC

implicit none
private

public :: error_covariance_3d, create, delete, mult, invmult, linearize, randomize

! ------------------------------------------------------------------------------

type :: error_covariance_3d
  type(TYPE_JB_STRUCT), pointer :: jbs
  type(CONTROL_VECTOR_DATA_STRUCT), pointer :: cds
  type(SCALP_STRUCT_TYPE), pointer :: scs
  type(CVA_DATA_TYPE), pointer :: scd
end type error_covariance_3d

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine create(self, geom, cdnamelist)
use parkind1, only : jprb
use YOMCT0, only : LELAM
use geometry_mod, only : geometry
use yomhook,    only : lhook, dr_hook

implicit none
type(error_covariance_3d), intent(inout) :: self
type(geometry), intent(in) ::geom
character(len=*), intent(in) :: cdnamelist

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

NULLIFY(CVA_STRUCT) ! just in case!

!--- Tomas' trick:
allocate(self%jbs)
JB_STRUCT => self%jbs
allocate(self%scd)
CVA_DATA => self%scd

self%scd%nvaparam = 0   ! VARBC off for now

call SUJB(self%jbs, self%scd)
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

!--- Tomas' trick:
allocate(self%cds)
CTLVEC_STRUCT => self%cds
CALL SUALCTV(self%cds, self%scd)

IF (.NOT.self%jbs%CONFIG%LSPFCE) THEN
  CALL SUINFCE(LPOOPS)
ENDIF

!--- Tomas' trick:
allocate(self%scs)
SCALP_STRUCT => self%scs

!-- NB: There should be one instance of YRSCALP per Jb.
!-- This needs fixing! ~Mike
IF (LELAM) THEN
  CALL SUESCAL (self%scs)
ELSE
  CALL SUSCAL (self%scs)
ENDIF
  
IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:CREATE',1,ZHOOK_HANDLE)
end subroutine create

! ------------------------------------------------------------------------------

subroutine delete(self)
use parkind1, only : jprb
use yomhook,    only : lhook, dr_hook
use yomjg, only : DEALLOCATE_JB_STRUCT

implicit none
type(error_covariance_3d), intent(inout) :: self

#include "dealctv.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:DELETE',0,ZHOOK_HANDLE)

!--- Tomas' trick:
JB_STRUCT => self%jbs
CTLVEC_STRUCT => self%cds
SCALP_STRUCT => self%scs
CVA_DATA => self%scd

CALL DEALLOCATE_JB_STRUCT (self%jbs)
DEALLOCATE(self%jbs)
self%jbs => NULL()
JB_STRUCT => NULL()

CALL DEALCTV  ! Note: This deallocates the pointee of self%cds so no need to deallocate here. 
self%cds => NULL()

IF (ASSOCIATED(self%scd%NGRBVAR)) DEALLOCATE(self%scd%NGRBVAR)
DEALLOCATE(self%scd)
self%scd => NULL()
CVA_DATA => NULL()

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:DELETE',1,ZHOOK_HANDLE)
end subroutine delete

! ------------------------------------------------------------------------------

subroutine linearize(self, xb, geom)
use fields_mod, only : fields
use geometry_mod, only : geometry
use parkind1, only : jprb
USE YOMLUN, ONLY : NULERR
use yomhook,    only : lhook, dr_hook

implicit none
type(error_covariance_3d), intent(inout) :: self
type(fields),   intent(in) :: xb
type(geometry), intent(in) :: geom
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:LINEARIZE',0,ZHOOK_HANDLE)
WRITE(NULERR,*)'Warning: ERROR_COVARIANCE_3D_MOD:LINEARIZE not implemented'
IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:LINEARIZE',1,ZHOOK_HANDLE)

end subroutine linearize

! ------------------------------------------------------------------------------

subroutine mult(self,dx1,dx2)
use parkind1, only : jpim, jprb
use JB_CONTROL_VECTORS_MOD
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMGEM   , ONLY : YRGEM
USE YOMLAP   , ONLY : YRLAP
USE YEMLAP   , ONLY : YRLEP
USE YOMGRIB  , ONLY : NGRBSP3, NGRBSP2
use fields_mod, only : fields, fields_copy, fields_set, fields_unset, fields_zeros
use yomhook,    only : lhook, dr_hook

implicit none
type(error_covariance_3d), intent(in) :: self
type(fields), intent(in)    :: dx1
type(fields), intent(inout) :: dx2

TYPE(SPECTRAL_FIELD) :: YLSPEC
type(JB_CONTROL_VECTOR) :: YL_CONTROL_VECTOR
INTEGER(KIND=JPIM) :: INGPBLKS, JJ, JF
REAL(KIND=JPRB), ALLOCATABLE :: ZGP2(:,:,:), ZGP3(:,:,:)
INTEGER(KIND=JPIM) :: IGRIB(YRDIMF%NS3D+YRDIMF%NS2D)
CHARACTER(LEN=9)   :: CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "jbtomodel.intfb.h"
#include "jbtomodelad.intfb.h"
#include "cvar3in.intfb.h"
#include "cvar3inad.intfb.h"
#include "transinvh.intfb.h"
#include "transinvhad.intfb.h"

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:MULT',0,ZHOOK_HANDLE)
ASSOCIATE(NS2D=>YRDIMF%NS2D, NS3D=>YRDIMF%NS3D, &
 & NPROMA=>YRDIM%NPROMA, NSMAX=>YRDIM%NSMAX, &
 & NMSMAX=>YRDIM%NMSMAX, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT)

!--- Tomas' trick:
JB_STRUCT => self%jbs
CTLVEC_STRUCT => self%cds
SCALP_STRUCT => self%scs
CVA_DATA => self%scd

CALL ALLOCATE_JB_CTLVEC(YL_CONTROL_VECTOR)

INGPBLKS = (NGPTOT+NPROMA-1)/NPROMA

ALLOCATE (ZGP3(NPROMA,NFLEVG*CVA_DATA%NVA3D,INGPBLKS))
ALLOCATE (ZGP2(NPROMA,CVA_DATA%NVA2D,INGPBLKS))

call fields_copy(dx2,dx1)   ! dx2=dx1
call fields_set(dx2)

!     Allocate spectral arrays, from suyomb:446
IGRIB(1:NS3D)=NGRBSP3(:)
IGRIB(NS3D+1:NS3D+NS2D)=NGRBSP2(:)
CALL ALLOCATE_SPEC(YLSPEC, NSMAX, NMSMAX, &
                 & NS3D, NS2D, IGRIB)

! Generate the spectral fields from gridpoint

CLCONF(1:9)='0AAX00000'
CALL TRANSINVHAD(CLCONF, YLSPEC)

CALL GSTATS(1448,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jj)
DO JJ=1,SIZE(YL_CONTROL_VECTOR%data)
  YL_CONTROL_VECTOR%data(jj) = 0.0_JPRB
ENDDO
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JF)
DO JF=1,NFLEVG*CVA_DATA%NVA3D
  ZGP3(:,JF,:)=0.0_JPRB
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1448,1)

ZGP2(:,:,:)=0.0_JPRB

CALL JBTOMODELAD(JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)
CALL CVAR3INAD(YRLAP,YRLEP,YL_CONTROL_VECTOR,JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)
CALL FIELDS_ZEROS(dx2)
CALL CVAR3IN(YRLAP,YRLEP,YL_CONTROL_VECTOR,JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)
CALL JBTOMODEL(JB_STRUCT%JB_DATA%SPJB,ZGP3,ZGP2)

! convert spectral back to gridpoint
CLCONF(1:9)='0AAX00000'
CALL TRANSINVH(CLCONF, YLSPEC)


DEALLOCATE (ZGP3)
DEALLOCATE (ZGP2)
CALL DEALLOCATE_JB_CTLVEC(YL_CONTROL_VECTOR)
CALL DEALLOCATE_SPEC(YLSPEC)

call fields_unset(dx2)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:MULT',1,ZHOOK_HANDLE)
end subroutine mult

! ------------------------------------------------------------------------------

subroutine invmult(self,dx1,dx2)
use parkind1,   only : jprb
use fields_mod, only : fields
use yomhook,    only : lhook, dr_hook

implicit none
type(error_covariance_3d), intent(in) :: self
type(fields), intent(in)    :: dx1
type(fields), intent(inout) :: dx2

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:INVMULT',0,ZHOOK_HANDLE)

!--- Tomas' trick:
JB_STRUCT => self%jbs
CTLVEC_STRUCT => self%cds
SCALP_STRUCT => self%scs
CVA_DATA => self%scd

call ABOR1("IFS error_covariance_3d_mod: invmult not implemented")

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:INVMULT',1,ZHOOK_HANDLE)
end subroutine invmult

! ------------------------------------------------------------------------------

subroutine randomize(self, xx)
use fields_mod, only : fields
use parkind1,   only : jprb
use yomhook,    only : lhook, dr_hook

implicit none
type(error_covariance_3d), intent(in) :: self
type(fields), intent(inout)   :: xx
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:RANDOMIZE',0,ZHOOK_HANDLE)
call ABOR1("IFS error_covariance_3d_mod: randomize not implemented")
IF (LHOOK) CALL DR_HOOK('ERROR_COVARIANCE_3D_MOD:RANDOMIZE',1,ZHOOK_HANDLE)

end subroutine randomize

! ------------------------------------------------------------------------------

end module error_covariance_3d_mod
