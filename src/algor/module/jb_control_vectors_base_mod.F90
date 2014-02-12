MODULE JB_CONTROL_VECTORS_BASE_MOD
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!   Purpose.
!   --------
!     This module contains the definition of the JB_CONTROL_VECTOR type
!     and basic routines (allocate, deallocate).
!
!   Author.
!   -------
!     M. Fisher
!
!   Modifications.
!   -------------- 
!     Original   09-Aug-2012 Split from CONTROL_VECTORS_BASE_MIX
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE SPECTRAL_FIELDS_MOD, ONLY: SPECTRAL_FIELD, INQ_SPEC, DEALLOCATE_SPEC
USE CONTROL_VECTORS_DATA_MIX, ONLY:  CONTROL_VECTOR_DATA_STRUCT

IMPLICIT NONE
PRIVATE
PUBLIC jb_control_vector, allocate_jb_ctlvec, deallocate_jb_ctlvec, &
     & allocate_jb_ctlvec_nodata, deallocate_jb_ctlvec_nodata, &
     & OPERATOR (.EQV.), OPERATOR (.NEQV.), check

! ------------------------------------------------------------------

TYPE JB_CONTROL_VECTOR
  LOGICAL :: lalloc = .false.
  LOGICAL :: lwaveletjb
  LOGICAL :: lelam
  INTEGER(KIND=JPIM) :: nsmax, nmsmax
  INTEGER(KIND=JPIM) :: ns3d, ns2d, ns1d
  INTEGER(KIND=JPIM) :: nsizel, nsizeg, nscales
  INTEGER(KIND=JPIM), POINTER :: ibgn_scale(:) => NULL()
  REAL(KIND=JPRB), POINTER :: data(:) => NULL()
  TYPE(CONTROL_VECTOR_DATA_STRUCT), POINTER :: struct => NULL()
END TYPE JB_CONTROL_VECTOR

! ------------------------------------------------------------------

INTERFACE allocate_jb_ctlvec
MODULE PROCEDURE allocate_jbcv, allocate_jbcv_jbcv
END INTERFACE

INTERFACE check
MODULE PROCEDURE check_jbcv, check_jbcv_jbcv
END INTERFACE

INTERFACE OPERATOR (.EQV.)
MODULE PROCEDURE equiv_jbcv
END INTERFACE

INTERFACE OPERATOR (.NEQV.)
MODULE PROCEDURE nequiv_jbcv
END INTERFACE

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE allocate_jb_ctlvec_nodata(ydcv,ksmax,kmsmax,ks3d,ks2d,ks1d,knscales)
! ------------------------------------------------------------------
! Setup Jb control vector, but leave ydcv%data unallocated.
! This routine should only be called from ALLOCATE_CONTROL_VECTOR or
! ALLOCATE_JB_CONTROL_VECTOR.
! ------------------------------------------------------------------

USE CONTROL_VECTORS_DATA_MIX, only : CTLVEC_STRUCT

TYPE(jb_control_vector), INTENT(OUT) :: ydcv
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: ksmax,kmsmax
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: ks3d,ks2d,ks1d,knscales

INTEGER(KIND=JPIM) :: iend_ic,ibgn,ilen,jj
TYPE(SPECTRAL_FIELD) :: ylsp

! Default values
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:ALLOCATE_JB_CTLVEC_NODATA',0,ZHOOK_HANDLE)

IF (.NOT.ASSOCIATED(CTLVEC_STRUCT)) THEN
  CALL ABOR1('Trying to allocate a jb_control_vector, but CTLVEC_STRUCT is not initialised')
ENDIF

ydcv%struct => CTLVEC_STRUCT

ydcv%nsmax     = ydcv%struct%nsmax
ydcv%nmsmax    = ydcv%struct%nmsmax
ydcv%ns3d      = ydcv%struct%nctl3
ydcv%ns2d      = ydcv%struct%nctl2
ydcv%ns1d      = ydcv%struct%nctl1
ydcv%lwaveletjb= ydcv%struct%lwaveletjb
ydcv%lelam     = ydcv%struct%lelam
if (ydcv%struct%lwaveletjb) then
  ydcv%nscales = ydcv%struct%nscales
endif

! Check for optional arguments
IF (PRESENT(ksmax))    ydcv%nsmax   = ksmax
IF (PRESENT(kmsmax))   ydcv%nmsmax  = kmsmax
IF (PRESENT(ks3d))     ydcv%ns3d    = ks3d
IF (PRESENT(ks2d))     ydcv%ns2d    = ks2d
IF (PRESENT(ks1d))     ydcv%ns1d    = ks1d
IF (PRESENT(knscales)) ydcv%nscales = knscales

IF (PRESENT(knscales).AND.ydcv%struct%lwaveletjb) THEN
  IF (knscales >ydcv%struct%NSCALES) THEN
    write(*,*) 'knscales too large: knscales=',knscales,' > NSCALES=',ydcv%struct%NSCALES
    CALL ABOR1('knscales>NSCALES in allocate_jbcv')
  ENDIF
ENDIF

ydcv%nsizel=0
ydcv%nsizeg=0

IF (.not.ydcv%lwaveletjb) THEN
  CALL inq_spec(ylsp,ydcv%nsmax,ydcv%nmsmax,ydcv%ns3d,ydcv%ns2d,ydcv%ns1d)
  ilen=ylsp%nspsizel
  iend_ic=ilen
  ydcv%nsizel=ilen
  ilen=ylsp%nspsizeg
  ydcv%nsizeg=ilen
  CALL deallocate_spec(ylsp)
ELSEIF (.NOT. ydcv%lelam) THEN
  if (ydcv%nscales==ydcv%struct%NSCALES) then
    ilen=ydcv%struct%nproma*(ydcv%struct%nflevg*ydcv%ns3d+ydcv%ns2d)*sum(ydcv%struct%nblocksl(:))
  else
    ilen = ydcv%struct%nproma*(ydcv%struct%nflevg*ydcv%ns3d+ydcv%ns2d) &
        & *(2*ydcv%struct%nblocksl(2+ydcv%struct%NSCALES-ydcv%nscales) &
        &   +sum(ydcv%struct%nblocksl(3+ydcv%struct%NSCALES-ydcv%nscales:)) )
  endif
  iend_ic=ilen
  ydcv%nsizel=ilen
  if (ydcv%nscales==ydcv%struct%NSCALES) then
    ydcv%nsizeg=(ydcv%struct%nflevg*ydcv%ns3d+ydcv%ns2d)*sum(ydcv%struct%ngptotg(:))
  else
    ydcv%nsizeg = (ydcv%struct%nflevg*ydcv%ns3d+ydcv%ns2d) &
             & *(2*ydcv%struct%ngptotg(2+ydcv%struct%NSCALES-ydcv%nscales) &
             &   +sum(ydcv%struct%ngptotg(3+ydcv%struct%NSCALES-ydcv%nscales:)) )
  endif

  ALLOCATE(ydcv%ibgn_scale(ydcv%nscales))
  ibgn=1
  DO jj=1,ydcv%nscales
    ydcv%ibgn_scale(jj) = ibgn
    if (ydcv%nscales==ydcv%struct%NSCALES) then
      ilen = ydcv%struct%nproma*(ydcv%struct%nflevg*ydcv%ns3d+ydcv%ns2d)*ydcv%struct%nblocksl(jj)
    else
      ilen = ydcv%struct%nproma*(ydcv%struct%nflevg*ydcv%ns3d+ydcv%ns2d) &
                 & *ydcv%struct%nblocksl(max(2,jj)+ydcv%struct%NSCALES-ydcv%nscales)
    endif
    ibgn = ibgn + ilen
  ENDDO
  if (ibgn /= 1+iend_ic) CALL ABOR1 ('Error defining indices for initcv')
ELSE ! LAM wavelets
  ilen = 4*(ydcv%struct%nctl3*ydcv%struct%nflevg+ydcv%struct%nctl2)*ydcv%struct%nblocksl(1)*ydcv%struct%nblocksl(2)
  iend_ic=ilen
  ydcv%nsizel=ilen
  ydcv%nsizeg = 4*(ydcv%struct%nctl3*ydcv%struct%nflevg+ydcv%struct%nctl2) &
              &  *ydcv%struct%nblocksg(1)*ydcv%struct%nblocksg(2)
ENDIF

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:ALLOCATE_JB_CTLVEC_NODATA',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_jb_ctlvec_nodata
! ------------------------------------------------------------------

SUBROUTINE allocate_jbcv(ydcv,ksmax,kmsmax,ks3d,ks2d,ks1d,knscales)

TYPE(jb_control_vector), INTENT(OUT) :: ydcv
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: ksmax,kmsmax
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: ks3d,ks2d,ks1d,knscales

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:ALLOCATE_JBCV',0,ZHOOK_HANDLE)

IF (PRESENT(ksmax))    ydcv%nsmax   = ksmax
IF (PRESENT(kmsmax))   ydcv%nmsmax  = kmsmax
IF (PRESENT(ks3d))     ydcv%ns3d    = ks3d
IF (PRESENT(ks2d))     ydcv%ns2d    = ks2d
IF (PRESENT(ks1d))     ydcv%ns1d    = ks1d
IF (PRESENT(knscales)) ydcv%nscales = knscales

CALL allocate_jb_ctlvec_nodata(ydcv,ydcv%nsmax,ydcv%nmsmax,ydcv%ns3d,ydcv%ns2d,ydcv%ns1d,ydcv%nscales)

ALLOCATE(ydcv%data(1:ydcv%nsizel))
ydcv%lalloc = .true.

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:ALLOCATE_JBCV',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_jbcv

! ------------------------------------------------------------------

SUBROUTINE allocate_jbcv_jbcv(ydcv,ydin)
TYPE(jb_control_vector), INTENT(OUT) :: ydcv
TYPE(jb_control_vector), INTENT(IN)  :: ydin

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:ALLOCATE_JBCV_JBCV',0,ZHOOK_HANDLE)

CALL allocate_jbcv(ydcv, ksmax=ydin%nsmax, kmsmax=ydin%nmsmax, &
               & ks3d=ydin%ns3d, ks2d=ydin%ns2d, ks1d=ydin%ns1d, &
               & knscales=ydin%nscales)

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:ALLOCATE_JBCV_JBCV',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_jbcv_jbcv

! ------------------------------------------------------------------

SUBROUTINE deallocate_jb_ctlvec_nodata(ydcv)
! ------------------------------------------------------------------
! Deallocate Jb control vector, but leave ydcv%data for
! DEALLOCATE_CONTROL_VECTOR to deal with,
! This routine should only be called from DEALLOCATE_CONTROL_VECTOR.
! ------------------------------------------------------------------
TYPE(jb_control_vector), INTENT(INOUT) :: ydcv

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:DEALLOCATE_JB_CTLVEC_NODATA',0,ZHOOK_HANDLE)

IF (ASSOCIATED(ydcv%ibgn_scale)) DEALLOCATE(ydcv%ibgn_scale)
ydcv%lalloc = .false.

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:DEALLOCATE_JB_CTLVEC_NODATA',1,ZHOOK_HANDLE)
END SUBROUTINE deallocate_jb_ctlvec_nodata

! ------------------------------------------------------------------

SUBROUTINE deallocate_jb_ctlvec(ydcv)
TYPE(jb_control_vector), INTENT(INOUT) :: ydcv

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:DEALLOCATE_JB_CTLVEC',0,ZHOOK_HANDLE)

IF (ASSOCIATED(ydcv%data)) DEALLOCATE(ydcv%data)
IF (ASSOCIATED(ydcv%ibgn_scale)) DEALLOCATE(ydcv%ibgn_scale)
ydcv%lalloc = .false.

NULLIFY(ydcv%struct)

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:DEALLOCATE_JB_CTLVEC',1,ZHOOK_HANDLE)
END SUBROUTINE deallocate_jb_ctlvec

! ------------------------------------------------------------------

SUBROUTINE check_jbcv(ydcv)
TYPE(jb_control_vector), INTENT(IN) :: ydcv

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:CHECK_JBCV',0,ZHOOK_HANDLE)
IF (.NOT.(ydcv%lalloc)) THEN
  CALL ABOR1('Jb Control vector not allocated')
ENDIF
!yt the following is temporary, lalloc can be removed after
!yt this has been tested.
IF (ASSOCIATED(ydcv%data) .AND. .NOT.(ydcv%lalloc)) THEN
  CALL ABOR1('Jb Control vector associated but not lalloc')
ENDIF
IF (.NOT.ASSOCIATED(ydcv%data) .AND. ydcv%lalloc) THEN
  CALL ABOR1('Jb Control vector lalloc but not associated')
ENDIF

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:CHECK_JBCV',1,ZHOOK_HANDLE)
END SUBROUTINE check_jbcv

! ------------------------------------------------------------------

SUBROUTINE check_jbcv_jbcv(ydcv1,ydcv2)
TYPE(jb_control_vector), INTENT(IN) :: ydcv1, ydcv2

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:CHECK_JBCV_JBCV',0,ZHOOK_HANDLE)
IF (.NOT.(ydcv1%lalloc .AND. ydcv2%lalloc)) THEN
  CALL ABOR1('Jb Control vectors not allocated')
ENDIF
IF (ydcv1.NEQV.ydcv2) THEN
  CALL ABOR1('Jb Control vectors are incompatible')
ENDIF

IF ((ydcv1%nsmax/=ydcv2%nsmax) .OR. &
 &((ydcv1%nmsmax/=ydcv2%nmsmax).AND.(ydcv1%LELAM))) THEN
  CALL ABOR1('Jb Control vectors have different resolution')
ENDIF

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:CHECK_JBCV_JBCV',1,ZHOOK_HANDLE)
END SUBROUTINE check_jbcv_jbcv

! ------------------------------------------------------------------

LOGICAL FUNCTION equiv_jbcv(ydcv1,ydcv2)
TYPE(jb_control_vector), INTENT(IN) :: ydcv1
TYPE(jb_control_vector), INTENT(IN) :: ydcv2
LOGICAL :: ll

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:EQUIV_JBCV',0,ZHOOK_HANDLE)
ll = .true.
ll = ll .AND. (ydcv1%ns3d   == ydcv2%ns3d)
ll = ll .AND. (ydcv1%ns2d   == ydcv2%ns2d)
ll = ll .AND. (ydcv1%ns1d   == ydcv2%ns1d)

equiv_jbcv=ll
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:EQUIV_JBCV',1,ZHOOK_HANDLE)
END FUNCTION equiv_jbcv
  
! ------------------------------------------------------------------
  
LOGICAL FUNCTION nequiv_jbcv(ydcv1,ydcv2)
TYPE(jb_control_vector), INTENT(IN) :: ydcv1
TYPE(jb_control_vector), INTENT(IN) :: ydcv2
  
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:NEQUIV_JBCV',0,ZHOOK_HANDLE)
nequiv_jbcv = .NOT. equiv_jbcv(ydcv1,ydcv2)
  
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_BASE_MOD:NEQUIV_JBCV',1,ZHOOK_HANDLE)
END FUNCTION nequiv_jbcv

! ------------------------------------------------------------------

END MODULE JB_CONTROL_VECTORS_BASE_MOD
