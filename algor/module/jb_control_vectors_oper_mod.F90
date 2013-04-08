MODULE JB_CONTROL_VECTORS_OPER_MOD
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!   Purpose.
!   --------
!     This module contains the basic operators associated
!     to the CONTROL_VECTOR type.
!
!   Author.
!   -------
!     M. Fisher
!
!   Modifications.
!   -------------- 
!     Original   09-Aug-2012 Split from CONTROL_VECTORS_OPER_MOD
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE SPECTRAL_FIELDS_MOD, ONLY: SPECTRAL_FIELD, ASSIGNMENT(=), &
                         & ALLOCATE_SPEC, DEALLOCATE_SPEC
USE JB_CONTROL_VECTORS_BASE_MOD, ONLY: JB_CONTROL_VECTOR, CHECK, OPERATOR(.NEQV.)
USE CONTROL_VECTORS_DATA_MIX

IMPLICIT NONE
PRIVATE
PUBLIC ASSIGNMENT(=), INVERSE

! ------------------------------------------------------------------

INTERFACE ASSIGNMENT (=)
MODULE PROCEDURE assign_jbcv_jbcv, assign_scalar_jbcv, assign_ar_jbcv, assign_jbcv_ar
END INTERFACE

INTERFACE INVERSE
MODULE PROCEDURE inverse_jbcv, inverse_jbcv_jbcv
END INTERFACE

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE assign_jbcv_jbcv(ydcv1,ydcv2)
TYPE(jb_control_vector), INTENT(INOUT) :: ydcv1
TYPE(jb_control_vector), INTENT(IN)    :: ydcv2
TYPE(spectral_field) :: ylsp1, ylsp2
LOGICAL :: ll_same_init
INTEGER(KIND=JPIM) :: ilen,i1,i2,il1,il2,jj,j

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:ASSIGN_JBCV_JBCV',0,ZHOOK_HANDLE)
CALL check(ydcv1)
CALL check(ydcv2)
IF (ydcv1.NEQV.ydcv2) THEN
  CALL ABOR1('Control vectors are incompatible')
ENDIF

ll_same_init = .true.
IF (ydcv1%lwaveletjb) THEN
  ll_same_init = ydcv1%nscales==ydcv2%nscales
ELSE
  ll_same_init = ydcv1%nsmax==ydcv2%nsmax
ENDIF

IF (ydcv1%LELAM) THEN
  ll_same_init = ll_same_init .AND. (ydcv1%nmsmax==ydcv2%nmsmax)
ENDIF

IF (ll_same_init) THEN
  CALL GSTATS(1460,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(j)
  DO j=1,SIZE(ydcv1%data)
    ydcv1%data(j) = ydcv2%data(j)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1460,1)
ELSE
  IF (ydcv1%lwaveletjb) THEN
     IF (ydcv1%lelam) CALL  ABOR1('LELAM-wavelets not implemented here.')
!--- NB: The finest scale of the lower-resolution control vector (ydcv2)
!    has a different grid than the corresponding scale of ydcv1. Ideally,
!    we should use the spherical transform to re-grid this scale. But,
!    for now we just zero it in ydcv1.

    ilen=ydcv1%ibgn_scale(ydcv1%nscales-ydcv2%nscales+2)-1
    ydcv1%data(1:ilen) = 0.0_JPRB
    IF (  SIZE(ydcv1%data(ilen+1:)) &
      & /=SIZE(ydcv2%data(ydcv2%ibgn_scale(2):))) THEN
      write(0,*)'size mismatch: ',SIZE(ydcv1%data(ilen+1:)), &
               &                  SIZE(ydcv2%data(ydcv2%ibgn_scale(2):))
      write(0,*)'ydcv1%ibgn_scale=',ydcv1%ibgn_scale
      write(0,*)'ydcv2%ibgn_scale=',ydcv2%ibgn_scale
      CALL ABOR1 ('size mismatch')
    ENDIF
    ydcv1%data(ilen+1:) = ydcv2%data(ydcv2%ibgn_scale(2):)

  ELSE
    CALL allocate_spec(ylsp1,ydcv1%nsmax,ydcv1%nmsmax, &
                     & ydcv1%ns3d,ydcv1%ns2d,ydcv1%ns1d,ydcv1%struct%ngrb)
    CALL allocate_spec(ylsp2,ydcv2%nsmax,ydcv2%nmsmax, &
                     & ydcv2%ns3d,ydcv2%ns2d,ydcv2%ns1d,ydcv1%struct%ngrb)
    ylsp2=ydcv2%data(:)
    ylsp1=ylsp2        ! spectral_field type does change of resolution
    ydcv1%data(:)=ylsp1
    CALL deallocate_spec(ylsp1)
    CALL deallocate_spec(ylsp2)
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:ASSIGN_JBCV_JBCV',1,ZHOOK_HANDLE)
END SUBROUTINE assign_jbcv_jbcv

! ------------------------------------------------------------------

SUBROUTINE assign_scalar_jbcv(ydcv,pscalar)
TYPE(jb_control_vector), INTENT(INOUT) :: ydcv
REAL(KIND=JPRB), INTENT(IN) :: pscalar

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:ASSIGN_SCALAR_JBCV',0,ZHOOK_HANDLE)
CALL check(ydcv)
ydcv%data = pscalar

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:ASSIGN_SCALAR_JBCV',1,ZHOOK_HANDLE)
END SUBROUTINE assign_scalar_jbcv

! ------------------------------------------------------------------

SUBROUTINE assign_ar_jbcv(ydcv,pvec)
TYPE(jb_control_vector), INTENT(INOUT) :: ydcv
REAL(KIND=JPRB), INTENT(IN) :: pvec(:)
INTEGER(KIND=JPIM) :: ilen,ioff,jf,ii,jj,jl,il,ibgn,iend,igptotg,jscale,ja,jb
TYPE(SPECTRAL_FIELD) :: ylsp

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:ASSIGN_AR_CV',0,ZHOOK_HANDLE)
CALL check(ydcv)

IF (SIZE(pvec) == ydcv%nsizel) then
  ydcv%data = pvec
ELSEIF (SIZE(pvec) == ydcv%nsizeg) then
  IF (.not.ydcv%lwaveletjb) THEN
    CALL allocate_spec(ylsp,ydcv%nsmax,ydcv%nmsmax, &
                     & ydcv%ns3d,ydcv%ns2d,ydcv%ns1d,ydcv%struct%ngrb)
    ilen=ylsp%nspsizeg
    ylsp=pvec(1:ilen)
    ydcv%data(:)=ylsp
    ioff=ilen
    CALL deallocate_spec(ylsp)
  ELSE
    igptotg=0
    DO jscale=1,ydcv%nscales
      DO ja=1,ydcv%struct%N_REGIONS_NS
        DO jb=1,ydcv%struct%N_REGIONS(ja)
          if (ja==ydcv%struct%my_region_ns .and. jb==ydcv%struct%my_region_ew) then
            ibgn=ydcv%ibgn_scale(jscale)
            ilen=ydcv%struct%nproma*(ydcv%struct%nflevg*ydcv%ns3d+ydcv%ns2d) &
                     & *ydcv%struct%nblocksl(jscale+ydcv%struct%NSCALES-ydcv%nscales)
            iend=ibgn+ilen-1
            ydcv%data(ibgn:iend) = pvec(igptotg+1:igptotg+ilen)
          endif
          igptotg=igptotg+ydcv%struct%ngptotl(jscale+ydcv%struct%NSCALES-ydcv%nscales,ja,jb)
        ENDDO
      ENDDO
    ENDDO
    if (igptotg /= sum(ydcv%struct%ngptotg(1+ydcv%struct%NSCALES-ydcv%nscales:))) &
      & CALL ABOR1 ('assign_ar_jbcv: indexing problem')
    ioff = igptotg
  ENDIF
ELSE 
  CALL ABOR1('Error: cannot assign array to control vector')
ENDIF

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:ASSIGN_AR_CV',1,ZHOOK_HANDLE)
END SUBROUTINE assign_ar_jbcv

! ------------------------------------------------------------------

SUBROUTINE assign_jbcv_ar(pvec,ydcv)
REAL(KIND=JPRB), INTENT(OUT) :: pvec(:)
TYPE(jb_control_vector), INTENT(IN) :: ydcv

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:ASSIGN_JBCV_AR',0,ZHOOK_HANDLE)
CALL check(ydcv)
IF (SIZE(pvec) == ydcv%nsizel) then
  pvec = ydcv%data
ELSE 
  CALL ABOR1('Error: cannot assign control vector to array')
ENDIF

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:ASSIGN_JBCV_AR',1,ZHOOK_HANDLE)
END SUBROUTINE assign_jbcv_ar

! ------------------------------------------------------------------

SUBROUTINE inverse_jbcv(ydcv)
TYPE(jb_control_vector), INTENT(INOUT) :: ydcv

! divide_cv fails on zero, inverse sets output to zero.
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:INVERSE_JBCV',0,ZHOOK_HANDLE)
CALL check(ydcv)
WHERE (ydcv%data == 0.0_JPRB)
  ydcv%data = 0.0_JPRB
ELSEWHERE
  ydcv%data = 1.0_JPRB/ydcv%data
ENDWHERE

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:INVERSE_JBCV',1,ZHOOK_HANDLE)
END SUBROUTINE inverse_jbcv

! ------------------------------------------------------------------

SUBROUTINE inverse_jbcv_jbcv(ydin,ydout)
TYPE(jb_control_vector), INTENT(IN)    :: ydin
TYPE(jb_control_vector), INTENT(INOUT) :: ydout

! divide_cv fails on zero, inverse sets output to zero.
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:INVERSE_JBCV_JBCV',0,ZHOOK_HANDLE)
CALL check(ydin,ydout)

WHERE (ydin%data == 0.0_JPRB)
  ydout%data = 0.0_JPRB
ELSEWHERE
  ydout%data = 1.0_JPRB/ydin%data
ENDWHERE

IF (LHOOK) CALL DR_HOOK('JB_CONTROL_VECTORS_OPER_MOD:INVERSE_JBCV_JBCV',1,ZHOOK_HANDLE)
END SUBROUTINE inverse_jbcv_jbcv

! ------------------------------------------------------------------

END MODULE JB_CONTROL_VECTORS_OPER_MOD
