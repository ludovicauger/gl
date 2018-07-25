MODULE CONTROL_VECTORS_BASE_MIX
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!   Purpose.
!   --------
!     This module contains the definition of the CONTROL_VECTOR type
!     and basic routines (allocate, deallocate).
!
!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   -------------- 
!     Original   25-Jul-2004 Split from CONTROL_VECTORS
!     A. Deckmyn 01-Oct-2008 LAM-wavelet Jb
!     M. Fisher  15-Feb-2013 Put globals into structures. Introduce JB_CONTROL_VECTORS
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE SPECTRAL_FIELDS_MOD, ONLY: SPECTRAL_FIELD, INQ_SPEC, DEALLOCATE_SPEC
USE CONTROL_VECTORS_DATA_MIX, ONLY: CONTROL_VECTOR_DATA_STRUCT
USE JB_CONTROL_VECTORS_BASE_MOD, ONLY: JB_CONTROL_VECTOR, &
                                & ALLOCATE_JB_CTLVEC_NODATA, &
                                & DEALLOCATE_JB_CTLVEC_NODATA
USE YOMLUN, ONLY : NULOUT

IMPLICIT NONE
PRIVATE
PUBLIC control_vector, allocate_ctlvec, deallocate_ctlvec, &
     & OPERATOR (.EQV.), OPERATOR (.NEQV.), check

! ------------------------------------------------------------------

TYPE CONTROL_VECTOR
  LOGICAL :: linitcv, ltovscv, lam1d, lwaveletjb, ltscv, lelam, lalpha
  REAL(KIND=JPRB), POINTER :: data(:) => NULL()
  INTEGER(KIND=JPIM) :: nsmax, nmsmax, nmoderr, nserr, npara,nalpha,nca2d
  INTEGER(KIND=JPIM) :: ns3d, ns2d, ns1d, nve3d, nve2d
  INTEGER(KIND=JPIM) :: nsizel, nsizeg, nscales
  TYPE(JB_CONTROL_VECTOR), POINTER  :: initcv => NULL()
  REAL(KIND=JPRB), POINTER :: moderr(:) => NULL()
  REAL(KIND=JPRB), POINTER :: tovscv(:) => NULL()
  REAL(KIND=JPRB), POINTER :: lamcv (:) => NULL()
  REAL(KIND=JPRB), POINTER :: params(:) => NULL()
  REAL(KIND=JPRB), POINTER :: tscv(:) => NULL()
  REAL(KIND=JPRB), POINTER :: alpha(:) => NULL()
  LOGICAL :: lalloc = .false.
  TYPE(CONTROL_VECTOR_DATA_STRUCT), POINTER :: struct => NULL()
END TYPE CONTROL_VECTOR

! ------------------------------------------------------------------

INTERFACE allocate_ctlvec
MODULE PROCEDURE allocate_cv, allocate_cv_cv
END INTERFACE

INTERFACE check
MODULE PROCEDURE check_cv, check_cv_cv
END INTERFACE

INTERFACE OPERATOR (.EQV.)
MODULE PROCEDURE equiv_cv
END INTERFACE

INTERFACE OPERATOR (.NEQV.)
MODULE PROCEDURE nequiv_cv
END INTERFACE

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE allocate_cv(ydcv,ksmax,kmsmax,kmerr,kserr,kparam,&
                     & kalpha,& 
                     & ldinit,ldtovs,&
                     & ldlam,ldalpha, &
                     & ks3d,ks2d,ks1d,ke3d,ke2d,ka2d,knscales,ldts)

USE CONTROL_VECTORS_DATA_MIX, only : CTLVEC_STRUCT
TYPE(control_vector), INTENT(OUT) :: ydcv
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: ksmax,kmsmax,kmerr,kserr,kparam
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: kalpha
LOGICAL, OPTIONAL, INTENT(IN) :: ldinit,ldtovs,ldlam, ldts
LOGICAL, OPTIONAL, INTENT(IN) :: ldalpha
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: ks3d,ks2d,ks1d,ke3d,ke2d,knscales
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: ka2d

INTEGER(KIND=JPIM) :: ibgn_ic,iend_ic,ibgn_me,iend_me,ibgn_tv,iend_tv, &
                    & ibgn_la,iend_la,ibgn_pa,iend_pa,ibgn,ilen,jj, &
                    & ibgn_ts,iend_ts,&
                    & ibgn_ac,iend_ac 
TYPE(SPECTRAL_FIELD) :: ylsp

! Default values
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:ALLOCATE_CV',0,ZHOOK_HANDLE)

IF (.NOT.ASSOCIATED(CTLVEC_STRUCT)) THEN
  CALL ABOR1('Trying to allocate a control_vector, but CTLVEC_STRUCT is not initialised')
ENDIF


ydcv%struct => CTLVEC_STRUCT

ydcv%linitcv   = ydcv%struct%linitcv
ydcv%lelam     = ydcv%struct%lelam
ydcv%lalpha    = ydcv%struct%lalpha

ydcv%nsmax     = ydcv%struct%nsmax
ydcv%nmsmax    = ydcv%struct%nmsmax
ydcv%nmoderr   = ydcv%struct%nmoderr
ydcv%nalpha    = ydcv%struct%nalpha

ydcv%nserr     = ydcv%struct%nserr
ydcv%ltovscv   = ydcv%struct%ltovscv
ydcv%lam1d     = ydcv%struct%lelam
ydcv%ns3d      = ydcv%struct%nctl3
ydcv%ns2d      = ydcv%struct%nctl2
ydcv%ns1d      = ydcv%struct%nctl1
ydcv%nve3d     = ydcv%struct%nve3d
ydcv%nve2d     = ydcv%struct%nve2d
ydcv%nca2d     = ydcv%struct%nca2d

ydcv%ns1d      = ydcv%struct%nctl1
ydcv%npara     = ydcv%struct%nparam
ydcv%lwaveletjb= ydcv%struct%lwaveletjb
if (ydcv%struct%lwaveletjb) then
  ydcv%nscales = ydcv%struct%nscales
endif
ydcv%ltscv=ydcv%struct%ltscv


! Check for optional arguments
IF (PRESENT(ldinit))   ydcv%linitcv = ldinit
IF (PRESENT(ksmax))    ydcv%nsmax   = ksmax
IF (PRESENT(kmsmax))   ydcv%nmsmax  = kmsmax
IF (PRESENT(kmerr))    ydcv%nmoderr = kmerr
IF (PRESENT(kserr))    ydcv%nserr   = kserr
IF (PRESENT(ldtovs))   ydcv%ltovscv = ldtovs
IF (PRESENT(ldlam ))   ydcv%lam1d   = ldlam
IF (PRESENT(ks3d))     ydcv%ns3d    = ks3d
IF (PRESENT(ks2d))     ydcv%ns2d    = ks2d
IF (PRESENT(ks1d))     ydcv%ns1d    = ks1d
IF (PRESENT(ke3d))     ydcv%nve3d   = ke3d
IF (PRESENT(ke2d))     ydcv%nve2d   = ke2d
IF (PRESENT(kparam))   ydcv%npara   = kparam
IF (PRESENT(knscales)) ydcv%nscales = knscales
IF (PRESENT(ldts)) ydcv%ltscv=ldts
IF (PRESENT(ldalpha)) ydcv%lalpha=ldalpha
IF (PRESENT(kalpha)) ydcv%nalpha=kalpha
IF (PRESENT(ka2d)) ydcv%nca2d=ka2d


!cf To avoid stupid array bound violation
IF (ydcv%ns1d==0) ydcv%lam1d=.false.

IF (ydcv%linitcv) THEN
  ALLOCATE(ydcv%initcv)
  ! Setup Jb control vector, but don't allocate ydcv%initcv%data
  CALL ALLOCATE_JB_CTLVEC_NODATA(ydcv%initcv,ydcv%nsmax,ydcv%nmsmax, &
                              &  ydcv%ns3d,ydcv%ns2d,ydcv%ns1d,ydcv%nscales)

  ! Reserve space in yd%data for the Jb control vector
  ydcv%nsizel=ydcv%initcv%nsizel
  ydcv%nsizeg=ydcv%initcv%nsizeg
  ibgn_ic = 1
  iend_ic = ydcv%initcv%nsizel
ELSE
  ydcv%nsizel=0
  ydcv%nsizeg=0
ENDIF

IF (ydcv%nmoderr>0) THEN
  CALL inq_spec(ylsp,ydcv%nserr,ydcv%nserr,ydcv%nve3d,ydcv%nve2d,0)
  ilen = ydcv%nmoderr * ylsp%nspsizel
  ibgn_me = ydcv%nsizel + 1
  iend_me = ydcv%nsizel + ilen
  ydcv%nsizel = ydcv%nsizel + ilen
  ilen = ydcv%nmoderr * ylsp%nspsizeg
  ydcv%nsizeg = ydcv%nsizeg + ilen
  CALL deallocate_spec(ylsp)
ENDIF

IF (ydcv%nalpha>0) THEN
 write(NULOUT,*) 'allocate_cv:allocate alpha: nalpha', ydcv%nalpha
 write(NULOUT,*) 'allocate_cv:allocate alpha: nca2d', ydcv%nca2d
  CALL inq_spec(ylsp,ydcv%nsmax,ydcv%nmsmax,0,ydcv%nca2d,0)
  ilen = ylsp%nspsizel
  ibgn_ac = ydcv%nsizel + 1
  iend_ac = ydcv%nsizel + ilen
  ydcv%nsizel = ydcv%nsizel + ilen
  ilen = ylsp%nspsizeg
  ydcv%nsizeg = ydcv%nsizeg + ilen
  
  CALL deallocate_spec(ylsp)
ENDIF



IF (ydcv%ltovscv) THEN
  ilen = ydcv%struct%nlentovscv*ydcv%struct%nvatovv
  ibgn_tv = ydcv%nsizel + 1
  iend_tv = ydcv%nsizel + ilen
  ydcv%nsizel = ydcv%nsizel + ilen
  ydcv%nsizeg = ydcv%nsizeg + ydcv%struct%nlentovscvg*ydcv%struct%nvatovv
ENDIF

IF (ydcv%ltscv) THEN
   ilen = ydcv%struct%nobntv
   ibgn_ts= ydcv%nsizel + 1
   iend_ts= ydcv%nsizel + ilen
   ydcv%nsizel = ydcv%nsizel + ilen
   ydcv%nsizeg = ydcv%nsizeg + ydcv%struct%nobntvg
ENDIF

IF (ydcv%lam1d) THEN
  ilen=ydcv%struct%nflevl*ydcv%ns1d
  ibgn_la = ydcv%nsizel + 1
  iend_la = ydcv%nsizel + ilen
  ydcv%nsizel = ydcv%nsizel + ilen
  ydcv%nsizeg = ydcv%nsizeg + ydcv%struct%nflevg*ydcv%ns1d
ENDIF

IF (ydcv%npara>0) THEN
  ibgn_pa = ydcv%nsizel + 1
  iend_pa = ydcv%nsizel + ydcv%npara
  ydcv%nsizel = ydcv%nsizel + ydcv%npara
  ydcv%nsizeg = ydcv%nsizeg + ydcv%npara
ENDIF

ALLOCATE(ydcv%data(1:ydcv%nsizel))
ydcv%lalloc = .true.

IF (ydcv%linitcv  ) THEN
  ydcv%initcv%data => ydcv%data(ibgn_ic:iend_ic)
  ydcv%initcv%lalloc = .true.
ENDIF
IF (ydcv%nalpha>0) ydcv%alpha => ydcv%data(ibgn_ac:iend_ac)

IF (ydcv%nmoderr>0) ydcv%moderr => ydcv%data(ibgn_me:iend_me)
IF (ydcv%ltovscv  ) ydcv%tovscv => ydcv%data(ibgn_tv:iend_tv)
IF (ydcv%ltscv    ) ydcv%tscv   => ydcv%data(ibgn_ts:iend_ts)
IF (ydcv%lam1d    ) ydcv%lamcv  => ydcv%data(ibgn_la:iend_la)
IF (ydcv%npara>0  ) ydcv%params => ydcv%data(ibgn_pa:iend_pa)
call flush(NULOUT)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:ALLOCATE_CV',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_cv

! ------------------------------------------------------------------

SUBROUTINE allocate_cv_cv(ydcv,ydin)
TYPE(control_vector), INTENT(OUT) :: ydcv
TYPE(control_vector), INTENT(IN)  :: ydin
LOGICAL :: llinit,lltovs,lllam,llts,llalpha

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:ALLOCATE_CV_CV',0,ZHOOK_HANDLE)
llinit=ydin%linitcv
lltovs=ydin%ltovscv
lllam =ydin%lam1d
llts=ydin%ltscv
llalpha=ydin%lalpha

CALL allocate_cv(ydcv, ksmax=ydin%nsmax, kmsmax=ydin%nmsmax, &
               & kmerr=ydin%nmoderr, kserr=ydin%nserr,kparam=ydin%npara, &
               & kalpha=ydin%nalpha,&
               & ldinit=llinit, ldtovs=lltovs, ldlam=lllam, &
               & ldalpha=llalpha,&
               & ks3d=ydin%ns3d, ks2d=ydin%ns2d, ks1d=ydin%ns1d, &
               & ke3d=ydin%nve3d, ke2d=ydin%nve2d, &
               & ka2d=ydin%nca2d,&
               & ldts=llts)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:ALLOCATE_CV_CV',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_cv_cv

! ------------------------------------------------------------------

SUBROUTINE deallocate_ctlvec(ydcv)
TYPE(control_vector), INTENT(INOUT) :: ydcv

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:DEALLOCATE_CTLVEC',0,ZHOOK_HANDLE)
IF (ydcv%linitcv) THEN
  CALL DEALLOCATE_JB_CTLVEC_NODATA (ydcv%initcv)
  DEALLOCATE(ydcv%initcv)
  NULLIFY(ydcv%initcv)
ENDIF
IF (ASSOCIATED(ydcv%moderr)) NULLIFY(ydcv%moderr)
IF (ASSOCIATED(ydcv%tovscv)) NULLIFY(ydcv%tovscv)
IF (ASSOCIATED(ydcv%lamcv )) NULLIFY(ydcv%lamcv )
IF (ASSOCIATED(ydcv%alpha )) NULLIFY(ydcv%alpha )
IF (ASSOCIATED(ydcv%params)) NULLIFY(ydcv%params)
IF (ASSOCIATED(ydcv%tscv))   NULLIFY(ydcv%tscv)
IF (ASSOCIATED(ydcv%data)) DEALLOCATE(ydcv%data)
ydcv%lalloc = .false.

NULLIFY(ydcv%struct)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:DEALLOCATE_CTLVEC',1,ZHOOK_HANDLE)
END SUBROUTINE deallocate_ctlvec

! ------------------------------------------------------------------

SUBROUTINE check_cv(ydcv)
TYPE(control_vector), INTENT(IN) :: ydcv

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:CHECK_CV',0,ZHOOK_HANDLE)
IF (.NOT.(ydcv%lalloc)) THEN
  CALL ABOR1('Control vector not allocated')
ENDIF
!yt the following is temporary, lalloc can be removed after
!yt this has been tested.
IF (ASSOCIATED(ydcv%data) .AND. .NOT.(ydcv%lalloc)) THEN
  CALL ABOR1('Control vector associated but not lalloc')
ENDIF
IF (.NOT.ASSOCIATED(ydcv%data) .AND. ydcv%lalloc) THEN
  CALL ABOR1('Control vector lalloc but not associated')
ENDIF

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:CHECK_CV',1,ZHOOK_HANDLE)
END SUBROUTINE check_cv

! ------------------------------------------------------------------

SUBROUTINE check_cv_cv(ydcv1,ydcv2)
TYPE(control_vector), INTENT(IN) :: ydcv1, ydcv2

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:CHECK_CV_CV',0,ZHOOK_HANDLE)
IF (.NOT.(ydcv1%lalloc .AND. ydcv2%lalloc)) THEN
  CALL ABOR1('Control vectors not allocated')
ENDIF
IF (ydcv1.NEQV.ydcv2) THEN
  CALL ABOR1('Control vectors are incompatible')
ENDIF

IF ((ydcv1%nsmax/=ydcv2%nsmax) .OR. (ydcv1%nserr/=ydcv2%nserr) .OR. &
 &((ydcv1%nmsmax/=ydcv2%nmsmax).AND.(ydcv1%LELAM))) THEN
  CALL ABOR1('Control vectors have different resolution')
ENDIF

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:CHECK_CV_CV',1,ZHOOK_HANDLE)
END SUBROUTINE check_cv_cv

! ------------------------------------------------------------------

LOGICAL FUNCTION equiv_cv(ydcv1,ydcv2)
TYPE(control_vector), INTENT(IN) :: ydcv1
TYPE(control_vector), INTENT(IN) :: ydcv2
LOGICAL :: ll

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:EQUIV_CV',0,ZHOOK_HANDLE)
ll = .true.
ll = ll .AND. (ydcv1%linitcv.EQV.ydcv2%linitcv)
ll = ll .AND. (ydcv1%ltovscv.EQV.ydcv2%ltovscv)
ll = ll .AND. (ydcv1%lam1d  .EQV.ydcv2%lam1d  )

ll = ll .AND. (ydcv1%nalpha == ydcv2%nalpha)
ll = ll .AND. (ydcv1%nca2d  == ydcv2%nca2d)
ll = ll .AND. (ydcv1%lalpha .EQV. ydcv2%lalpha)


ll = ll .AND. (ydcv1%nmoderr== ydcv2%nmoderr)
ll = ll .AND. (ydcv1%ns3d   == ydcv2%ns3d)
ll = ll .AND. (ydcv1%ns2d   == ydcv2%ns2d)
ll = ll .AND. (ydcv1%ns1d   == ydcv2%ns1d)
ll = ll .AND. (ydcv1%nve3d  == ydcv2%nve3d)
ll = ll .AND. (ydcv1%nve2d  == ydcv2%nve2d)
ll = ll .AND. (ydcv1%npara  == ydcv2%npara)

equiv_cv=ll
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:EQUIV_CV',1,ZHOOK_HANDLE)
END FUNCTION equiv_cv
  
! ------------------------------------------------------------------
  
LOGICAL FUNCTION nequiv_cv(ydcv1,ydcv2)
TYPE(control_vector), INTENT(IN) :: ydcv1
TYPE(control_vector), INTENT(IN) :: ydcv2
  
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:NEQUIV_CV',0,ZHOOK_HANDLE)
nequiv_cv = .NOT. equiv_cv(ydcv1,ydcv2)
  
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_BASE_MIX:NEQUIV_CV',1,ZHOOK_HANDLE)
END FUNCTION nequiv_cv

! ------------------------------------------------------------------

END MODULE CONTROL_VECTORS_BASE_MIX
