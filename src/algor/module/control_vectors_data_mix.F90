MODULE CONTROL_VECTORS_DATA_MIX
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE MPL_DATA_MODULE, ONLY : MPL_RANK

!   Purpose.
!   --------
!     Setup and store parameters from IFS not available in IFSAUX.
!
!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   -------------- 
!     Original   25-Jul-2004
!     A. Deckmyn 01-Oct-2008 : LAM wavelet Jb
!     M. Fisher  15-Feb-2013 : Introduce structures (CTLVEC_STRUCT, etc.)
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM

IMPLICIT NONE
SAVE
PRIVATE
PUBLIC CONTROL_VECTOR_DATA_STRUCT, &
     & CTLVEC_STRUCT, &
     & SETUP_CTLVEC, &
     & DESTROY_CONTROL_VECTOR_DATA_STRUCT

TYPE CONTROL_VECTOR_DATA_STRUCT
  INTEGER(KIND=JPIM) :: nsmax, nmsmax, nserr, nmoderr, &
           & nalpha,&
           & mytovoff, nctl3, nctl2, nctl1, nparam, nscales, &
           & nproma, n_regions_ns, n_regions_ew, &
           & my_region_ns, my_region_ew, myproc,&
           & nlentovscv, nlentovscvg, nvatovv, nflevl, nflevg,&
           & mytsoff, nobntv, nobntvg, nve3d, nve2d,&
           & nca2d, &
           & mysetw,nprtrw,nproc

  INTEGER(KIND=JPIM), POINTER :: mylevs(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: nblocksl(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: nblocksg(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: ngptotl(:,:,:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: ngptotg(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: ngrb(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: nlentovscvp(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: nvatovoff(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: n_regions(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: ngrbe(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: ngrba(:) => NULL()

  LOGICAL :: linitcv, ltovscv, lelam, lwaveletjb, ltscv,lrepro
  LOGICAL :: lalpha
END TYPE CONTROL_VECTOR_DATA_STRUCT

TYPE(CONTROL_VECTOR_DATA_STRUCT), POINTER :: CTLVEC_STRUCT

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE SETUP_CTLVEC(handle,kctl3,kctl2,kctl1,&
                      & kgrb,ldinit,ksmax,kmsmax, &
                      & kmerr,kve3d,kve2d,kserr,kgrbe,kparam,ldlam, &
                      & ldalpha, kalpha,kva2d,kgrbacv,&
                      & ldwavelet, ldtovs,klentovscv,klentovscvg, &
                      & klentovscvp, kvatovv,kvatovoff, &
                      & kproma,kflevl,kflevg,kylevs, &
                      & knscales,kblocksl,kblocksg,kgptotl,kgptotg, &
                      & k_regions,k_regions_ns,k_regions_ew, &
                      & kseta,ksetb,kproc,kmyproc, &
                      & kobntv,kobntvg,ldts,ktsoff,ldrepro,kmysetw,kprtrw)

IMPLICIT NONE

TYPE(CONTROL_VECTOR_DATA_STRUCT), POINTER :: handle
INTEGER(KIND=JPIM), INTENT(IN) :: kctl3,kctl2,kctl1
INTEGER(KIND=JPIM), INTENT(IN) :: kgrb(kctl3+kctl2)
INTEGER(KIND=JPIM), INTENT(IN) :: ksmax,kmsmax,kmerr,kserr,kparam
INTEGER(KIND=JPIM), INTENT(IN) :: kve3d,kve2d
INTEGER(KIND=JPIM), INTENT(IN) :: kgrbe(kve3d+kve2d)

INTEGER(KIND=JPIM),  INTENT(IN) :: kalpha
LOGICAL,  INTENT(IN) :: ldalpha
INTEGER(KIND=JPIM),  INTENT(IN) :: kva2d
INTEGER(KIND=JPIM),  INTENT(IN) :: kgrbacv(kva2d)

LOGICAL, INTENT(IN) :: ldinit, ldtovs, ldwavelet
LOGICAL, INTENT(IN),OPTIONAL :: ldts
INTEGER(KIND=JPIM), INTENT(IN) :: klentovscv, klentovscvg, kvatovv
LOGICAL, INTENT(IN) :: ldlam
INTEGER(KIND=JPIM), INTENT(IN) :: kflevl, kflevg, knscales,kproc,kmyproc,  &
                                & kproma, k_regions_ns, k_regions_ew, kseta, ksetb
INTEGER(KIND=JPIM), INTENT(IN) :: kylevs(kflevl), kblocksl(knscales), &
                                & kblocksg(knscales), kgptotg(knscales), &
                                & kgptotl(knscales,k_regions_ns,k_regions_ew)
INTEGER(KIND=JPIM), INTENT(IN) :: klentovscvp(:)
INTEGER(KIND=JPIM), INTENT(IN) :: kvatovoff(:)
INTEGER(KIND=JPIM), INTENT(IN) :: k_regions(:)
INTEGER(KIND=JPIM), INTENT(IN) :: kprtrw,kmysetw
INTEGER(KIND=JPIM),OPTIONAL :: kobntv, kobntvg
INTEGER(KIND=JPIM),OPTIONAL :: ktsoff
LOGICAL, INTENT(IN) :: ldrepro


REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_DATA_MIX:SETUP_CTLVEC',0,ZHOOK_HANDLE)
handle%nctl2=kctl2
handle%nctl3=kctl3
ALLOCATE(handle%ngrb(handle%nctl3+handle%nctl2))
handle%ngrb(:)=kgrb(:)
handle%nctl1=kctl1
handle%nsmax=ksmax
handle%nmsmax=kmsmax
handle%nmoderr=kmerr
handle%nve3d=kve3d
handle%nve2d=kve2d
ALLOCATE(handle%ngrbe(handle%nve3d+handle%nve2d))
handle%ngrbe(:)=kgrbe(:)
handle%linitcv=ldinit
handle%nserr=kserr
handle%ltovscv=ldtovs
handle%nlentovscv =klentovscv
handle%nlentovscvg=klentovscvg
handle%nvatovv=kvatovv
handle%nproc=kproc
IF (ldalpha) THEN
 handle%lalpha=ldalpha
 handle%nalpha=kalpha
 handle%nca2d=kva2d
 IF (handle%nca2d>0) THEN
  ALLOCATE(handle%ngrba(handle%nca2d))
  handle%ngrba(:)=kgrbacv(:) 
 ENDIF
ELSE
 handle%lalpha=.FALSE.
 handle%nalpha=0
 handle%nca2d=0 
ENDIF
if (handle%ltovscv) then
  ALLOCATE(handle%nlentovscvp(kproc))
  ALLOCATE(handle%nvatovoff(kproc))
  handle%nlentovscvp(:)=klentovscvp(:)
  handle%nvatovoff(:)=kvatovoff(:)
  handle%mytovoff=kvatovoff(kmyproc)
endif
ALLOCATE(handle%n_regions(k_regions_ns))
handle%lelam=ldlam
handle%nflevl=kflevl
handle%nflevg=kflevg
handle%nproma=kproma
handle%n_regions(1:k_regions_ns)=k_regions(1:k_regions_ns)
handle%n_regions_ns=k_regions_ns
handle%n_regions_ew=k_regions_ew
handle%my_region_ns=kseta
handle%my_region_ew=ksetb
handle%myproc=kmyproc
handle%mysetw=kmysetw
handle%nprtrw=kprtrw
IF (.NOT.ASSOCIATED(handle%MYLEVS)) ALLOCATE(handle%MYLEVS(handle%nflevl))
handle%MYLEVS(:)=kylevs(:)
handle%nparam=kparam
handle%lwaveletjb=ldwavelet
IF (ldwavelet) THEN
  IF (handle%lelam) THEN
    ! nblocks and nblocksg used for basic LAM wavelets data distribution
    ALLOCATE(handle%nblocksl(2))
    handle%nblocksl(:)=kblocksl(:)
    ALLOCATE(handle%nblocksg(2))
    handle%nblocksg(:)=kblocksg(:)
  ELSE
    handle%nscales=knscales
    ALLOCATE (handle%nblocksl(knscales))
    ALLOCATE (handle%nblocksg(knscales))
    ALLOCATE (handle%ngptotl(knscales,k_regions_ns,k_regions_ew))
    ALLOCATE (handle%ngptotg(knscales))
    handle%nblocksl(:)=kblocksl(:)
    handle%nblocksg(:)=kblocksg(:)
    handle%ngptotl(:,:,:)=kgptotl(:,:,:)
    handle%ngptotg(:)=kgptotg(:)
  ENDIF
ENDIF

IF (PRESENT(ldts)) THEN
   handle%ltscv=ldts
ELSE
   handle%ltscv=.FALSE.
ENDIF
IF (PRESENT(kobntv)) handle%nobntv=kobntv
IF (PRESENT(kobntvg)) handle%nobntvg=kobntvg
IF (PRESENT(ktsoff)) handle%mytsoff=ktsoff
handle%lrepro=ldrepro
IF (MPL_RANK <= 1) THEN
write(*,*)'SETUP_CTLVEC: CONTROL_VECTOR type has been setup.'
write(*,*)'SETUP_CTLVEC: LINITCV, LWAVELETJB, LREPRO=', &
          & handle%LINITCV,handle%LWAVELETJB,handle%LREPRO
write(*,*)'SETUP_CTLVEC: NMODERR, NPARAM=',handle%NMODERR,handle%NPARAM
write(*,*)'SETUP_CTLVEC: LTOVSCV, LELAM =',handle%LTOVSCV,handle%LELAM
write(*,*)'SETUP_CTLVEC: LALPHA,NALPHA,NCA2d =', handle%LALPHA, handle%NALPHA, &
          & handle%NCA2D
ENDIF

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_DATA_MIX:SETUP_CTLVEC',1,ZHOOK_HANDLE)
END SUBROUTINE SETUP_CTLVEC

! ------------------------------------------------------------------

SUBROUTINE DESTROY_CONTROL_VECTOR_DATA_STRUCT(handle)

IMPLICIT NONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(CONTROL_VECTOR_DATA_STRUCT), POINTER :: handle
IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_DATA_MIX:DESTROY_CONTROL_VECTOR_DATA_STRUCT',0,ZHOOK_HANDLE)

DEALLOCATE(handle%mylevs)
DEALLOCATE(handle%ngrb)
DEALLOCATE(handle%ngrbe)
DEALLOCATE(handle%n_regions)

if (handle%ltovscv) then
  DEALLOCATE(handle%nlentovscvp)
  DEALLOCATE(handle%nvatovoff)
endif

IF (handle%lwaveletjb) THEN
  DEALLOCATE(handle%nblocksl)
  DEALLOCATE(handle%nblocksg)
  IF (.NOT.handle%lelam) THEN
    DEALLOCATE (handle%ngptotl)
    DEALLOCATE (handle%ngptotg)
  ENDIF
ENDIF

IF (handle%lalpha) THEN
   IF (handle%nca2d>0) THEN
     DEALLOCATE(handle%ngrba)
   ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_DATA_MIX:DESTROY_CONTROL_VECTOR_DATA_STRUCT',1,ZHOOK_HANDLE)
END SUBROUTINE DESTROY_CONTROL_VECTOR_DATA_STRUCT

! ------------------------------------------------------------------

END MODULE CONTROL_VECTORS_DATA_MIX
