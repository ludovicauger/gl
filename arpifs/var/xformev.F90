subroutine xformev (kdprob,kmxvec)

!-----------------------------------------------------------------------
!   XFORMEV - Transform eigenvectors from CONGRAD to model variable
!             space.

!   Purpose.
!   -------- 

!   Interface.
!   ----------
!      CALL XFORMEV (kdprob,kmxvec)

!      Explicit arguments: kdprob - Dimension of control vector
!                          kmxvec - Max number of vectors

!      Implicit input: eigenvalues and eigenvectors of the
!                      preconditioned Hessian in file CEVCGL

!   Externals.
!   ----------
!              MIO package
!              SPOTRF/DPOTRF (LAPACK)
!              PRECOND
!              CHAVARIN
!              WRMLPP
!              PPCLOSE
!              PPFLUSH
!              SETRAN
!              GASDEV
!              SIM4D
!              SCALEAE
!              VEC2GP

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original  94-04-29
!       L.Isaksen   95-06-06 - Reordering of spectral arrays
!       M.Fisher    95-06-06 - Output vectors in GRIB format
!       E.Andersson 96-08-01 - Precalculated SQRT(SCALP)
!       P. Unden    96-06-18 - Limit the alpha correction
!       M. Fisher   96-08-01 - Vectors optionally in memory
!       M. Fisher   96-11-26 - Use yom_distributed_vectors
!       M.Hamrud    98-01-10 - Minimisation fully parallelized
!       E.Andersson 98-05-19 - Sigma_b and BgQC for radiances

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,NS3D     ,NS2D    ,NPROMA   ,NDGSA
USE YOMGEM   , ONLY : NGPTOT
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOMLAP   , ONLY : NSPINDX
USE YOMCT0   , ONLY : LFDBOP   ,LOBS     ,LMESSP
USE YOMCT1   , ONLY : LTRAJGP
USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,SCALP    ,SCALPSQRT_DV
USE YOMVAR   , ONLY : MCGLVEC  ,LMPCGL   ,LTWCGL   ,LWRIEVEC ,LBGM ,&
            &NEXPBANE ,NPCKFANE ,NOANEF
USE YOMJG    , ONLY : LSUBFG
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,VCGLEV   ,&
            &RCGLEV   ,NVCGLPC  ,NVCGLEV
USE YOMMP    , ONLY : NOUTTYPE
USE YOMIO    , ONLY : LPPTSF
USE YOMVRTL  , ONLY : L131TL
USE YOMANEB  , ONLY : NLENANEB ,ANEBUF   ,NSTAANEB
USE YOMMSC   , ONLY : N_REAL_B_KIND, N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


TYPE (distributed_vector), ALLOCATABLE, DIMENSION(:) :: zcglwk

REAL_B :: zlam(kmxvec),zmat(kmxvec,kmxvec),&
     &zave3d(NFLSUR,NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS3D),&
     &zave2d(NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS2D)
REAL_B, ALLOCATABLE :: zbge(:,:),zane(:,:)

REAL_B :: za2bmin_ratio
INTEGER_M :: kdprob,kmxvec,inpcvs,invecs,invtot,i,info &
       &,IOUTTYPE,ipct,istc,iendc,ikl,iqbuf,idum
INTEGER_M :: jk,jj,ji,jm,jkg,jkglo
logical llfdbop,LLPPTSF,LL131TL,LLOBS

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE
type (distributed_vector) :: zy

!--- read eigenvalues of the preconditioner

if (LMPCGL) then
  inpcvs = NVCGLPC
  zlam(1:inpcvs) = RCGLPC(:)
else
  inpcvs = 0
endif

!--- read eigenvalues of the preconditioned Hessian

invecs = NVCGLEV
zlam(inpcvs+1:inpcvs+invecs) = RCGLEV(:)


!--- assign buffer for work file

invtot = min(kmxvec,invecs+inpcvs)

ALLOCATE (zcglwk(invtot))
DO i=1,invtot
  CALL ALLOCATE_VECTOR (zcglwk(i),kdprob)
ENDDO

!--- copy preconditioner vectors to work file

do jk=1,inpcvs
  zcglwk(jk)%local(:) = VCGLPC(jk)%local(:)*sqrt(zlam(jk)-_ONE_)
ENDDO

!--- copy and transform eigenvectors of preconditioned Hessian

do jk=1,invecs
  zcglwk(jk+inpcvs)%local(:) = VCGLEV(jk)%local(:)&
   &*sqrt(zlam(jk+inpcvs)-_ONE_)
ENDDO

!---  form the inner matrix for the Shermann-Morrison-Woodbury inversion

do jj=1,invtot
  do ji=jj,invtot
    zmat(ji,jj) = DOT_PRODUCT (zcglwk(jj),zcglwk(ji))
  ENDDO

  zmat(jj,jj) = zmat(jj,jj) + _ONE_
ENDDO

!--- Cholesky decompose

if (N_REAL_B_KIND == N_DEFAULT_REAL_KIND) then
  call SPOTRF ('L',invtot,zmat,kmxvec,info)
else if (N_REAL_B_KIND == N_DOUBLE_KIND) then
  call DPOTRF ('L',invtot,zmat,kmxvec,info)
else
  call ABOR1 ('REAL_B is neither default real nor double precision')
endif

if (info /= 0) then
  write (NULERR,*)'xformev: error computing Cholesky decomposition'
  write (NULERR,*) 'SPOTRF/DPOTRF returns info=',info
  call ABOR1('xformev: error computing Cholesky decomposition')
endif

!--- transform vectors

do ji=1,invtot
  do jm=1,ji-1
    zcglwk(ji)%local(:) = zcglwk(ji)%local(:)-zmat(ji,jm)*zcglwk(jm)%local(:)
  enddo
  zcglwk(ji)%local(:) = zcglwk(ji)%local(:)/zmat(ji,ji)
ENDDO

!--- Apply the change of variable to the eigenvectors and accumulate

do jk=1,NS3D
  do jj=NVAFRE+1,NSEFRE
    do ji=1,NFLSUR
      zave3d(ji,jj,jk) = SPA3(ji,NSPINDX(jj),jk)
      SPA3(ji,NSPINDX(jj),jk)   = _ZERO_
    ENDDO
  ENDDO
ENDDO

do jk=1,NS2D
  do jj=NVAFRE+1,NSEFRE
    zave2d(jj,jk) = SPA2(NSPINDX(jj),jk)
    SPA2(NSPINDX(jj),jk)   = _ZERO_
  ENDDO
ENDDO

if (LWRIEVEC) then
  LTWCGL = .true.
  llfdbop = LFDBOP
  LFDBOP = .false.
  IOUTTYPE=NOUTTYPE
  NOUTTYPE=1
  LLPPTSF = LPPTSF
  LPPTSF = .TRUE.
  call SUPP (' ')
endif

call allocate_vector (zy,NVADIM)

!--- Take bg to Fourier space, if necessary.
IF(.NOT.(LBGM .OR. LTRAJGP)) call STEPO('BE0000000')

!--- Save background errors in memory.
IF(LBGM) THEN
  ALLOCATE(zbge(NGPTOT,NOANEF))
  ALLOCATE(zane(NPROMA,NOANEF))
  if(.NOT.LMESSP) CALL ABOR1('XFORMEV: LBGM .NOT.LMESSP, option not coded')
  ipct=1
  do jkglo=1,NGPTOT,NPROMA
    istc=1
    iendc=min(NPROMA,NGPTOT-jkglo+1)
    call SC2RDG(NPROMA,ipct,NOANEF,IDUM,NDGSA,ANEBUF,&
     &NLENANEB,NSTAANEB(ipct),jkglo,&
     &.FALSE.,istc,iendc,NPCKFANE,NEXPBANE,zane)
    do jkg=jkglo-1+istc,jkglo-1+iendc
      ikl = jkg-jkglo+1
      zbge(jkg,:) = zane(ikl,:)
    enddo
  enddo
ENDIF

LL131TL=L131TL
LLOBS=LOBS
L131TL=.FALSE.
LOBS=.FALSE.
do jj=1,invtot
  MCGLVEC = jj

  iqbuf = 1

  WHERE (scalpsqrt_dv%local(:) /= _ZERO_)
    zy%local(:) = zcglwk(jj)%local(:)/scalpsqrt_dv%local(:)
  ELSEWHERE
    zy%local(:) = _ZERO_
  ENDWHERE

  LSUBFG = .false.
  call CHAVARIN (zy)
  LSUBFG = .true.

!--- Integrate TL model
  IF(LBGM) call CNT3TL

!--- transform to grid space and accumulate
!--- radiance computation needs trajectory, so use TL routines.

  call STEPOTL('0AA00B000')

  if (LWRIEVEC) then
    call wrmlpp ('?')
    call PPFLUSH
    call PPCLOSE
  endif
ENDDO

call deallocate_vector (zy)
L131TL=LL131TL
LOBS=LLOBS

!--- Make sure the analysis error is not too small.
!--- The minimum allowed AN-error (zane) is a percentage
!--- of the BG-error (zbge). Both are variances.
za2bmin_ratio=(0.30_JPRB**_TWO_)
IF(LBGM) THEN
  ipct=1
  do jkglo=1,NGPTOT,NPROMA
    istc=1
    iendc=min(NPROMA,NGPTOT-jkglo+1)
    call SC2RDG(NPROMA,ipct,NOANEF,IDUM,NDGSA,ANEBUF,&
     &NLENANEB,NSTAANEB(ipct),jkglo,&
     &.FALSE.,istc,iendc,NPCKFANE,NEXPBANE,zane)
    do jkg=jkglo-1+istc,jkglo-1+iendc
      ikl = jkg-jkglo+1
      zane(ikl,:) = MAX(za2bmin_ratio*zbge(jkg,:),zane(ikl,:))
    enddo
    call SC2WRG(NPROMA,ipct,NOANEF,IDUM,NDGSA,ANEBUF,&
     &NLENANEB,NSTAANEB(ipct),jkglo,&
     &.FALSE.,istc,iendc,NPCKFANE,NEXPBANE,zane)
  enddo
  DEALLOCATE(zane)
  DEALLOCATE(zbge)
ENDIF

if (LWRIEVEC) then
  LTWCGL = .false.
  LFDBOP = llfdbop
  NOUTTYPE=IOUTTYPE
  LPPTSF = LLPPTSF
  call SUPP (' ')
endif

do jk=1,NS3D
  do jj=NVAFRE+1,NSEFRE
    do ji=1,NFLSUR
      SPA3(ji,NSPINDX(jj),jk)   = zave3d(ji,jj,jk)
    ENDDO
  ENDDO
ENDDO

do jk=1,NS2D
  do jj=NVAFRE+1,NSEFRE
    SPA2(NSPINDX(jj),jk) = zave2d(jj,jk)
  ENDDO
ENDDO

DO i=1,SIZE(zcglwk)
  CALL DEALLOCATE_VECTOR (zcglwk(i))
ENDDO
DEALLOCATE (zcglwk)

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
return
end
