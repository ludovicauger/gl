subroutine xformev (kdprob,kmxvec,ldanerr)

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
!                          ldanerr - Calculate analysis error variance?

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
!              SAVMINI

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
!       Y.Tremolet  00-08-15 - use module TRAJECTORY
!	G.Desroziers 02-09-16 - also treat Aladin mean wind trajectory

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,NS3D     ,NS2D    ,NPROMA
USE YOMGEM   , ONLY : NGPTOT
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2
USE YOMLAP   , ONLY : NSPINDX
USE YOMCT0   , ONLY : LFDBOP   ,LOBS
USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,SCALP    ,RSCALPSQRT_DV
USE YOMVAR   , ONLY : MCGLVEC  ,LMPCGL   ,LTWCGL   ,LWRIEVEC ,LBGM ,NOANEF ,&
                    & LEVECCNTL,LEVECGRIB,NWRIEVEC
USE YOMJG    , ONLY : LSUBFG
USE YOMJGPV  , ONLY : LBALPV
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,VCGLEV   ,&
            &RCGLEV   ,NVCGLPC  ,NVCGLEV
USE YOMMP    , ONLY : NOUTTYPE
USE YOMIO    , ONLY : LPPTSF
USE YOMVRTL  , ONLY : L131TL
USE YOMANEB  , ONLY : ANEBUF
USE YOMMSC   , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE YOM_DISTRIBUTED_VECTORS
USE TRAJECTORY, ONLY: ltrajgp, get_traj_spec
USE YOMCAIN  , ONLY : CAIN, CAININ
USE YOMOP    , ONLY : CFNCGL

IMPLICIT NONE

!    DUMMY REAL
REAL_B :: ZDUM(1,1)

TYPE (distributed_vector), ALLOCATABLE, DIMENSION(:) :: zcglwk

INTEGER_M, INTENT(IN) :: kdprob,kmxvec
LOGICAL,   INTENT(IN) :: ldanerr

REAL_B :: zlam(kmxvec),zmat(kmxvec,kmxvec),&
     &zave3d(NFLSUR,NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS3D),&
     &zave2d(NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS2D)
REAL_B, ALLOCATABLE :: zbge(:,:),zane(:,:)
INTEGER_M :: inpcvs,invecs,invtot,i,info &
       &,IOUTTYPE,ipct,istc,iendc,ikl

REAL_B :: za2bmin_ratio
INTEGER_M :: jk,jj,ji,jm,jkg,jkglo
logical llfdbop,LLPPTSF,LL131TL,LLOBS
type (distributed_vector) :: zy
CHARACTER CLFCGL*9

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "savmini.h"
END INTERFACE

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

if (JPRB == N_DEFAULT_REAL_KIND) then
  call SPOTRF ('L',invtot,zmat,kmxvec,info)
else if (JPRB == N_DOUBLE_KIND) then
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

if (LWRIEVEC .AND. LEVECGRIB) then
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
IF (ldanerr .and. .NOT.(LBGM .OR. LTRAJGP)) THEN
  CALL get_traj_spec(SP5A3,SP5A2,ZDUM)
  call STEPO('0E0000000')
ENDIF

!--- Save background errors in memory.
IF (ldanerr .and. LBGM) THEN
  ALLOCATE(zbge(NGPTOT,NOANEF))
  ALLOCATE(zane(NPROMA,NOANEF))
  ipct=1
  do jkglo=1,NGPTOT,NPROMA
    istc=1
    iendc=min(NPROMA,NGPTOT-jkglo+1)
    call SC2RDG(ANEBUF,ipct,jkglo,istc,iendc,zane)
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

DO jj=1,invtot
  MCGLVEC = jj

  zy%local(:) = zcglwk(jj)%local(:)*rscalpsqrt_dv%local(:)

  if (LWRIEVEC .AND. LEVECCNTL .AND. jj<=NWRIEVEC) then
    if (LEVECGRIB) then
      call CAIN (zy)
      call wrmlpp ('?')
      call PPFLUSH
      call PPCLOSE
    else
      CLFCGL = CFNCGL
      WRITE(CLFCGL(7:),'(I3.3)') jj
      call SAVMINI (zy,CLFCGL)
    endif
  endif

  LSUBFG = .false.
  call CHAVARIN (zy)
  LSUBFG = .true.

  if (LWRIEVEC .AND. .NOT.LEVECCNTL .AND. jj<=NWRIEVEC) then
    if (LEVECGRIB) then
      call wrmlpp ('?')
      call PPFLUSH
      call PPCLOSE
    else
      call CAININ (zy)
      CLFCGL = CFNCGL
      WRITE(CLFCGL(7:),'(I3.3)') jj
      call savmini (zy,CLFCGL)
    endif
  endif

!--- Integrate TL model
  IF(LBGM) call CNT3TL

!--- transform to grid space and accumulate
! Remove unbalanced vorticity from data
  IF (LBALPV) THEN
    call balstpvinv
  ENDIF

!--- radiance computation needs trajectory, so use TL routines.

  if (ldanerr) call STEPOTL('0AA00B000')

ENDDO

call deallocate_vector (zy)
L131TL=LL131TL
LOBS=LLOBS

!--- Make sure the analysis error is not too small.
!--- The minimum allowed AN-error (zane) is a percentage
!--- of the BG-error (zbge). Both are variances.
IF (ldanerr .and. LBGM) THEN
  za2bmin_ratio=(0.30_JPRB**_TWO_)
  ipct=1
  do jkglo=1,NGPTOT,NPROMA
    istc=1
    iendc=min(NPROMA,NGPTOT-jkglo+1)
    call SC2RDG(ANEBUF,ipct,jkglo,istc,iendc,zane)
    do jkg=jkglo-1+istc,jkglo-1+iendc
      ikl = jkg-jkglo+1
      zane(ikl,:) = MAX(za2bmin_ratio*zbge(jkg,:),zane(ikl,:))
    enddo
    call SC2WRG(ANEBUF,ipct,jkglo,istc,iendc,zane)
  enddo
  DEALLOCATE(zane)
  DEALLOCATE(zbge)
ENDIF

if (LWRIEVEC .AND. LEVECGRIB) then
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

return

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

end subroutine xformev
