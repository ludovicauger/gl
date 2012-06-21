subroutine suskf

!-----------------------------------------------------------------------
!   SUSKF - Setup for the Simplified Kalman Filter

!   Purpose.
!   -------- 

!   Interface.
!   ----------
!      CALL SUSKF

!   Externals.
!   ----------

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original   97-01-16

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLSUR   ,NSMAX    ,NSEFRE   ,NS3D     ,&
            &NS2D    ,LSPO3
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPQ      ,SPVOR    ,&
            &SPDIV   ,SPO3
USE YOMLAP   , ONLY : NSPINDX  ,NASM0    ,MYMS
USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVAFIE   ,SCALP_DV ,SCALPSQRT_DV
USE YOMJG    , ONLY : LSUBFG   ,LSPFCE
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMSKF   , ONLY : LSKF     ,LWRISKF  ,NSKFVECS ,NWRISKF  ,&
            &SKFROT  ,SKFMAT   ,SKFSUBMAT,CINSKFY  ,CINSKFZ
USE YOMDYN   , ONLY : TSTEP
USE YOMOP    , ONLY : CFNSKFY  ,CFNSKFZ
USE YOMMSC   , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE YOMCAIN  , ONLY : CAIN     ,CAININ
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

#include "namskf.h"

REAL_B :: zave3d(NFLSUR,NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS3D),&
     &zave2d(NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS2D)
REAL_B, ALLOCATABLE, DIMENSION(:,:) :: zU,zmat
REAL_B, ALLOCATABLE, DIMENSION(:)   :: zlam,zwork1,zwork2
TYPE(distributed_vector), ALLOCATABLE :: zzvecs(:)
character*16 clfile
INTEGER_M :: ji,jj,jvec,istart,iend,itries,jtry,info
REAL_B :: zritz,zps,zalpha
LOGICAL llspfce

INTERFACE
#include "readvec.h"
END INTERFACE

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!       1. Set default values

LSKF     =.false.
LWRISKF  =.false.
NSKFVECS =10
NWRISKF  = 6*3600/TSTEP
CINSKFY  = CFNSKFY
CINSKFZ  = CFNSKFZ

!       2. Read the Namelist

CALL POSNAM(NULNAM,'NAMSKF')
READ (NULNAM,NAMSKF)
WRITE(NULOUT,NAMSKF)

IF (.not.LSKF) RETURN

WRITE (NULOUT,'(//'' Simplified Kalman Filter''/' //&
                 &''' ------------------------''/)')

!       3. Allocate Arrays

ALLOCATE (SKFMAT(NSKFVECS))
ALLOCATE (SKFROT(NSKFVECS))
DO JJ=1,NSKFVECS
  CALL ALLOCATE_VECTOR (SKFMAT(JJ),NVADIM)
  CALL ALLOCATE_VECTOR (SKFROT(JJ),NVADIM)
ENDDO
ALLOCATE (SKFSUBMAT(NSKFVECS,NSKFVECS))

ALLOCATE (zzvecs(NSKFVECS))
DO jvec=1,NSKFVECS
  CALL ALLOCATE_VECTOR (zzvecs(jvec),NVADIM)
ENDDO
ALLOCATE (zU     (NSKFVECS,NSKFVECS))
ALLOCATE (zmat   (NSKFVECS,NSKFVECS))
ALLOCATE (zlam   (NSKFVECS))
ALLOCATE (zwork1 (NSKFVECS))
ALLOCATE (zwork2 (NSKFVECS))

do jj=NVAFRE+1,NSEFRE
  zave3d(:,jj,:) = SPA3(:,NSPINDX(jj),:)
enddo

do jj=NVAFRE+1,NSEFRE
  zave2d(jj,:) = SPA2(NSPINDX(jj),:)
enddo

LSUBFG = .false.
LLSPFCE= LSPFCE
LSPFCE = .true.

!       4. read vectors and eigenvalues and apply the change of variable
!          (to Euclidean control space)

do jvec=1,NSKFVECS
  do jj=NVAFRE+1,NSEFRE
    SPA3(:,NSPINDX(jj),:) = 0.0_JPRB
    SPA2(  NSPINDX(jj),:) = 0.0_JPRB
  enddo

  LSKF   = .true.
  clfile = CINSKFY
  write(clfile(7:9),'(I3.3)') jvec
  call readvec (clfile,zritz)
  zlam(jvec) = zritz
  SPQ(:,:) = 0.0_JPRB
  IF (LSPO3) SPO3(:,:)=0.0_JPRB

  LSKF   = .false.
  call CHAVAR (SKFROT(jvec))

  SKFROT(jvec)%local(:) = SKFROT(jvec)%local(:) * SCALPSQRT_DV%local(:)
  call CAIN (SKFROT(jvec))
  if (ANY(MYMS(:)==0)) then
    SPVOR(:,NASM0(0)) = 0.0_JPRB
    SPDIV(:,NASM0(0)) = 0.0_JPRB
  endif
  call CAININ (SKFROT(jvec))
  istart=MAX(SKFROT(jvec)%local_start,NVAFIE*NVAFRE+1)
  iend  =MIN(SKFROT(jvec)%local_end  ,NVADIM)
  SKFROT(jvec)%local(istart:iend) = 0.0_JPRB

  do jj=NVAFRE+1,NSEFRE
    SPA3(:,NSPINDX(jj),:) = 0.0_JPRB
    SPA2(  NSPINDX(jj),:) = 0.0_JPRB
  enddo

  LSKF   = .true.
  clfile = CINSKFZ
  write(clfile(7:9),'(I3.3)') jvec
  call readvec (clfile)
  SPQ(:,:) = 0.0_JPRB
  IF (LSPO3) SPO3(:,:)=0.0_JPRB

  LSKF   = .false.
  call CAININ (zzvecs(jvec))
  zzvecs(jvec)%local(:) = zzvecs(jvec)%local(:) *SCALP_DV%local(:) /zlam(jvec)
  call CAIN (zzvecs(jvec))
  zzvecs(jvec)%local(:) = 0.0_JPRB
  call CHAVARINAD (zzvecs(jvec))
  WHERE (SCALPSQRT_DV%local(:) /= 0.0_JPRB )
    zzvecs(jvec)%local(:) = zzvecs(jvec)%local(:) / SCALPSQRT_DV%local(:)
  ELSEWHERE
    zzvecs(jvec)%local(:) = 0.0_JPRB
  ENDWHERE
  istart=MAX(zzvecs(jvec)%local_start,NVAFIE*NVAFRE+1)
  iend  =MIN(zzvecs(jvec)%local_end  ,NVADIM)
  zzvecs(jvec)%local(istart:iend) = 0.0_JPRB
enddo

WRITE (NULOUT,*) 'Eigenvalues are: ',zlam(1:NSKFVECS)

LSUBFG = .true.
LSKF   = .true.
LSPFCE = LLSPFCE

do jj=NVAFRE+1,NSEFRE
  SPA3(:,NSPINDX(jj),:) = zave3d(:,jj,:)
  SPA2(  NSPINDX(jj),:) = zave2d(  jj,:)
enddo

!       6. Generate the Housholder transformations which rotate
!          coordinates so that SKFROT is upper triangular. Save
!          this upper triangle in zU and replace SKFROT with the
!          vectors which define the Householder transformations.

do jj=1,NSKFVECS
  zwork1(1:jj) = dvsection (SKFROT(jj),1,jj)
  zps = DOT_PRODUCT(SKFROT(jj),SKFROT(jj))&
   &-DOT_PRODUCT(zwork1(1:jj),zwork1(1:jj))

  if (zwork1(jj) < 0.0_JPRB) then
    zU(jj,jj) = -sqrt(zps+zwork1(jj)*zwork1(jj))
  else
    zU(jj,jj) =  sqrt(zps+zwork1(jj)*zwork1(jj))
  endif

  zwork1(jj) = zwork1(jj) - zU(jj,jj)

  zps = zps + zwork1(jj)*zwork1(jj)

  if (jj >= SKFROT(jj)%local_start .and.&
   &jj <= SKFROT(jj)%local_end        )&
   &SKFROT(jj)%local(jj) = zwork1(jj)

  istart = MAX(jj,SKFROT(jj)%local_start)
  iend   = SKFROT(jj)%local_end
  SKFROT(jj)%local(istart:iend) =&
   &SKFROT(jj)%local(istart:iend)*sqrt(_TWO_/zps)

  zU(1:jj-1,jj) = zwork1(1:jj-1)

  do ji=jj+1,NSKFVECS
    zps = DOT_PRODUCT (SKFROT(ji),SKFROT(jj))
    if (jj > 1) then
      zwork2(1:jj-1) = dvsection (SKFROT(ji),1,jj-1)
      zps = zps - DOT_PRODUCT (zwork1(1:jj-1),zwork2(1:jj-1))
    endif
    istart = MAX(jj,SKFROT(ji)%local_start)
    iend   = SKFROT(ji)%local_end
    SKFROT(ji)%local(istart:iend) = SKFROT(ji)%local(istart:iend)&
     &-zps*SKFROT(jj)%local(istart:iend)
  enddo
enddo

!          explicitly zero the low elements

do jj=2,NSKFVECS
  istart = SKFROT(jj)%local_start
  iend   = MIN(jj-1,SKFROT(jj)%local_end)
  SKFROT(jj)%local(istart:iend) = 0.0_JPRB
enddo

!       7. Rotate the 'z' vectors

do jj=1,NSKFVECS
  do ji=1,NSKFVECS
    zps = DOT_PRODUCT (zzvecs(ji),SKFROT(jj))
    zzvecs(ji)%local(:) = zzvecs(ji)%local(:) - zps*SKFROT(jj)%local(:)
  enddo
enddo

!       8. Solve for the elements of the inverse covariance matrix

do jj=1,NSKFVECS
  SKFMAT(jj) = zzvecs(jj)
  do ji=1,jj-1
    SKFMAT(jj)%local(:) = SKFMAT(jj)%local(:)-SKFMAT(ji)%local(:)*zU(ji,jj)
  enddo
  SKFMAT(jj) = SKFMAT(jj)/zU(jj,jj)
enddo

!       9. Calculate Cholesky decomposition of E - alpha*transpose(F)*F
!          where alpha is chosen to ensure positive definiteness

WRITE (NULOUT,*) 'Inverse covariance matrix for the subspace:'
do jj=1,NSKFVECS
  zU(:,jj) = dvsection (SKFMAT(jj),1,NSKFVECS)
  WRITE (NULOUT,*) 'column ',jj,':'
  WRITE (NULOUT,*) zU(:,jj)
  if (zU(jj,jj) <= 0.0_JPRB) then
    write (NULOUT,*) 'Error: non-positive diagonal element'
    call ABOR1 ('SUSKF: non-positive diagonal element')
  endif
enddo

do jj=1,NSKFVECS
  do ji=1,jj-1
    zU(ji,jj) = _HALF_*(zU(ji,jj) + zU(jj,ji))
    zU(jj,ji) = zU(ji,jj)
  enddo
enddo

itries=4
zalpha = 1.0_JPRB
DO jtry=1,itries+1

  do jj=1,NSKFVECS
    istart = SKFMAT(jj)%local_start
    iend   = MIN(jj,SKFMAT(jj)%local_end)
    SKFMAT(jj)%local(istart:iend) = zU(istart:iend,jj)
    zwork1(:) = dvsection (SKFMAT(jj),1,NSKFVECS)
    do ji=1,jj
      zwork2 = dvsection (SKFMAT(ji),1,NSKFVECS)
      zwork1(ji) = zwork1(ji)&
       &- DOT_PRODUCT(SKFMAT(jj),SKFMAT(ji))&
       &+ DOT_PRODUCT(zwork1,zwork2)
      if (ji >= SKFMAT(jj)%local_start .and.&
       &ji <= SKFMAT(jj)%local_end        )&
       &SKFMAT(jj)%local(ji) = zwork1(ji)
    enddo
  enddo

  do jj=1,NSKFVECS
    zmat(1:jj,jj) = dvsection (SKFMAT(jj),1,jj)
  enddo

  if (JPRB == N_DEFAULT_REAL_KIND) then
    call SPOTRF ('U',NSKFVECS,zmat,NSKFVECS,info)
  else if (JPRB == N_DOUBLE_KIND) then
    call DPOTRF ('U',NSKFVECS,zmat,NSKFVECS,info)
  else
    call ABOR1 ('REAL_B is neither default real nor double precision')
  endif

  do jj=1,NSKFVECS
    istart = SKFMAT(jj)%local_start
    iend   = MIN(jj,SKFMAT(jj)%local_end)
    SKFMAT(jj)%local(istart:iend) = zmat(istart:iend,jj)
  enddo

  if (info == 0) then
    EXIT
  else if (info > 0 .and. jtry <= itries) then
    zalpha = zalpha*_HALF_
    if (jtry == itries) zalpha=0.0_JPRB
    write (NULOUT,*) 'Warning: reducing x-correlations by ',zalpha
    do jj=1,NSKFVECS
      istart = MAX (NSKFVECS+1,SKFMAT(jj)%local_start)
      iend   = SKFMAT(jj)%local_end
      SKFMAT(jj)%local(istart:iend) =zalpha * SKFMAT(jj)%local(istart:iend)
    enddo
  else
    write (NULOUT,*) 'Error: Cholesky decomp. failed in suskf'
    call ABOR1 ('Cholesky decomposition failed in suskf')
  endif
ENDDO

!       9.5 Copy elements of SKFMAT into SKFSUBMAT

do jj=1,NSKFVECS
  SKFSUBMAT(:,jj) = dvsection (SKFMAT(jj),1,NSKFVECS)
enddo

!      10. Dealocate arrays

DO jvec=1,NSKFVECS
  CALL DEALLOCATE_VECTOR (zzvecs(jvec))
ENDDO
DEALLOCATE (zzvecs)
DEALLOCATE (zU    )
DEALLOCATE (zmat  )
DEALLOCATE (zlam  )
DEALLOCATE (zwork1)
DEALLOCATE (zwork2)

return
end
