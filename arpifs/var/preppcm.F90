subroutine preppcm

!-----------------------------------------------------------------------
!   PREPPCM - Calculates the preconditioner for 'congrad'

!   Purpose.
!   -------- 

!   Interface.
!   ----------
!      CALL PREPPCM

!      Implicit input:  Vectors in CINCGL

!      Implicit output: Eigenvalues and eigenvectors of the
!                       preconditioner in CPCCGL
!   Externals.
!   ----------

!   Reference.
!   ----------
!       IFS Documentation Chapter 7 Section 5

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original   94-05-03
!     L.Isaksen    95-06-06 : Reordering of spectral arrays
!     M.Fisher     95-11-24 : Read vectors in GRIB format
!     E.Andersson  96-08-01 : Precalculated SQRT(SCALP)
!     M. Fisher    96-08-01 : Optionally store vectors in memory
!     M. Fisher    97-11-26 : USE YOM_DISTRIBUTED_VECTORS

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOMCT0   , ONLY : NPRINTLEV,LALLOPR
USE YOMCVA   , ONLY : NVADIM   ,NVAFRE   ,SCALPSQRT_DV
USE YOMVAR   , ONLY : CFNPCV   ,NPCVECS  ,LMPCGL, LEVECCNTL, LEVECGRIB,&
                  &   R_MAX_CNUM_PC
USE YOMJG    , ONLY : LSUBFG
USE YOMLUN   , ONLY : NULOUT
USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,NVCGLPC
USE YOMMSC   , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE YOMCAIN  , ONLY : CAININ, CAIN
USE YOMRINC  , ONLY : NTLVADIM
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

type(distributed_vector) :: zcglwk(NPCVECS)

INTEGER_M :: indarr(NPCVECS), istart, iend
REAL_B :: zq(NPCVECS),zlam(NPCVECS),zU(NPCVECS,NPCVECS),&
     &zUUT(NPCVECS,NPCVECS),zwork(3*NPCVECS)
character*16 clfile

!     LOCAL INTEGER SCALARS
INTEGER_M :: i, info, ik, inpcv, iu, J, ji, jj, jk, jvec

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINV, llp

!     LOCAL REAL SCALARS
REAL_B :: za, zps


INTERFACE
#include "readvec.h"
#include "getmini.h"
END INTERFACE

llp = NPRINTLEV >= 1.OR. LALLOPR
iu = NULOUT

!--- assign work file

DO J=1,NPCVECS
  CALL ALLOCATE_VECTOR (zcglwk(J),NVADIM)
ENDDO

SPA3(:,:,:) = 0.0_JPRB
SPA2(  :,:) = 0.0_JPRB

!--- read vectors, apply change of variable and copy to work file

LSUBFG = .false.

do jvec=1,NPCVECS
  clfile = CFNPCV
  write(clfile(7:9),'(I3.3)') jvec
  if (LEVECGRIB) then
    call readvec (clfile)
    if (LEVECCNTL) then
      call CAININ (zcglwk(jvec))
    else
      call CHAVAR (zcglwk(jvec))
    endif
  else
    call getmini (zcglwk(jvec),clfile,NTLVADIM)
    if (.not.LEVECCNTL) then
      call CAIN (zcglwk(jvec))
      call CHAVAR (zcglwk(jvec))
    endif
  endif

  zcglwk(jvec) = zcglwk(jvec) * scalpsqrt_dv
ENDDO

LSUBFG = .true.

!--- Perform Householder transformations to reduce the matrix of vectors
!--- to upper triangular

do jj=1,NPCVECS
  zq(1:jj) = DVSECTION (zcglwk(jj),1,jj)

  zps = DOT_PRODUCT(zcglwk(jj),zcglwk(jj)) - DOT_PRODUCT(zq(1:jj),zq(1:jj))

  if (zq(jj) < _ZERO_) then
    zU(jj,jj) = -sqrt(zps+zq(jj)*zq(jj))
  else
    zU(jj,jj) =  sqrt(zps+zq(jj)*zq(jj))
  endif

  zq(jj) = zq(jj) - zU(jj,jj)

  do jk=1,jj-1
    zU(jk,jj) = zq(jk)
  ENDDO

  zps = zps + zq(jj)*zq(jj)

  if (jj >= zcglwk(jj)%local_start .AND. jj <= zcglwk(jj)%local_end) &
    & zcglwk(jj)%local(jj) = zq(jj)

  istart = zcglwk(jj)%local_start
  iend   = MIN(jj-1,zcglwk(jj)%local_end)
  zcglwk(jj)%local(istart:iend) = 0.0_JPRB

  zcglwk(jj) = zcglwk(jj)*sqrt(2.0_JPRB/zps)

!--- we now have the Householder vector in zcglwk(jj), and the non-zero
!--- elements of the transformed vector in ZU. Now apply the Householder
!--- transformations to the remaining vectors.

  do ji=jj+1,NPCVECS
    zps = DOT_PRODUCT (zcglwk(jj),zcglwk(ji))
    zcglwk(ji) = zcglwk(ji) - zps*zcglwk(jj)
  ENDDO
ENDDO

!--- Multiply the upper triangle by its transpose and find eigenvectors
!--- and eigenvalues

do jj=1,NPCVECS
  do ji=jj+1,NPCVECS
    zU(ji,jj) = 0.0_JPRB
  enddo
enddo

do jj=1,NPCVECS
  do ji=jj,NPCVECS
    zUUT(ji,jj) = _ZERO_
    do jk=ji,NPCVECS
      zUUT(ji,jj) = zUUT(ji,jj) + zU(ji,jk)*zU(jj,jk)
    ENDDO
  ENDDO
ENDDO

if (JPRB == N_DEFAULT_REAL_KIND) then
  call SSYEV ('V','L',NPCVECS,zUUT,NPCVECS,zlam,zwork,SIZE(zwork),info)
else if (JPRB == N_DOUBLE_KIND) then
  call DSYEV ('V','L',NPCVECS,zUUT,NPCVECS,zlam,zwork,SIZE(zwork),info)
else
  call ABOR1 ('REAL_B is neither default real nor double precision')
endif

if (info /= 0) then
  write (NULOUT,*) 'preppcm: SSYEV/DSYEV returned with info=',info
  call ABOR1 ('preppcm: SSYEV/DSYEV returned non-zero return code')
endif

!--- convert to eigenvalues of the preconditioner

do jk=1,NPCVECS
  zlam(jk) = 1.0_JPRB / (1.0_JPRB - zlam(jk))
ENDDO

write (NULOUT,*) 'preppcm: eigenvalues found are: ',(zlam(ji),ji=1,NPCVECS)

!--- sort eigenvalues with eigenvalues larger than 1 after eigenvalues 
!--- smaller than 1 and with eigenvalues larger than 1 sorted in decreasing
!--- order

do ji=1,NPCVECS
  indarr(ji) = ji
ENDDO

!--- straight insertion sort courtesy of Numerical Recipies

do jj=2,NPCVECS
  za = zlam(jj)
  ik = indarr(jj)
  do ji=jj-1,1,-1
    if (zlam(ji)>1.0_JPRB .and. (zlam(ji)>=za .or. za<=1.0_JPRB)) goto 7400
    zlam(ji+1) = zlam(ji)
    indarr(ji+1) = indarr(ji)
  ENDDO
  ji = 0
  7400 zlam(ji+1) = za
  indarr(ji+1) = ik
ENDDO

inpcv = NPCVECS
7600 if (zlam(inpcv) <= _ZERO_) then
  write (NULOUT,*) 'Warning - eigenvalue less than 1: ',zlam(inpcv)
  inpcv = inpcv-1
  if (inpcv == 0) then
    write (NULOUT,*) 'preppcm: cannot form preconditioner - '//&
     &'no positive eigenvalues.'
    write (NULOUT,*)'preppcm: minimisation will not be preconditioned.'
    LMPCGL = .false.
    return
  endif
  goto 7600
endif

write (NULOUT,*)'Number of preconditioning vectors selected is ',inpcv

write (NULOUT,*) 'preppcm: selected eigenvalues are: ',(zlam(ji),ji=1,inpcv)

!--- Save eigenvalues

ALLOCATE (VCGLPC(inpcv))
DO i=1,inpcv
  CALL ALLOCATE_VECTOR (VCGLPC(i),NVADIM)
ENDDO

ALLOCATE (RCGLPC(inpcv))
IF (LLP) WRITE(IU,9) 'RCGLPC   ',SIZE(RCGLPC   ),SHAPE(RCGLPC   )

NVCGLPC = inpcv
RCGLPC(:) = MIN(R_MAX_CNUM_PC,zlam(1:inpcv))

!--- apply Householder transformations to the eigenvectors to get the
!--- eigenvectors of the preconditioner

DO jj=1,inpcv
  VCGLPC(jj) = 0.0_JPRB
  do ji=MAX(1,VCGLPC(jj)%local_start),MIN(NPCVECS,VCGLPC(jj)%local_end)
    VCGLPC(jj)%local(ji) = zUUT(ji,indarr(jj))
  enddo

  do ji=NPCVECS,1,-1
    zps = DOT_PRODUCT (zcglwk(ji),VCGLPC(jj))
    VCGLPC(jj) = VCGLPC(jj) - zps*zcglwk(ji)
  ENDDO
ENDDO

DO J=1,NPCVECS
  CALL DEALLOCATE_VECTOR (zcglwk(J))
ENDDO

NPCVECS = inpcv

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

return
end
