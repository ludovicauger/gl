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
!       None yet!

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
#include "hugekind.h"

USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,NS3D     ,NS2D
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOMLAP   , ONLY : NSPINDX
USE YOMCT0   , ONLY : NPRINTLEV,LALLOPR
USE YOMCVA   , ONLY : NVADIM   ,NVAFRE   ,SCALPSQRT_DV
USE YOMVAR   , ONLY : CFNPCV   ,NPCVECS  ,LMPCGL
USE YOMJG    , ONLY : LSUBFG   ,LINVJGNRI
USE YOMLUN   , ONLY : NULOUT
USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,NVCGLPC
USE YOMMSC   , ONLY : N_REAL_B_KIND, N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

type(distributed_vector) :: zcglwk(NPCVECS)

INTEGER_M :: indarr(NPCVECS)
REAL_B :: zp(NVADIM),zq(NVADIM),zr(NVADIM),&
     &zlam(NPCVECS),zU(NPCVECS,NPCVECS),&
     &zUUT(NPCVECS,NPCVECS),zwork(3*NPCVECS),&
     &zave3d(NFLSUR,NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS3D),&
     &zave2d(NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS2D)
character*16 clfile
REAL_H :: dlps

type (distributed_vector) :: zp_dv

!     LOCAL INTEGER SCALARS
INTEGER_M :: i, info, ik, inpcv, iu, J, ji, jj, jk, jvec

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINV, llp

!     LOCAL REAL SCALARS
REAL_B :: za, zrn


INTERFACE
#include "readvec.h"
END INTERFACE

llp = NPRINTLEV >= 1.OR. LALLOPR
iu = NULOUT

!--- assign work file

DO J=1,NPCVECS
  CALL ALLOCATE_VECTOR (zcglwk(J),NVADIM)
ENDDO

CALL ALLOCATE_VECTOR (zp_dv,NVADIM)

!--- save elements of SPA3 and SPA2

do jk=1,NS3D
  do jj=NVAFRE+1,NSEFRE
    do ji=1,NFLSUR
      zave3d(ji,jj,jk) = SPA3(ji,NSPINDX(jj),jk)
    ENDDO
  ENDDO
ENDDO

do jk=1,NS2D
  do jj=NVAFRE+1,NSEFRE
    zave2d(jj,jk) = SPA2(NSPINDX(jj),jk)
  ENDDO
ENDDO


!--- read vectors, apply change of variable and copy to work file

LSUBFG = .false.
LLINV  = LINVJGNRI
LINVJGNRI = .true.

do jvec=1,NPCVECS
  clfile = CFNPCV
  write(clfile(7:9),'(I3.3)') jvec
  call readvec (clfile)

  do jk=1,NS3D
    do jj=NVAFRE+1,NSEFRE
      do ji=1,NFLSUR
        SPA3(ji,NSPINDX(jj),jk)   = _ZERO_
      enddo
    enddo
  enddo

  do jk=1,NS2D
    do jj=NVAFRE+1,NSEFRE
      SPA2(NSPINDX(jj),jk)   = _ZERO_
    enddo
  enddo

  call CHAVAR (zcglwk(jvec))
  zcglwk(jvec)%local(:) = zcglwk(jvec)%local(:) * scalpsqrt_dv%local(:)
ENDDO

LSUBFG = .true.
LINVJGNRI = LLINV

!--- restore SPA3 and SPA2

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


!--- Perform Householder transformations to reduce the matrix of vectors
!--- to upper triangular

do jj=1,NPCVECS
  zq(1:NVADIM) = zcglwk(jj)

  dlps = 0d0
  do jk=jj+1,NVADIM
    dlps = dlps + zq(jk)*zq(jk)
  ENDDO

  if (zq(jj) < _ZERO_) then
    zU(jj,jj) = -sqrt(dlps+zq(jj)*zq(jj))
  else
    zU(jj,jj) =  sqrt(dlps+zq(jj)*zq(jj))
  endif

  zq(jj) = zq(jj) - zU(jj,jj)

  dlps = dlps + zq(jj)*zq(jj)

  do jk=jj,NVADIM
    zq(jk) = zq(jk)*sqrt(_TWO_/dlps)
    zp(jk) = zq(jk)
  ENDDO

  do jk=1,jj-1
    zU(jk,jj) = zq(jk)
  ENDDO

  zcglwk(jj) = zq(1:NVADIM)

  do ji=jj+1,NPCVECS
    zq(1:NVADIM) = zcglwk(ji)

    dlps = 0d0
    do jk=jj,NVADIM
      dlps = dlps + zp(jk)*zq(jk)
    ENDDO

    do jk=jj,NVADIM
      zq(jk) = zq(jk) - dlps*zp(jk)
    ENDDO

    zcglwk(ji) = zq(1:NVADIM)
  ENDDO
ENDDO


!--- Multiply the upper triangle by its transpose and find eigenvectors
!--- and eigenvalues

do jj=1,NPCVECS
  do ji=jj,NPCVECS
    zUUT(ji,jj) = _ZERO_
    do jk=ji,NPCVECS
      zUUT(ji,jj) = zUUT(ji,jj) + zU(ji,jk)*zU(jj,jk)
    ENDDO
  ENDDO
ENDDO

if (N_REAL_B_KIND == N_DEFAULT_REAL_KIND) then
  call SSYEV ('V','L',NPCVECS,zUUT,NPCVECS,zlam,zwork,SIZE(zwork),info)
else if (N_REAL_B_KIND == N_DOUBLE_KIND) then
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
  zlam(jk) = _ONE_/(_ONE_-zlam(jk))
ENDDO

write (NULOUT,*) 'preppcm: eigenvalues found are: ',(zlam(ji),ji=1,NPCVECS)

!--- sort eigenvalues with positive eigenvalues after any negative
!--- eigenvalues and with positive eigenvalues sorted in decreasing
!--- order of abs(lambda-1)

do ji=1,NPCVECS
  indarr(ji) = ji
ENDDO

!--- straight insertion sort courtesy of Numerical Recipies

do jj=2,NPCVECS
  za = zlam(jj)
  ik = indarr(jj)
  do ji=jj-1,1,-1
    if (zlam(ji) > _ZERO_ .and.&
     &(abs(zlam(ji)-_ONE_) >= abs(za-_ONE_) .or. za <= _ZERO_)) goto 7400
    zlam(ji+1) = zlam(ji)
    indarr(ji+1) = indarr(ji)
  ENDDO
  ji = 0
  7400 zlam(ji+1) = za
  indarr(ji+1) = ik
ENDDO

inpcv = NPCVECS
7600 if (zlam(inpcv) <= _ZERO_) then
  write (NULOUT,*) 'Warning - negative or zero eigenvalue: ',zlam(inpcv)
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
IF(LLP)WRITE(IU,9) 'RCGLPC   ',SIZE(RCGLPC   ),SHAPE(RCGLPC   )
NVCGLPC = inpcv
RCGLPC(:) = zlam(1:inpcv)

!--- apply Householder transformations to the eigenvectors to get the
!--- eigenvectors of the preconditioner

do jj=1,inpcv
  zq(1:NVADIM) = zcglwk(NPCVECS)

  do jk=1,NPCVECS-1
    zr(jk) = zU(jk,indarr(jj))
  ENDDO

  zrn = zU(NPCVECS,indarr(jj))
  do jk=NPCVECS,NVADIM
    zr(jk) = -zq(NPCVECS)*zrn*zq(jk)
  ENDDO
  zr(NPCVECS) = zr(NPCVECS) + zrn

  do ji=NPCVECS-1,1,-1
    zq(1:NVADIM) = zcglwk(ji)

    dlps = 0d0
    do jk=ji,NVADIM
      dlps = dlps + zr(jk)*zq(jk)
    ENDDO

    do jk=ji,NVADIM
      zr(jk) = zr(jk) - dlps*zq(jk)
    ENDDO
  ENDDO

  dlps = 0d0
  do jk=1,NVADIM
    dlps = dlps + zr(jk)*zr(jk)
  ENDDO

  do jk=1,NVADIM
    zr(jk) = zr(jk)/sqrt(dlps)
  ENDDO

    VCGLPC(jj) = zr(1:NVADIM)
ENDDO

DO J=1,NPCVECS
  CALL DEALLOCATE_VECTOR (zcglwk(J))
ENDDO

CALL DEALLOCATE_VECTOR (zp_dv)

NPCVECS = inpcv

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

return
end
