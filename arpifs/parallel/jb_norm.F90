SUBROUTINE jb_norm(cv,pcost)

!   Purpose.
!   --------
!     Define dot product for CONTROL_VECTOR type.
!
!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   --------------
!     Original   02-10-24
!     C.Fischer  03-03-07 Aladin spectral treatment added.
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0, ONLY: NPROC
USE YOMVAR, ONLY: LTOVSREP
USE YOMCVA, ONLY: NVATOVV
USE YOMDIMO, ONLY: NOBTOVG, NOBTOV, NOBTOVBP
USE YOMTVRAD, ONLY: NVATOVOFF
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS
USE MPL_MODULE

IMPLICIT NONE

TYPE(control_vector), INTENT(IN) :: cv
REAL_B, INTENT(OUT) :: pcost
TYPE(SPECTRAL_FIELD) :: zfld
REAL_B :: zz
INTEGER_M, ALLOCATABLE :: igrb3(:),igrb2(:)
INTEGER_M :: jj

! This could be optimized. Each of the dot products contains a
! MPL_ALLGATHER, they should be combined together like in
! dot_product_ctlvec. Wave number 0 has a different coefficient
! in the norm computation.

ALLOCATE(igrb3(cv%ns3d))
ALLOCATE(igrb2(cv%ns2d))
igrb3(:)=0
igrb2(:)=0
CALL allocate_spec(zfld,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d,igrb3,igrb2)
zfld=cv%data(cv%bgn_ic:cv%end_ic)
zz=SPECTRAL_NORM(zfld, LDSQR=.true.)
CALL deallocate_spec(zfld)
DEALLOCATE(igrb3)
DEALLOCATE(igrb2)
pcost=zz

IF (cv%ltovscv) THEN
  CALL dot_product_tovs(cv%data(cv%bgn_tv:cv%end_tv), &
                      & cv%data(cv%bgn_tv:cv%end_tv), zz)
  pcost=pcost+zz
ENDIF

! contribution from mean wind components if LAM and if present in cv
IF (cv%lam1d) THEN
  DO jj=cv%bgn_la,cv%end_la
    pcost=pcost+cv%data(jj)*cv%data(jj)
  ENDDO
ENDIF

RETURN
! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE dot_product_tovs(tovscv1,tovscv2,prod)

REAL_B, INTENT(IN) :: tovscv1(NOBTOV*NVATOVV), tovscv2(NOBTOV*NVATOVV)
REAL_B, INTENT(OUT) :: prod

REAL_B :: zbufs(NOBTOV), zbufr(NOBTOVG), zprodg(NOBTOVG)
INTEGER_M :: ii,jj,jp,ileng,ilens,jjii
INTEGER_M :: ilenr(NPROC)

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

prod=_ZERO_
IF (LTOVSREP) THEN
  ilens=NOBTOV
  ilenr(:)=NOBTOVBP(:)
  ileng=SUM(ilenr(:))
  IF (ileng/=NOBTOVG) CALL ABOR1('dot_product_tovs: ileng/=NOBTOVG')

  zbufs(:)=_ZERO_
  jjii=0
  DO jj=1,NOBTOV
    DO ii=1,NVATOVV
      jjii=jjii+1
      zbufs(jj)=zbufs(jj) + tovscv1(jjii)*tovscv2(jjii)
    ENDDO
  ENDDO

  CALL MPL_ALLGATHERV(PSENDBUF=zbufs(1:ilens),PRECVBUF=zbufr,&
   & KRECVCOUNTS=ilenr,KCOMM=MPL_COMM,CDSTRING='JB_NORM:')

! Reorder for reproducibility
  ii=0
  DO jp=1,NPROC
    DO jj=1,NOBTOVBP(jp)
      ii=ii+1
      zprodg(NVATOVOFF(jp)+jj)=zbufr(ii)
    ENDDO
  ENDDO
  IF (ii/=NOBTOVG) CALL ABOR1('ALLGATHER_TOVS: ii/=NOBTOVG')

  DO jj=1,NOBTOVG
    prod = prod + zprodg(jj)
  ENDDO
ELSE
  DO ii=1,NVATOVV*NOBTOV
    prod=prod + tovscv1(ii)*tovscv2(ii)
  ENDDO
  CALL MPL_ALLREDUCE(prod,'SUM',LDREPROD=.false.)
ENDIF

RETURN
END SUBROUTINE dot_product_tovs

! ------------------------------------------------------------------

END SUBROUTINE jb_norm
