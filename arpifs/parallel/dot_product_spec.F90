SUBROUTINE dot_product_spec(spec1,spec2,prod,lnorm)

!   Purpose.
!   --------
!     Scalar product for distributed spectral variable
!
!   Author.
!   -------
!     Yannick Tremolet
!
!   Modifications.
!   --------------
!     Original   02-03-19
!     C.Fischer  03-03-05 Aladin spectral treatment added.
!
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0, ONLY: NPROC, NPRTRV, NPRTRW, LELAM
USE YOMLAP, ONLY: MYMS
USE SPECTRAL_FIELDS
USE MPL_MODULE

IMPLICIT NONE

TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec1, spec2
LOGICAL, INTENT(IN) :: lnorm
REAL_B, INTENT(OUT) :: prod

INTEGER_M :: ii,jb,jl,il,ifldl,ifldg,inumlev(NPRTRV),jj,kk
REAL_B, ALLOCATABLE :: zbufl(:),zbufg(:),zprod3(:)
REAL_B :: zprod2

! ------------------------------------------------------------------

CALL GSTATS(261,0)

IF (spec1.NEQV.spec2) CALL ABOR1('Spectral fields are not compatible')
IF ((spec1%nsmax/=spec2%nsmax).OR.((spec1%nmsmax/=spec2%nmsmax).AND.LELAM)) &
    & CALL ABOR1('Scalar product requires fields at the same resolution')

ifldl=spec1%nflevl
IF (spec1%ns2d>0) ifldl=ifldl+1
ALLOCATE(zbufl(ifldl))
ifldg=spec1%nflevg
IF (spec1%ns2g>0) ifldg=ifldg+1
ALLOCATE(zbufg(ifldg))
ALLOCATE(zprod3(spec1%nflevg))

inumlev(:)=spec1%numll(:)
WHERE (spec1%ns2l(:)>0) inumlev(:)=inumlev(:)+1

! Scalar product by level
! -----------------------
CALL dot_prod_waves(spec1,spec2,zbufl,lnorm)

! Gather values for all levels
! ----------------------------
CALL MPL_ALLGATHERV(PSENDBUF=zbufl(1:ifldl),PRECVBUF=zbufg,&
 & KRECVCOUNTS=inumlev,KCOMM=MPL_ALL_LEVS_COMM,CDSTRING='DOT_PRODUCT_SPEC')

! Reorder levels for reproducibility
! ----------------------------------
ii=0
DO jb=1,NPRTRV
  DO jl=1,spec1%numll(jb)
    il=spec1%nptrll(jb)+jl-1
    ii=ii+1
    zprod3(il)=zbufg(ii)
  ENDDO
  IF (spec1%ns2l(jb)>0) THEN
    ii=ii+1
    zprod2=zbufg(ii)
  ENDIF
ENDDO

! Sum all levels for 3D fields
! ----------------------------
prod=_ZERO_
DO jl=1,spec1%nflevg
  prod=prod+zprod3(jl)
ENDDO
IF (spec1%ns2g>0) THEN
  prod=prod+zprod2
ENDIF

DEALLOCATE(zbufl)
DEALLOCATE(zbufg)
DEALLOCATE(zprod3)

CALL GSTATS(261,1)

RETURN

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE dot_prod_waves(spec1,spec2,prodsp,lnorm)

TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec1, spec2
LOGICAL, INTENT(IN) :: lnorm
REAL_B, INTENT(OUT) :: prodsp(:)

INTEGER_M :: jf, jm, jn, jl, ja, js, iflds, im, ilen, ilens, ileng, jj, j3d
INTEGER_M :: ilenr(NPRTRW), iiismax, in
REAL_B, ALLOCATABLE :: zbufs(:), zbufr(:)
REAL_B, ALLOCATABLE :: zallms(:,:)

! ------------------------------------------------------------------

iflds=spec1%nflevl
IF (spec1%ns2d>0) iflds=iflds+1
IF (SIZE(prodsp)/=iflds) CALL ABOR1('prodsp wrong size')

ilens=iflds*spec1%NUMP
ilenr(:)=iflds*spec1%numpp(:)
ileng=SUM(ilenr)
ALLOCATE(zbufs(ilens))
ALLOCATE(zbufr(ileng))
IF (LELAM) THEN
  iiismax=spec1%nmsmax
ELSE
  iiismax=spec1%nsmax
ENDIF
ALLOCATE(zallms(iflds,0:iiismax))
zbufs(:)=_ZERO_

! Partial products for local Ms in send buffer
! --------------------------------------------
jl=spec1%nflevl
IF (.not.LELAM) THEN
  DO jf=1,spec1%ns3d
    jj=0
    DO jm=1,spec1%NUMP
      im=MYMS(jm)
      js=spec1%NASM0(im)-1
      ilen=2*(spec1%NSMAX-im+1)
      DO jn=1,ilen
        zbufs(jj+1:jj+jl) = zbufs(jj+1:jj+jl) &
            & + spec1%sp3d(:,js+jn,jf) * spec2%sp3d(:,js+jn,jf)
      ENDDO
      jj=jj+jl
    ENDDO
  ENDDO
ELSE
  DO jf=1,spec1%ns3d
    jj=0
    DO jm=1,spec1%NUMP
      im=MYMS(jm)
      js=spec1%NESM0(im)-1
      ilen=spec1%NCPL4M(im)
      DO jn=1,ilen
        in=(jn-1)/4
        zbufs(jj+1:jj+jl) = zbufs(jj+1:jj+jl) &
            & + spec1%sp3d(:,js+jn,jf) * spec2%sp3d(:,js+jn,jf)
      ENDDO
      jj=jj+jl
    ENDDO
  ENDDO
ENDIF

j3d=spec1%nflevl*spec1%NUMP
IF (.not.LELAM) THEN
  DO jf=1,spec1%ns2d
    DO jm=1,spec1%NUMP
      im=MYMS(jm)
      js=spec1%NASM0(im)-1
      ilen=2*(spec1%NSMAX-im+1)
      DO jn=1,ilen
        zbufs(j3d+jm) = zbufs(j3d+jm) &
            & + spec1%sp2d(js+jn,jf) * spec2%sp2d(js+jn,jf)
      ENDDO
    ENDDO
  ENDDO
ELSE
  DO jf=1,spec1%ns2d
    DO jm=1,spec1%NUMP
      im=MYMS(jm)
      js=spec1%NESM0(im)-1
      ilen=spec1%NCPL4M(im)
      DO jn=1,ilen
        in=(jn-1)/4
        zbufs(j3d+jm) = zbufs(j3d+jm) &
            & + spec1%sp2d(js+jn,jf) * spec2%sp2d(js+jn,jf)
      ENDDO
    ENDDO
  ENDDO
ENDIF

! Communicate to get all the Ms
! -----------------------------
CALL MPL_ALLGATHERV(PSENDBUF=zbufs(1:ilens),PRECVBUF=zbufr,&
 & KRECVCOUNTS=ilenr,KCOMM=MPL_ALL_MS_COMM,CDSTRING='DOT_PRODUCT_SPEC:')

! Reorder Ms for reproducibility
! ------------------------------
jj=0
DO ja=1,NPRTRW
  DO jm=1,spec1%numpp(ja)
    im=spec1%ms_proc(jm,ja)
    DO jl=1,spec1%nflevl
      jj=jj+1
      zallms(jl,im)=zbufr(jj)
    ENDDO
  ENDDO
  IF (spec1%ns2d>0) THEN
    jl=spec1%nflevl+1
    DO jm=1,spec1%numpp(ja)
      im=spec1%ms_proc(jm,ja)
      jj=jj+1
      zallms(jl,im)=zbufr(jj)
    ENDDO
  ENDIF
ENDDO

! Total scalar products
! ---------------------
prodsp(:) = _ZERO_
DO jm=1,iiismax  ! Start from M=1
  prodsp(:) = prodsp(:) + zallms(:,jm)
ENDDO

! Apply weight if computing spectral norm for IFS only
IF (lnorm.AND..NOT.LELAM) prodsp(:) = _TWO_ * prodsp(:)

! Weights do not apply to M=0
prodsp(:) = prodsp(:) + zallms(:,0)

DEALLOCATE(zbufs)
DEALLOCATE(zbufr)
DEALLOCATE(zallms)

RETURN
END SUBROUTINE dot_prod_waves

! ------------------------------------------------------------------

END SUBROUTINE dot_product_spec
