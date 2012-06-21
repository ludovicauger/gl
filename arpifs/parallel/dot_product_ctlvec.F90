SUBROUTINE dot_product_ctlvec(YD_CV1,YD_CV2,prod1,prod2,prod3,prod4,prod5,ldnorm)

!   Purpose.
!   --------
!     Scalar product for distributed control variable

! DO NOT CALL THIS SUBROUTINE DIRECTLY. USE INTERFACE PROVIDED
! IN MODULE CONTROL_VECTORS INSTEAD.

!   Author.
!   -------
!     Yannick Tremolet

!   Modifications.
!   --------------
!     Original   02-03-19
!     C.Fischer  03-03-05 Aladin spectral treatment added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMVAR, ONLY: LTOVSREP
USE YOMCT0, ONLY: NPRTRV, NPRTRW, LELAM
USE YOMMP , ONLY: MYSETV
USE YOMLAP, ONLY: MYMS
USE YOMCVA, ONLY: NVATOVV
USE YOMDIM, ONLY: NFLEVL
USE YOMDIMO, ONLY: NOBTOVG, NOBTOV, NOBTOVBP
USE YOMTVRAD, ONLY: NVATOVOFF
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM
USE SPECTRAL_FIELDS
USE MPL_MODULE

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_CV1 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_CV2 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PROD1 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PROD2 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PROD3 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PROD4 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PROD5 
LOGICAL           ,INTENT(IN)    :: LDNORM 
TYPE(SPECTRAL_FIELD) :: YL_ZSPIC, YL_ZSPME
INTEGER(KIND=JPIM) :: iflds,ioff,ilic,ilme,iltv,ilens,ja,jb,jp,ilevl,ilevg,itvw,ileng,ii
INTEGER(KIND=JPIM) :: ilenr(NPRTRW),idisp(NPRTRW),inumlev(NPRTRV),jdisp(NPRTRV)
REAL(KIND=JPRB), ALLOCATABLE :: zprodms(:), zallms(:), zloclevs(:), zalllevs(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

IF (LHOOK) CALL DR_HOOK('DOT_PRODUCT_CTLVEC',0,ZHOOK_HANDLE)
CALL GSTATS(255,0)
CALL GSTATS(1923,0)

CALL inq_spec(YL_ZSPIC,YD_CV1%nsmax,YD_CV1%nmsmax,YD_CV1%ns3d,YD_CV1%ns2d,YD_CV1%ns1d)
iflds=YL_ZSPIC%nflevl
IF (YL_ZSPIC%ns2d>0) iflds=iflds+1
ilic=iflds*YL_ZSPIC%NUMP
ilens=ilic
ilenr(:)=iflds*YL_ZSPIC%numpp(:)
ilevl=iflds
ilevg=YL_ZSPIC%nflevg
IF (YD_CV1%ns2d>0) ilevg=ilevg+1
inumlev(:)=YL_ZSPIC%numll(:)
WHERE (YL_ZSPIC%ns2l(:)>0) inumlev(:)=inumlev(:)+1

IF (YD_CV1%lmoderr) THEN
  CALL inq_spec(YL_ZSPME,YD_CV1%nserr,YD_CV1%nserr,YD_CV1%ns3d,YD_CV1%ns2d,YD_CV1%ns1d)
  ilme=iflds*YL_ZSPME%NUMP
  ilens=ilens+ilme
  ilenr(:)=ilenr(:)+iflds*YL_ZSPME%numpp(:)
  ilevl=ilevl+iflds
  ilevg=ilevg+YL_ZSPME%nflevg
  IF (YD_CV1%ns2d>0) ilevg=ilevg+1
  inumlev(:)=inumlev(:)+YL_ZSPME%numll(:)
  WHERE (YL_ZSPME%ns2l(:)>0) inumlev(:)=inumlev(:)+1
ENDIF

IF (YD_CV1%ltovscv) THEN
  IF (LTOVSREP) THEN
    iltv=NOBTOV
    itvw=0
    DO ja=1,NPRTRW
      CALL SET2PE(jp,0,0,ja,MYSETV)
      ilenr(ja)=ilenr(ja)+NOBTOVBP(jp)
      itvw=itvw+NOBTOVBP(jp)
    ENDDO
    DO jb=1,NPRTRV
      DO ja=1,NPRTRW
        CALL SET2PE(jp,0,0,ja,jb)
        inumlev(jb)=inumlev(jb)+NOBTOVBP(jp)
      ENDDO
    ENDDO
    ilevl=ilevl+itvw
    ilevg=ilevg+NOBTOVG
  ELSE
    iltv=1
    itvw=1
    ilenr(:)=ilenr(:)+1
    ilevl=ilevl+1
    ilevg=ilevg+NPRTRV
    inumlev(:)=inumlev(:)+1
  ENDIF
  ilens=ilens+iltv
ENDIF

!cf this is needed to save place for the U**2+V**2(jlev) from pack_loc_lam
! (computed - hopefully - the same way on every processor)
IF (YD_CV1%lam1d) THEN
  ilevl=ilevl+YL_ZSPIC%nflevl
  ilevg=ilevg+YL_ZSPIC%nflevg
  inumlev(:)=inumlev(:)+YL_ZSPIC%numll(:)
ENDIF
ALLOCATE(zprodms(ilens))

CALL GSTATS(1923,1)

CALL pack_loc_ms(YL_ZSPIC,YD_CV1%initcv(:),YD_CV2%initcv(:),zprodms(1:ilic))
ioff=ilic

IF (YD_CV1%lmoderr) THEN
  CALL pack_loc_ms(YL_ZSPME,YD_CV1%moderr(:),YD_CV2%moderr(:),zprodms(ioff+1:ioff+ilme))
  ioff=ioff+ilme
ENDIF

IF (YD_CV1%ltovscv) THEN
  CALL pack_loc_tovs(YD_CV1%tovscv(:),YD_CV2%tovscv(:),zprodms(ioff+1:ioff+iltv))
ENDIF

! Get all the Ms
! --------------
CALL GSTATS(1923,0)
ileng=SUM(ilenr(:))
ALLOCATE(zallms(ileng))
CALL GSTATS(1923,1)

CALL GSTATS(656,0)
CALL MPL_ALLGATHERV(PSENDBUF=zprodms(1:ilens),PRECVBUF=zallms,&
 & KRECVCOUNTS=ilenr,KCOMM=MPL_ALL_MS_COMM,CDSTRING='DOT_PRODUCT_CTLVEC:')  
CALL GSTATS(656,1)

CALL GSTATS(1923,0)
IF (ALLOCATED(zprodms)) DEALLOCATE(zprodms)
idisp(1)=0
DO ja=2,NPRTRW
  idisp(ja)=idisp(ja-1)+ilenr(ja-1)
ENDDO
ALLOCATE(zloclevs(ilevl))
CALL GSTATS(1923,1)

CALL pack_all_ms(YL_ZSPIC,zallms,zloclevs(1:iflds),idisp,ldnorm)
ioff=iflds
IF (YD_CV1%lmoderr) THEN
  CALL pack_all_ms(YL_ZSPME,zallms,zloclevs(ioff+1:ioff+iflds),idisp,ldnorm)
  ioff=ioff+iflds
ENDIF
IF (YD_CV1%ltovscv) THEN
  CALL pack_more_tovs(zallms,zloclevs(ioff+1:ioff+itvw),idisp)
  ioff=ioff+itvw
ENDIF
IF (ALLOCATED(zallms)) DEALLOCATE(zallms)
IF (YD_CV1%lam1d) THEN
! Nothing until now because this stuff is already on all procs
  CALL pack_loc_lam(YL_ZSPIC,YD_CV1%lamcv(:),YD_CV2%lamcv(:), &
   & zloclevs(ioff+1:ioff+YL_ZSPIC%nflevl))  
ENDIF

! Gather values for all levels
! ----------------------------
CALL GSTATS(1923,0)
ALLOCATE(zalllevs(ilevg))
CALL GSTATS(1923,1)

CALL GSTATS(656,0)
CALL MPL_ALLGATHERV(PSENDBUF=zloclevs(1:ilevl),PRECVBUF=zalllevs, &
 & KRECVCOUNTS=inumlev,KCOMM=MPL_ALL_LEVS_COMM,CDSTRING='DOT_PRODUCT_CTLVEC:')  
CALL GSTATS(656,1)

CALL GSTATS(1923,0)
IF (ALLOCATED(zloclevs)) DEALLOCATE(zloclevs)
jdisp(1)=0
DO jb=2,NPRTRV
  jdisp(jb)=jdisp(jb-1)+inumlev(jb-1)
ENDDO

CALL sum_all_levs(YL_ZSPIC,zalllevs,jdisp,prod1)

IF (YD_CV1%lmoderr) THEN
  CALL sum_all_levs(YL_ZSPME,zalllevs,jdisp,prod2)
ELSE
  prod2=0.0_JPRB
ENDIF

IF (YD_CV1%ltovscv) THEN
  CALL sum_all_tovs(zalllevs,jdisp,prod3)
ELSE
  prod3=0.0_JPRB
ENDIF

IF (YD_CV1%lam1d) THEN
  YL_ZSPIC%ns2g=0
  YL_ZSPIC%ns2d=0
  YL_ZSPIC%ns2l(:)=0
  CALL sum_all_levs(YL_ZSPIC,zalllevs,jdisp,prod4)
ELSE
  prod4=0.0_JPRB
ENDIF

IF (YD_CV1%npara>0) THEN
  prod5=0.0_JPRB
  DO ii=1,YD_CV1%npara
    prod5=prod5+YD_CV1%params(ii)*YD_CV2%params(ii)
  ENDDO
ELSE
  prod5=0.0_JPRB
ENDIF

CALL deallocate_spec(YL_ZSPIC)
IF (YD_CV1%lmoderr) CALL deallocate_spec(YL_ZSPME)
IF (ALLOCATED(zalllevs)) DEALLOCATE(zalllevs)
CALL GSTATS(1923,1)

CALL GSTATS(255,1)

IF (LHOOK) CALL DR_HOOK('DOT_PRODUCT_CTLVEC',1,ZHOOK_HANDLE)

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE pack_loc_ms(spec,psp1,psp2,prodms)

TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec
REAL(KIND=JPRB), INTENT(IN) :: psp1(:), psp2(:)
REAL(KIND=JPRB), INTENT(OUT) :: prodms(:)

INTEGER(KIND=JPIM) :: jf, jm, jl, js, js1, iflds, im, ilen, jmoff, jfoff, jsoff, j2d,j3d
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PACK_LOC_MS',0,ZHOOK_HANDLE)
iflds=spec%nflevl
IF (spec%ns2d>0) iflds=iflds+1

IF (SIZE(prodms)/=iflds*spec%NUMP) CALL ABOR1('prodms wrong size')
IF (SIZE(psp1)/=spec%nspsizel) CALL ABOR1('psp1 wrong size')
IF (SIZE(psp2)/=spec%nspsizel) CALL ABOR1('psp2 wrong size')

prodms(:)=0.0_JPRB

! Partial products for local Ms in send buffer
! --------------------------------------------
! For OpenMP, parallelisation on jf loop will NOT give
! reproducible results, parallelisation on jm will. YT
j2d=spec%ns2d*spec%nspec2

CALL GSTATS(1054,0)
IF (.NOT.LELAM) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC)&
!$OMP&PRIVATE(JM,JF,JFOFF,JMOFF,IM,JS1,ILEN,JS,JSOFF,JL)
  DO jm=1,spec%NUMP
    DO jf=1,spec%ns3d
      jfoff=j2d+(jf-1)*spec%nspec2*spec%nflevl
      jmoff=(jm-1)*spec%nflevl
      im=MYMS(jm)
      js1=spec%NASM0(im)-1
      ilen=2*(spec%NSMAX-im+1)
      DO js=js1+1,js1+ilen
        jsoff=jfoff+(js-1)*spec%nflevl
        DO jl=1,spec%nflevl
          prodms(jmoff+jl) = prodms(jmoff+jl) + psp1(jsoff+jl)*psp2(jsoff+jl)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC)&
!$OMP&PRIVATE(JM,JF,JFOFF,JMOFF,IM,JS1,ILEN,JS,JSOFF,JL)
  DO jm=1,spec%NUMP
    DO jf=1,spec%ns3d
      jfoff=j2d+(jf-1)*spec%nspec2*spec%nflevl
      jmoff=(jm-1)*spec%nflevl
      im=MYMS(jm)
      js1=spec%NESM0(im)-1
      ilen=spec%NCPL4M(im)
      DO js=js1+1,js1+ilen
        jsoff=jfoff+(js-1)*spec%nflevl
        DO jl=1,spec%nflevl
          prodms(jmoff+jl) = prodms(jmoff+jl) + psp1(jsoff+jl)*psp2(jsoff+jl)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

j3d=0
jmoff=spec%nflevl*spec%NUMP
IF (.NOT.LELAM) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JM,JF,JFOFF,IM,ILEN,JS,JSOFF)
  DO jm=1,spec%NUMP
    DO jf=1,spec%ns2d
      jfoff=j3d+(jf-1)*spec%nspec2
      im=MYMS(jm)
      jsoff=jfoff+spec%NASM0(im)-1
      ilen=2*(spec%NSMAX-im+1)
      DO js=1,ilen
        prodms(jmoff+jm) = prodms(jmoff+jm) + psp1(jsoff+js) * psp2(jsoff+js)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JM,JF,JFOFF,IM,ILEN,JS,JSOFF)
  DO jm=1,spec%NUMP
    DO jf=1,spec%ns2d
      jfoff=j3d+(jf-1)*spec%nspec2
      im=MYMS(jm)
      jsoff=jfoff+spec%NESM0(im)-1
      ilen=spec%NCPL4M(im)
      DO js=1,ilen
        prodms(jmoff+jm) = prodms(jmoff+jm) + psp1(jsoff+js) * psp2(jsoff+js)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF
CALL GSTATS(1054,1)
IF (LHOOK) CALL DR_HOOK('PACK_LOC_MS',1,ZHOOK_HANDLE)

END SUBROUTINE pack_loc_ms

! ------------------------------------------------------------------

SUBROUTINE pack_all_ms(spec,pallms,prodsp,kdisp,ldnorm)

TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec
REAL(KIND=JPRB), INTENT(IN) :: pallms(:)
REAL(KIND=JPRB), INTENT(OUT) :: prodsp(:)
INTEGER(KIND=JPIM), INTENT(INOUT) :: kdisp(NPRTRW)
LOGICAL, INTENT(IN) :: ldnorm

INTEGER(KIND=JPIM) :: jm, jl, ja, iflds, im, jj, iiismax
REAL(KIND=JPRB), ALLOCATABLE :: zallms(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PACK_ALL_MS',0,ZHOOK_HANDLE)
iflds=spec%nflevl
IF (spec%ns2d>0) iflds=iflds+1
IF (SIZE(prodsp)/=iflds) CALL ABOR1('prodsp wrong size')

IF (LELAM) THEN
  iiismax=spec%nmsmax
ELSE
  iiismax=spec%nsmax
ENDIF

ALLOCATE(zallms(iflds,0:iiismax))

! Reorder Ms for reproducibility
! ------------------------------
DO ja=1,NPRTRW
  jj=kdisp(ja)
  DO jm=1,spec%numpp(ja)
    im=spec%ms_proc(jm,ja)
    DO jl=1,spec%nflevl
      jj=jj+1
      zallms(jl,im)=pallms(jj)
    ENDDO
  ENDDO
  IF (spec%ns2d>0) THEN
    DO jm=1,spec%numpp(ja)
      im=spec%ms_proc(jm,ja)
      jj=jj+1
      zallms(iflds,im)=pallms(jj)
    ENDDO
  ENDIF
  kdisp(ja)=jj
ENDDO

! Total scalar products
! ---------------------
prodsp(:) = 0.0_JPRB
DO jm=1,iiismax
  prodsp(:) = prodsp(:) + zallms(:,jm)
ENDDO
IF (LDNORM.AND..NOT.LELAM) prodsp(:) = 2.0_JPRB * prodsp(:)
prodsp(:) = prodsp(:) + zallms(:,0)

IF (ALLOCATED(zallms)) DEALLOCATE(zallms)
IF (LHOOK) CALL DR_HOOK('PACK_ALL_MS',1,ZHOOK_HANDLE)

END SUBROUTINE pack_all_ms

! ------------------------------------------------------------------

SUBROUTINE sum_all_levs(spec,prodlevs,kdisp,prod)

TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec
REAL(KIND=JPRB), INTENT(IN) :: prodlevs(:)
INTEGER(KIND=JPIM), INTENT(INOUT) :: kdisp(NPRTRV)
REAL(KIND=JPRB), INTENT(OUT) :: prod

INTEGER(KIND=JPIM) :: ii,jb,jl,il
REAL(KIND=JPRB), ALLOCATABLE :: zprod3(:)
REAL(KIND=JPRB) :: zprod2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUM_ALL_LEVS',0,ZHOOK_HANDLE)
ALLOCATE(zprod3(spec%nflevg))

! Reorder levels for reproducibility
! ----------------------------------
DO jb=1,NPRTRV
  ii=kdisp(jb)
  DO jl=1,spec%numll(jb)
    il=spec%nptrll(jb)+jl-1
    ii=ii+1
    zprod3(il)=prodlevs(ii)
  ENDDO
  IF (spec%ns2l(jb)>0) THEN
    ii=ii+1
    zprod2=prodlevs(ii)
  ENDIF
  kdisp(jb)=ii
ENDDO

! Sum all levels for 3D fields
! ----------------------------
prod=0.0_JPRB
DO jl=1,spec%nflevg
  prod=prod+zprod3(jl)
ENDDO
IF (spec%ns2g>0) THEN
  prod=prod+zprod2
ENDIF

IF (ALLOCATED(zprod3)) DEALLOCATE(zprod3)
IF (LHOOK) CALL DR_HOOK('SUM_ALL_LEVS',1,ZHOOK_HANDLE)

END SUBROUTINE sum_all_levs

! ------------------------------------------------------------------

SUBROUTINE pack_loc_tovs(P_TOVSCV1,P_TOVSCV2,prods)

REAL(KIND=JPRB), INTENT(IN) :: P_TOVSCV1(NOBTOV*NVATOVV), P_TOVSCV2(NOBTOV*NVATOVV)
REAL(KIND=JPRB), INTENT(OUT) :: prods(:)
INTEGER(KIND=JPIM) :: ii,jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('PACK_LOC_TOVS',0,ZHOOK_HANDLE)
CALL GSTATS(1942,0)
prods(:)=0.0_JPRB
IF (LTOVSREP) THEN
  IF (SIZE(prods)/=NOBTOV) CALL ABOR1('prods wrong size NOBTOV')
  DO ii=1,NVATOVV
    jj=(ii-1)*NOBTOV
    prods(:) = prods(:) + P_TOVSCV1(jj+1:jj+NOBTOV) * P_TOVSCV2(jj+1:jj+NOBTOV)
  ENDDO
ELSE
  IF (SIZE(prods)/=1) CALL ABOR1('prods wrong size 1')
  DO ii=1,NVATOVV*NOBTOV
    prods(1) = prods(1) + P_TOVSCV1(ii)*P_TOVSCV2(ii)
  ENDDO
ENDIF
CALL GSTATS(1942,1)
IF (LHOOK) CALL DR_HOOK('PACK_LOC_TOVS',1,ZHOOK_HANDLE)

END SUBROUTINE pack_loc_tovs

! ------------------------------------------------------------------

SUBROUTINE pack_more_tovs(precvd,pallw,kdisp)

REAL(KIND=JPRB), INTENT(IN) :: precvd(:)
REAL(KIND=JPRB), INTENT(OUT) :: pallw(:)
INTEGER(KIND=JPIM) :: kdisp(NPRTRW)

INTEGER(KIND=JPIM) :: ii,jj,ja,jp
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('PACK_MORE_TOVS',0,ZHOOK_HANDLE)
pallw(:)=0.0_JPRB
IF (LTOVSREP) THEN
  ii=0
  DO ja=1,NPRTRW
    CALL SET2PE(jp,0,0,ja,MYSETV)
    DO jj=1,NOBTOVBP(jp)
      ii=ii+1
      pallw(ii)=precvd(kdisp(ja)+jj)
    ENDDO
    kdisp(ja)=kdisp(ja)+NOBTOVBP(jp)
  ENDDO
ELSE
  IF (SIZE(pallw)/=1) CALL ABOR1('pallw wrong size')
  DO ja=1,NPRTRW
    kdisp(ja)=kdisp(ja)+1
    pallw(1)=pallw(1)+precvd(kdisp(ja))
  ENDDO
ENDIF
IF (LHOOK) CALL DR_HOOK('PACK_MORE_TOVS',1,ZHOOK_HANDLE)

END SUBROUTINE pack_more_tovs

! ------------------------------------------------------------------

SUBROUTINE sum_all_tovs(precvd,kdisp,prod)

REAL(KIND=JPRB), INTENT(IN) :: precvd(:)
REAL(KIND=JPRB), INTENT(OUT) :: prod
INTEGER(KIND=JPIM) :: kdisp(NPRTRV)

REAL(KIND=JPRB), ALLOCATABLE :: zalltovs(:)
INTEGER(KIND=JPIM) :: jj,ja,jb,jp
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('SUM_ALL_TOVS',0,ZHOOK_HANDLE)
prod=0.0_JPRB
IF (LTOVSREP) THEN
  ALLOCATE(zalltovs(NOBTOVG))
  DO jb=1,NPRTRV
    DO ja=1,NPRTRW
      CALL SET2PE(jp,0,0,ja,jb)
      DO jj=1,NOBTOVBP(jp)
        zalltovs(NVATOVOFF(jp)+jj)=precvd(kdisp(jb)+jj)
      ENDDO
      kdisp(jb)=kdisp(jb)+NOBTOVBP(jp)
    ENDDO
  ENDDO
  DO jj=1,NOBTOVG
    prod = prod + zalltovs(jj)
  ENDDO
  IF (ALLOCATED(zalltovs)) DEALLOCATE(zalltovs)
ELSE
  DO jb=1,NPRTRV
    kdisp(jb)=kdisp(jb)+1
    prod=prod+precvd(kdisp(jb))
  ENDDO
ENDIF
IF (LHOOK) CALL DR_HOOK('SUM_ALL_TOVS',1,ZHOOK_HANDLE)

END SUBROUTINE sum_all_tovs

! ------------------------------------------------------------------

SUBROUTINE pack_loc_lam(YD_SPEC,psp1d1,psp1d2,prods)

TYPE(SPECTRAL_FIELD), INTENT(IN) :: YD_SPEC
REAL(KIND=JPRB), INTENT(IN) :: psp1d1(:), psp1d2(:)
REAL(KIND=JPRB), INTENT(OUT) :: prods(:)
INTEGER(KIND=JPIM) :: ii, jf, jl
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! 1st loop: U*U / 2nd loop: V*V for every vertical level

IF (LHOOK) CALL DR_HOOK('PACK_LOC_LAM',0,ZHOOK_HANDLE)
prods(:)=0.0_JPRB
ii=1

DO jf=1,YD_SPEC%ns1d
  DO jl=1,YD_SPEC%nflevl
    prods(jl)=prods(jl) + psp1d1(ii)*psp1d2(ii)
    ii=ii+1
  ENDDO
ENDDO
IF (LHOOK) CALL DR_HOOK('PACK_LOC_LAM',1,ZHOOK_HANDLE)

END SUBROUTINE pack_loc_lam

! ------------------------------------------------------------------

END SUBROUTINE dot_product_ctlvec
