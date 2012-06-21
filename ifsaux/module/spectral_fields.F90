MODULE SPECTRAL_FIELDS

!   Author.
!   -------
!     Yannick Tremolet
!
!   Modifications.
!   -------------- 
!     Original    02-03-05  
!     Y.Tremolet  02-07-25 Added operators.
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE SPECTRAL_FIELDS_DATA, ONLY: NPRTRV, NPRTRW, MYSETV, MYSETW, NFLEVL, &
                              & NFLEVG, NALLMS, NPTRMS, NUMLL, NPTRLL, &
                              & NPSURF, MYMS, MYLEVS

IMPLICIT NONE
PRIVATE
PUBLIC SPECTRAL_FIELD, SETUP_SPEC, ALLOCATE_SPEC, DEALLOCATE_SPEC, &
     & ASSIGNMENT(=), OPERATOR(.EQV.), OPERATOR(.NEQV.), DOT_PRODUCT, &
     & SPECTRAL_NORM, INQ_SPEC

TYPE SPECTRAL_FIELD
  REAL_B, POINTER :: SP2D(:,:)
  REAL_B, POINTER :: SP3D(:,:,:)
  INTEGER_M :: NSMAX
  INTEGER_M :: NS2D
  INTEGER_M :: NS3D
  INTEGER_M :: NS2G
  INTEGER_M :: NFLEVL
  INTEGER_M :: NFLEVG
  INTEGER_M :: NSPEC2
  INTEGER_M :: NSPEC2G
  INTEGER_M :: NUMP
  INTEGER_M, POINTER :: NS2L(:)
  INTEGER_M, POINTER :: NASM0(:)
  INTEGER_M, POINTER :: NASM0G(:)
  INTEGER_M, POINTER :: NUMPP(:)
  INTEGER_M, POINTER :: MS_PROC(:,:)  ! same as NALLMS, just easier to use
  INTEGER_M, POINTER :: NUMLL(:)
  INTEGER_M, POINTER :: NPTRLL(:)
  INTEGER_M, POINTER :: NGRIB2(:), NGRIB3(:)
  INTEGER_M :: NSPSIZEL, NSPSIZEG
END TYPE SPECTRAL_FIELD

! ------------------------------------------------------------------

INTERFACE ASSIGNMENT (=)
MODULE PROCEDURE assign_sp_sp, assign_scalar_sp, assign_ar_sp, assign_sp_ar
END INTERFACE

INTERFACE DOT_PRODUCT
MODULE PROCEDURE dot_prod_sp
END INTERFACE

INTERFACE OPERATOR (.EQV.)
MODULE PROCEDURE equiv_spec
END INTERFACE

INTERFACE OPERATOR (.NEQV.)
MODULE PROCEDURE nequiv_spec
END INTERFACE

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE setup_spec(kprtrv,kprtrw,ksetv,ksetw,kflevl,kflevg,knms,kmyms, &
                    & ksmax,kallms,kptrms,knmull,kptrll,kpsurf)

! This is a way to get values from ifs to ifsaux

INTEGER_M, INTENT(IN) :: kprtrv,kprtrw,ksetv,ksetw,kflevl,kflevg,knms, &
                       & kmyms(knms),ksmax, kallms(ksmax+1),kptrms(kprtrw), &
                       & knmull(kprtrv),kptrll(kprtrv),kpsurf(kprtrv)
INTEGER_M :: jl

NPRTRV=kprtrv
NPRTRW=kprtrw
MYSETV=ksetv
MYSETW=ksetw
NFLEVL=kflevl
NFLEVG=kflevg
IF (.NOT.ALLOCATED(MYMS))   ALLOCATE(MYMS(knms))
MYMS(:)=kmyms(:)
IF (.NOT.ALLOCATED(NALLMS)) ALLOCATE(NALLMS(ksmax+1))
NALLMS(:)=kallms(:)
IF (.NOT.ALLOCATED(NPTRMS)) ALLOCATE(NPTRMS(kprtrw))
NPTRMS(:)=kptrms(:)
IF (.NOT.ALLOCATED(NUMLL))  ALLOCATE(NUMLL(kprtrv))
NUMLL(:)=knmull(:)
IF (.NOT.ALLOCATED(NPTRLL)) ALLOCATE(NPTRLL(kprtrv))
NPTRLL(:)=kptrll(:)
IF (.NOT.ALLOCATED(NPSURF)) ALLOCATE(NPSURF(kprtrv))
NPSURF(:)=kpsurf(:)
IF (.NOT.ALLOCATED(MYLEVS)) ALLOCATE(MYLEVS(NFLEVL))
DO jl=1,NFLEVL
  MYLEVS(jl) = NPTRLL(MYSETV)+jl-1
ENDDO

write(*,*)'SETUP_SPEC: SPECTRAL_FIELD type has been setup.'

RETURN
END SUBROUTINE setup_spec

! ------------------------------------------------------------------

SUBROUTINE allocate_spec(spec,ksmax,ks3d,ks2d,kgrib3,kgrib2)

TYPE (SPECTRAL_FIELD), INTENT(OUT) :: spec
INTEGER_M, INTENT(IN) :: ksmax, ks3d, ks2d, kgrib3(ks3d), kgrib2(ks2d)

INTEGER_M :: idum1,idum2(0:ksmax),idum3,idum4, &
           & idum5(NPRTRW+1),idum6(0:ksmax),jp,jm,imaxms

imaxms=ksmax/NPRTRW+1
ALLOCATE(spec%nasm0 (0:ksmax))
ALLOCATE(spec%nasm0g(0:ksmax))
ALLOCATE(spec%numpp(NPRTRW))
ALLOCATE(spec%ms_proc(imaxms,NPRTRW))
ALLOCATE(spec%numll(NPRTRV))
ALLOCATE(spec%nptrll(NPRTRV))
ALLOCATE(spec%ns2l(NPRTRV))

ALLOCATE(spec%ngrib2(ks2d))
ALLOCATE(spec%ngrib3(ks3d))

spec%nsmax=ksmax
spec%ns2g=ks2d
spec%ns2l(:)=ks2d*NPSURF(:)
spec%ns2d=spec%ns2l(MYSETV)
spec%ns3d=ks3d

spec%nflevl=nflevl
spec%nflevg=nflevg
spec%nspec2g=(ksmax+1)*(ksmax+2)
spec%nasm0g(0)=1
DO jm=0,ksmax-1
  spec%nasm0g(jm+1) = spec%nasm0g(jm) + 2*(ksmax-jm+1)
ENDDO

CALL SUWAVEDI(ksmax,ksmax,NPRTRW,MYSETW, &
            & spec%nasm0,idum1,idum2,spec%numpp, &
            & idum3,spec%nspec2,idum4,idum5,idum6)

spec%nump = spec%numpp(MYSETW)
DO jp=1,NPRTRW
  DO jm=1,spec%numpp(jp)
    spec%ms_proc(jm,jp)=NALLMS(NPTRMS(jp)-1+jm)
  ENDDO
ENDDO

spec%numll(:) =NUMLL(:)
spec%nptrll(:)=NPTRLL(:)

spec%ngrib2(:)=kgrib2(1:ks2d)
spec%ngrib3(:)=kgrib3(1:ks3d)

ALLOCATE(spec%sp2d(spec%nspec2,spec%ns2d))
ALLOCATE(spec%sp3d(spec%nflevl,spec%nspec2,spec%ns3d))

spec%nspsizel = (spec%nflevl*spec%ns3d+spec%ns2d)*spec%nspec2
spec%nspsizeg = (spec%nflevg*spec%ns3d+spec%ns2g)*spec%nspec2g

RETURN
END SUBROUTINE allocate_spec

! ------------------------------------------------------------------

SUBROUTINE deallocate_spec(spec)

TYPE (SPECTRAL_FIELD), INTENT(INOUT) :: spec

IF (ASSOCIATED(spec%sp2d   )) DEALLOCATE(spec%sp2d)
IF (ASSOCIATED(spec%sp3d   )) DEALLOCATE(spec%sp3d)
IF (ASSOCIATED(spec%nasm0  )) DEALLOCATE(spec%nasm0)
IF (ASSOCIATED(spec%nasm0g )) DEALLOCATE(spec%nasm0g)
IF (ASSOCIATED(spec%numpp  )) DEALLOCATE(spec%numpp)
IF (ASSOCIATED(spec%ms_proc)) DEALLOCATE(spec%ms_proc)
IF (ASSOCIATED(spec%numll  )) DEALLOCATE(spec%numll)
IF (ASSOCIATED(spec%nptrll )) DEALLOCATE(spec%nptrll)
IF (ASSOCIATED(spec%ns2l   )) DEALLOCATE(spec%ns2l)
IF (ASSOCIATED(spec%ngrib3 )) DEALLOCATE(spec%ngrib3)
IF (ASSOCIATED(spec%ngrib2 )) DEALLOCATE(spec%ngrib2)

RETURN
END SUBROUTINE deallocate_spec

! ------------------------------------------------------------------

SUBROUTINE assign_scalar_sp(spec,scalar)
TYPE (SPECTRAL_FIELD), INTENT(OUT) :: spec
REAL_B, INTENT(IN) :: scalar

spec%sp2d(:,:)  =scalar
spec%sp3d(:,:,:)=scalar

RETURN
END SUBROUTINE assign_scalar_sp

! ------------------------------------------------------------------

SUBROUTINE assign_sp_sp(spec1,spec2)
TYPE (SPECTRAL_FIELD), INTENT(OUT) :: spec1
TYPE (SPECTRAL_FIELD), INTENT(IN)  :: spec2
INTEGER_M :: jf,jm,im,len,js1,js2

IF (spec1.NEQV.spec2) CALL ABOR1('Incompatible spectral fields')

IF (spec1%nsmax<spec2%nsmax) THEN      ! Truncate
  DO jf=1,spec1%ns2d
    DO jm=1,spec1%NUMP
      im=MYMS(jm)   
      len=2*(spec1%NSMAX-im+1)-1
      js1=spec1%NASM0(im)
      js2=spec2%NASM0(im)
      spec1%sp2d(js1:js1+len,jf) = spec2%sp2d(js2:js2+len,jf)
    ENDDO
  ENDDO
  DO jf=1,spec1%ns3d
    DO jm=1,spec1%NUMP
      im=MYMS(jm)   
      len=2*(spec1%NSMAX-im+1)-1
      js1=spec1%NASM0(im)
      js2=spec2%NASM0(im)
      spec1%sp3d(:,js1:js1+len,jf) = spec2%sp3d(:,js2:js2+len,jf)
    ENDDO
  ENDDO 
ELSEIF (spec1%nsmax>spec2%nsmax) THEN  ! Pad with zeros
  spec1%sp2d(:,:) = _ZERO_
  DO jf=1,spec2%ns2d
    DO jm=1,spec2%NUMP
      im=MYMS(jm)   
      len=2*(spec2%NSMAX-im+1)-1
      js1=spec1%NASM0(im)
      js2=spec2%NASM0(im)
      spec1%sp2d(js1:js1+len,jf) = spec2%sp2d(js2:js2+len,jf)
    ENDDO
  ENDDO
  spec1%sp3d(:,:,:) = _ZERO_
  DO jf=1,spec2%ns3d
    DO jm=1,spec2%NUMP
      im=MYMS(jm)   
      len=2*(spec2%NSMAX-im+1)-1
      js1=spec1%NASM0(im)
      js2=spec2%NASM0(im)
      spec1%sp3d(:,js1:js1+len,jf) = spec2%sp3d(:,js2:js2+len,jf)
    ENDDO
  ENDDO 
ELSE                                   ! Copy
  spec1%sp2d(:,:)  =spec2%sp2d(:,:)
  spec1%sp3d(:,:,:)=spec2%sp3d(:,:,:)
ENDIF

RETURN
END SUBROUTINE assign_sp_sp

! ------------------------------------------------------------------

SUBROUTINE assign_ar_sp(spec,pflat)
TYPE (SPECTRAL_FIELD), INTENT(INOUT) :: spec
REAL_B, INTENT(IN) :: pflat(:)
INTEGER_M :: i2d,i3d,ishape2d(2),ishape3d(3)
INTEGER_M :: ii,im,ioff,il,jsg,jf,jm,js,jn,jir,jl,len

IF (SIZE(pflat)==spec%nspsizel) THEN             ! local array

  i2d=spec%ns2d*spec%nspec2
  i3d=spec%nflevl*spec%ns3d*spec%nspec2
  ishape2d(1)=spec%nspec2
  ishape2d(2)=spec%ns2d
  ishape3d(1)=spec%nflevl
  ishape3d(2)=spec%nspec2
  ishape3d(3)=spec%ns3d
  spec%sp2d(:,:)  =RESHAPE(pflat(    1:    i2d),ishape2d)
  spec%sp3d(:,:,:)=RESHAPE(pflat(i2d+1:i2d+i3d),ishape3d)

ELSEIF (SIZE(pflat)==spec%nspsizeg) THEN         ! global array

  ioff=0
  DO jf=1,spec%ns2d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      jsg=spec%NASM0G(im)-1
      js =spec%NASM0 (im)-1
      len=2*(spec%nsmax-im+1)
      spec%sp2d(js+1:js+len,jf)=pflat(ioff+jsg+1:ioff+jsg+len)
    ENDDO
    ioff=ioff+spec%nspec2g
  ENDDO
  ioff=spec%ns2g*spec%nspec2g
  DO jf=1,spec%ns3d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      DO jn=im,spec%nsmax
        DO jir=0,1
          jsg=spec%NASM0G(im)+(jn-im)*2+jir
          js =spec%NASM0 (im)+(jn-im)*2+jir
          ii=ioff+(jsg-1)*spec%nflevg
          DO jl=1,spec%nflevl
            il=MYLEVS(jl)
            spec%sp3d(jl,js,jf)=pflat(ii+il)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    ioff=ioff+spec%nspec2g*spec%nflevg
  ENDDO

ELSE
  CALL ABOR1('assign_ar_sp: cannot assign array to spectral field')
ENDIF

RETURN
END SUBROUTINE assign_ar_sp

! ------------------------------------------------------------------

SUBROUTINE assign_sp_ar(pflat,spec)
REAL_B, INTENT(OUT) :: pflat(:)
TYPE (SPECTRAL_FIELD), INTENT(IN) :: spec
INTEGER_M :: i2d,i3d,ishape2d(1),ishape3d(1)

IF (SIZE(pflat)==spec%nspsizel) THEN         ! local array

  i2d=spec%ns2d*spec%nspec2
  i3d=spec%nflevl*spec%ns3d*spec%nspec2
  ishape2d(1)=i2d
  ishape3d(1)=i3d
  pflat(    1:    i2d)=RESHAPE(spec%sp2d(:,:)  ,ishape2d)
  pflat(i2d+1:i2d+i3d)=RESHAPE(spec%sp3d(:,:,:),ishape3d)

ELSEIF (SIZE(pflat)==spec%nspsizeg) THEN     ! global array
  CALL ABOR1('Cannot assign spectral field to global array. '// &
           & 'Please use ALLGATHER_SPEC')
ELSE
  CALL ABOR1('Vector wrong length')
ENDIF

RETURN
END SUBROUTINE assign_sp_ar

! ------------------------------------------------------------------

LOGICAL FUNCTION equiv_spec(spec1,spec2)
TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec1
TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec2
LOGICAL :: ll
INTEGER_M :: jf

ll = .true.
ll = ll .AND. (spec1%ns2g ==spec2%ns2g )
ll = ll .AND. (spec1%ns3d ==spec2%ns3d )
IF (ll) THEN
  DO jf=1,spec1%ns2g
    ll = ll .AND. (spec1%ngrib2(jf)==spec2%ngrib2(jf))
  ENDDO
  DO jf=1,spec1%ns3d
    ll = ll .AND. (spec1%ngrib3(jf)==spec2%ngrib3(jf))
  ENDDO
ENDIF

equiv_spec=ll

END FUNCTION equiv_spec

! ------------------------------------------------------------------

LOGICAL FUNCTION nequiv_spec(spec1,spec2)
TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec1
TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec2

nequiv_spec = .NOT. equiv_spec(spec1,spec2)

END FUNCTION nequiv_spec

! ------------------------------------------------------------------

SUBROUTINE inq_spec(spec,ksmax,ks3d,ks2d)

! Sets all indices as allocate_spec without allocating
! space for data.

TYPE (SPECTRAL_FIELD), INTENT(OUT) :: spec
INTEGER_M, INTENT(IN) :: ksmax, ks3d, ks2d

INTEGER_M :: idum1,idum2(0:ksmax),idum3,idum4, &
           & idum5(NPRTRW+1),idum6(0:ksmax),jp,jm,imaxms

imaxms=ksmax/NPRTRW+1
ALLOCATE(spec%nasm0 (0:ksmax))
ALLOCATE(spec%nasm0g(0:ksmax))
ALLOCATE(spec%numpp(NPRTRW))
ALLOCATE(spec%ms_proc(imaxms,NPRTRW))
ALLOCATE(spec%numll(NPRTRV))
ALLOCATE(spec%nptrll(NPRTRV))
ALLOCATE(spec%ns2l(NPRTRV))

spec%nsmax=ksmax
spec%ns2g=ks2d
spec%ns2l(:)=ks2d*NPSURF(:)
spec%ns2d=spec%ns2l(MYSETV)
spec%ns3d=ks3d

spec%nflevl=nflevl
spec%nflevg=nflevg
spec%nspec2g=(ksmax+1)*(ksmax+2)
spec%nasm0g(0)=1
DO jm=0,ksmax-1
  spec%nasm0g(jm+1) = spec%nasm0g(jm) + 2*(ksmax-jm+1)
ENDDO

CALL SUWAVEDI(ksmax,ksmax,NPRTRW,MYSETW, &
            & spec%nasm0,idum1,idum2,spec%numpp, &
            & idum3,spec%nspec2,idum4,idum5,idum6)

spec%nump = spec%numpp(MYSETW)
DO jp=1,NPRTRW
  DO jm=1,spec%numpp(jp)
    spec%ms_proc(jm,jp)=NALLMS(NPTRMS(jp)-1+jm)
  ENDDO
ENDDO

spec%numll(:) =NUMLL(:)
spec%nptrll(:)=NPTRLL(:)

spec%nspsizel = (spec%nflevl*spec%ns3d+spec%ns2d)*spec%nspec2
spec%nspsizeg = (spec%nflevg*spec%ns3d+spec%ns2g)*spec%nspec2g

ALLOCATE(spec%ngrib2(1))
ALLOCATE(spec%ngrib3(1))
ALLOCATE(spec%sp2d(1,1))
ALLOCATE(spec%sp3d(1,1,1))

RETURN
END SUBROUTINE inq_spec

! ------------------------------------------------------------------

REAL_B FUNCTION dot_prod_sp(spec1,spec2)
TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec1
TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec2
REAL_B :: zz

CALL dot_product_spec(spec1,spec2,zz,.false.)
dot_prod_sp = zz

END FUNCTION dot_prod_sp

! ------------------------------------------------------------------

REAL_B FUNCTION spectral_norm(spec,ldsqr)
TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec
LOGICAL, OPTIONAL, INTENT(IN) :: ldsqr
REAL_B :: zz
LOGICAL :: llsqrt=.true.

IF (PRESENT(ldsqr)) llsqrt=.NOT.ldsqr

CALL dot_product_spec(spec,spec,zz,.true.)
IF (llsqrt) zz=SQRT(zz)
spectral_norm = zz

END FUNCTION spectral_norm

! ------------------------------------------------------------------

END MODULE SPECTRAL_FIELDS
