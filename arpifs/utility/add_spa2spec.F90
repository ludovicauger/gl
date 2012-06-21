SUBROUTINE add_spa2spec(ks3d,ks2d,ks1d,PSP3D,PSP2D,PSP1D,spec)

!     Purpose.
!     --------
!       Add SPA3/SPA2-like arrays to SPECTRAL_FIELD type.
!       The summ is performed only for common elements if resolution
!       is different.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 30-01-03
!     C.Fischer   03-03-31 Aladin spectral treatment added.
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0, ONLY: LELAM
USE YOMDIM, ONLY: NSMAX, NUMP, NFLEVL, NSPEC2, NMSMAX
USE YOMLAP, ONLY: NASM0, MYMS
USE YEMLAP, ONLY: NESM0, NCPL4M
USE YOMMP , ONLY: NBSETSP, MYSETV
USE SPECTRAL_FIELDS

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: ks3d,ks2d,ks1d
REAL_B,INTENT(IN):: PSP3D(NFLEVL,NSPEC2,ks3d),PSP2D(NSPEC2,ks2d)
REAL_B,INTENT(IN):: PSP1D(NFLEVL,ks1d)
TYPE (SPECTRAL_FIELD), INTENT(INOUT) :: spec

INTEGER_M :: jf,jm,im,len,js1,js2

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (ks3d /= spec%ns3d) CALL ABOR1('Wrong number of 3D fields')
IF (ks2d <  spec%ns2g) CALL ABOR1('Wrong number of 2D fields')
IF ((ks1d /= spec%ns1d).AND.LELAM) CALL ABOR1('Wrong number of 1D fields')

IF ((spec%nsmax<NSMAX).AND.(.NOT.LELAM)) THEN      ! Truncate in IFS
  DO jf=1,spec%ns3d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=2*(spec%NSMAX-im+1)-1
      js1=spec%NASM0(im)
      js2=NASM0(im)
      spec%sp3d(:,js1:js1+len,jf) = spec%sp3d(:,js1:js1+len,jf) &
                                & + PSP3D(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  DO jf=1,spec%ns2d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=2*(spec%NSMAX-im+1)-1
      js1=spec%NASM0(im)
      js2=NASM0(im)
      spec%sp2d(js1:js1+len,jf) = spec%sp2d(js1:js1+len,jf) &
                              & + PSP2D(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSEIF ((spec%nsmax>NSMAX).AND.(.NOT.LELAM)) THEN  ! Pad with zeros in IFS
  DO jf=1,spec%ns3d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=2*(NSMAX-im+1)-1
      js1=spec%NASM0(im)
      js2=NASM0(im)
      spec%sp3d(:,js1:js1+len,jf) = spec%sp3d(:,js1:js1+len,jf) &
                                & + PSP3D(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  DO jf=1,spec%ns2d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=2*(NSMAX-im+1)-1
      js1=spec%NASM0(im)
      js2=NASM0(im)
      spec%sp2d(js1:js1+len,jf) = spec%sp2d(js1:js1+len,jf) &
                              & + PSP2D(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSEIF ((((spec%nsmax<NSMAX).AND.(spec%nmsmax<=NMSMAX)).OR. &
 &((spec%nsmax<=NSMAX).AND.(spec%nmsmax<NMSMAX))) &
 &.AND.(LELAM)) THEN      ! Truncate in Aladin
  DO jf=1,spec%ns3d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=spec%ncpl4m(im)-1
      js1=spec%NESM0(im)
      js2=NESM0(im)
      spec%sp3d(:,js1:js1+len,jf) = spec%sp3d(:,js1:js1+len,jf) &
                                & + PSP3D(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  DO jf=1,spec%ns2d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=spec%ncpl4m(im)-1
      js1=spec%NESM0(im)
      js2=NESM0(im)
      spec%sp2d(js1:js1+len,jf) = spec%sp2d(js1:js1+len,jf) &
                              & + PSP2D(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSEIF ((((spec%nsmax>NSMAX).AND.(spec%nmsmax>=NMSMAX)).OR. &
 &((spec%nsmax>=NSMAX).AND.(spec%nmsmax>NMSMAX))) &
 &.AND.(LELAM)) THEN  ! Pad with zeros in Aladin
  spec%sp3d(:,:,:) = _ZERO_
  DO jf=1,spec%ns3d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=NCPL4M(im)-1
      js1=spec%NESM0(im)
      js2=NESM0(im)
      spec%sp3d(:,js1:js1+len,jf) = spec%sp3d(:,js1:js1+len,jf) &
                                & + PSP3D(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  spec%sp2d(:,:) = _ZERO_
  DO jf=1,spec%ns2d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=NCPL4M(im)-1
      js1=spec%NESM0(im)
      js2=NESM0(im)
      spec%sp2d(js1:js1+len,jf) = spec%sp2d(js1:js1+len,jf) &
                              & + PSP2D(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSEIF (((spec%nsmax/=NSMAX).OR.(spec%nmsmax/=NMSMAX)).AND. &
 (LELAM)) THEN  ! Unfeasible cases left in Aladin
  CALL ABOR1('ADD_SPA2SPEC error: mismatch in Aladin spectral truncations')
ELSE                                   ! Add
  spec%sp3d(:,:,:)=spec%sp3d(:,:,:)+PSP3D(:,:,:)
  IF(NBSETSP == MYSETV) THEN
    spec%sp2d(:,:)=spec%sp2d(:,:)  +PSP2D(:,:)
  ENDIF
ENDIF

IF (LELAM) THEN
  DO jf=1,spec%ns1d
    spec%sp1d(:,jf) = spec%sp1d(:,jf) + PSP1D(:,jf)
  ENDDO
ENDIF

RETURN
END SUBROUTINE add_spa2spec
