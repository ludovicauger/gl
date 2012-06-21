SUBROUTINE add_spec2spa(ks3d,ks2d,ks1d,spec,PSP3D,PSP2D,PSP1D)

!     Purpose.
!     --------
!       Add SPECTRAL_FIELD type to SPA3/SPA2-like arrays.
!       The sum is performed only for common elements if resolution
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
TYPE (SPECTRAL_FIELD), INTENT(IN) :: spec
REAL_B,INTENT(INOUT):: PSP3D(NFLEVL,NSPEC2,ks3d),PSP2D(NSPEC2,ks2d)
REAL_B,INTENT(INOUT):: PSP1D(NFLEVL,ks1d)

INTEGER_M :: jf,jm,im,len,js1,js2

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (ks3d /= spec%ns3d) CALL ABOR1('Wrong number of 3D fields')
IF (ks2d <  spec%ns2g) CALL ABOR1('Wrong number of 2D fields')
IF ((ks1d /= spec%ns1d).AND.LELAM) CALL ABOR1('Wrong number of 1D fields')

IF ((NSMAX<spec%nsmax).AND.(.NOT.LELAM)) THEN      ! Truncate in IFS
  DO jf=1,spec%ns3d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=2*(NSMAX-im+1)-1
      js1=NASM0(im)
      js2=spec%NASM0(im)
      PSP3D(:,js1:js1+len,jf) = PSP3D(:,js1:js1+len,jf) &
                            & + spec%sp3d(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  DO jf=1,spec%ns2d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=2*(NSMAX-im+1)-1
      js1=NASM0(im)
      js2=spec%NASM0(im)
      PSP2D(js1:js1+len,jf) = PSP2D(js1:js1+len,jf) &
                          & + spec%sp2d(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSEIF ((NSMAX>spec%nsmax).AND.(.NOT.LELAM)) THEN  ! Pad with zeros in IFS
  DO jf=1,spec%ns3d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=2*(spec%NSMAX-im+1)-1
      js1=NASM0(im)
      js2=spec%NASM0(im)
      PSP3D(:,js1:js1+len,jf) = PSP3D(:,js1:js1+len,jf) &
                            & + spec%sp3d(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  DO jf=1,spec%ns2d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=2*(spec%NSMAX-im+1)-1
      js1=NASM0(im)
      js2=spec%NASM0(im)
      PSP2D(js1:js1+len,jf) = PSP2D(js1:js1+len,jf) &
                          & + spec%sp2d(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSEIF ((((NSMAX<spec%nsmax).AND.(NMSMAX<=spec%nmsmax)).OR. &
 &((NSMAX<=spec%nsmax).AND.(NMSMAX<spec%nmsmax))) &
 &.AND.(LELAM)) THEN      ! Truncate in Aladin
  DO jf=1,ks3d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=NCPL4M(im)-1
      js1=NESM0(im)
      js2=spec%NESM0(im)
      PSP3D(:,js1:js1+len,jf) = PSP3D(:,js1:js1+len,jf) &
                            & + spec%sp3d(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  DO jf=1,ks2d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=NCPL4M(im)-1
      js1=NESM0(im)
      js2=spec%NESM0(im)
      PSP2D(js1:js1+len,jf) = PSP2D(js1:js1+len,jf) &
                          & + spec%sp2d(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSEIF ((((NSMAX>spec%nsmax).AND.(NMSMAX>=spec%nmsmax)).OR. &
 &((NSMAX>=spec%nsmax).AND.(NMSMAX>spec%nmsmax))) &
 &.AND.(LELAM)) THEN  ! Pad with zeros in Aladin
  DO jf=1,spec%ns3d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=spec%ncpl4m(im)-1
      js1=NESM0(im)
      js2=spec%NESM0(im)
      PSP3D(:,js1:js1+len,jf) = PSP3D(:,js1:js1+len,jf) &
                            & + spec%sp3d(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  DO jf=1,spec%ns2d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=spec%ncpl4m(im)-1
      js1=NESM0(im)
      js2=spec%NESM0(im)
      PSP2D(js1:js1+len,jf) = PSP2D(js1:js1+len,jf) &
                          & + spec%sp2d(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSEIF (((NSMAX/=spec%nsmax).OR.(NMSMAX/=spec%nmsmax)).AND. &
 (LELAM)) THEN  ! Unfeasible cases left in Aladin
  CALL ABOR1('ADD_SPEC2SPA error: mismatch in Aladin spectral truncations')
ELSE
  PSP3D(:,:,:) = PSP3D(:,:,:) + spec%sp3d(:,:,:)
  IF(NBSETSP == MYSETV) THEN
    PSP2D(:,:) = PSP2D(:,:)   + spec%sp2d(:,:)
  ENDIF
ENDIF

IF (LELAM) THEN
  DO jf=1,ks1d
    PSP1D(:,jf) = PSP1D(:,jf) + spec%sp1d(:,jf)
  ENDDO
ENDIF

RETURN
END SUBROUTINE add_spec2spa
