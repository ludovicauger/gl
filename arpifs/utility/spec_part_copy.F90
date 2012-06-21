SUBROUTINE SPEC_PART_COPY(YDSP1,YDSP2)

!   Purpose.
!   --------
!     Partial copy of spectral fields: only fields present in both
!     arguments are copied, others are untouched. This could be implemented
!     in the assignment, the danger would be that users don't expect
!     this behaviour and error would not be caught.
!
!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   --------------
!     Original   21-Aug-2004
!     C. Fischer 21-May-2005  add Aladin case
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMCT0  , ONLY: LELAM
USE YOMLAP  , ONLY: MYMS
USE INDEXFIND, ONLY: INDXFIND
USE SPECTRAL_FIELDS

IMPLICIT NONE
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP1
TYPE(SPECTRAL_FIELD), INTENT(IN)    :: YDSP2

INTEGER(KIND=JPIM) :: jf1,jf2,jm,im,js1,js2,jn,ismin,jlen1,jlen2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPEC_PART_COPY',0,ZHOOK_HANDLE)

ismin=MIN(YDSP1%nsmax,YDSP2%nsmax)

DO jf1=1,YDSP1%ns2d
  jf2=INDXFIND(YDSP2%NGRIB2,YDSP1%NGRIB2(jf1))
  IF (jf2<=0) CYCLE
  DO jm=1,YDSP1%NUMP
    im=MYMS(jm)
    IF (.NOT.LELAM) THEN
      js1=YDSP1%NASM0(im)
      js2=YDSP2%NASM0(im)
      DO jn=im,ismin
        YDSP1%sp2d(js1  ,jf1) = YDSP2%sp2d(js2  ,jf2)
        YDSP1%sp2d(js1+1,jf1) = YDSP2%sp2d(js2+1,jf2)
        js1=js1+2
        js2=js2+2
      ENDDO
      DO jn=ismin+1,YDSP1%nsmax        ! Pad with zeroes if needed
        YDSP1%sp2d(js1  ,jf1) = 0.0_JPRB
        YDSP1%sp2d(js1+1,jf1) = 0.0_JPRB
        js1=js1+2
      ENDDO
    ELSE ! Aladin case
      js1=YDSP1%NESM0(im)
      js2=YDSP2%NESM0(im)
      jlen1=YDSP1%NCPL4M(im)
      jlen2=YDSP2%NCPL4M(im)
      DO jn=1,MIN(YDSP1%NCPL4M(im),YDSP2%NCPL4M(im))
        YDSP1%sp2d(js1  ,jf1) = YDSP2%sp2d(js2  ,jf2)
        js1=js1+1
        js2=js2+1
      ENDDO
      DO jn=MIN(YDSP1%NCPL4M(im),YDSP2%NCPL4M(im))+1,YDSP1%NCPL4M(im)
        ! Pad with zeroes if needed in Aladin (ellipse/rectangle)
        YDSP1%sp2d(js1  ,jf1) = 0.0_JPRB
        js1=js1+1
      ENDDO
    ENDIF
  ENDDO
ENDDO

DO jf1=1,YDSP1%ns3d
  jf2=INDXFIND(YDSP2%NGRIB3,YDSP1%NGRIB3(jf1))
  IF (jf2==0) CYCLE
  DO jm=1,YDSP1%NUMP
    im=MYMS(jm)   
    IF (.NOT.LELAM) THEN
      js1=YDSP1%NASM0(im)
      js2=YDSP2%NASM0(im)
      DO jn=im,ismin
        YDSP1%sp3d(:,js1  ,jf1) = YDSP2%sp3d(:,js2  ,jf2)
        YDSP1%sp3d(:,js1+1,jf1) = YDSP2%sp3d(:,js2+1,jf2)
        js1=js1+2
        js2=js2+2
      ENDDO
      DO jn=ismin+1,YDSP1%nsmax        ! Pad with zeroes if needed
        YDSP1%sp3d(:,js1  ,jf1) = 0.0_JPRB
        YDSP1%sp3d(:,js1+1,jf1) = 0.0_JPRB
        js1=js1+2
      ENDDO
    ELSE  !  Aladin case
      js1=YDSP1%NESM0(im)
      js2=YDSP2%NESM0(im)
      jlen1=YDSP1%NCPL4M(im)
      jlen2=YDSP2%NCPL4M(im)
      DO jn=1,MIN(YDSP1%NCPL4M(im),YDSP2%NCPL4M(im))
        YDSP1%sp3d(:,js1  ,jf1) = YDSP2%sp3d(:,js2  ,jf2)
        js1=js1+1
        js2=js2+1
      ENDDO
      DO jn=MIN(YDSP1%NCPL4M(im),YDSP2%NCPL4M(im))+1,YDSP1%NCPL4M(im)
        ! Pad with zeroes if needed in Aladin (ellipse/rectangle)
        YDSP1%sp3d(:,js1  ,jf1) = 0.0_JPRB
        js1=js1+1
      ENDDO
    ENDIF
  ENDDO
ENDDO 

!cf For Aladin, maybe one of the two spectral vectors does not carry a mean wind ?

IF (LELAM) THEN
  IF (YDSP1%ns1d == YDSP2%ns1d) THEN
    YDSP1%sp1d(:,:) = YDSP2%sp1d(:,:)
  ELSEIF (YDSP2%ns1d == 0) THEN
    YDSP1%sp1d(:,:) = 0.0_JPRB
  ELSEIF (YDSP1%ns1d == 0) THEN
    ! do nothing
  ELSE
    CALL ABOR1 ('SPEC_PART_COPY: error - Aladin mean wind problem ')
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('SPEC_PART_COPY',1,ZHOOK_HANDLE)
END SUBROUTINE SPEC_PART_COPY
