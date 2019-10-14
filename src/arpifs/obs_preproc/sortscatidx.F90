SUBROUTINE SORTSCATIDX(KBDX,PDIR,PMLE,PMISS,KDXSORT)

!Author: christophe.payan@meteo.fr  April/2010

!Purpose:
! Wind scatt data ordered by the most likely solution (the lowest inversion residual,
! positive sign), then the most opposite, then the rest by the most likely decreasing.
! kdxsort(size=jmxwind<=nbodies=size(pdir)=size(pmle)) is returned (the jmxwinds
!   first winds supported)
! May be called from bator/arp/IFs/others. Called from bator (a/c cy36t2)

!Interface:
! ***call*SortScatIdx(kbdx,pdir,pmle,kdxsort)
! where kbdx(in)       : number of index to order
!       pdir(in)       : direction tab, size(pdir): number of wind bodies
!       pmle(in)       : mle tab, size(pmle)=size(pdir)
!       pmiss(in)      : missing value in pdir/pmle (differs from calling routine)
!       kdxsort(out)   : ordered index to return, size=isizekdx > 0

!Modifications:
!  cy37_bf.01 base, for 37t1 -   /02/2011 - C. Payan
!    bf cleaning, stop 1 replaced by call Abor1, positive mle checking

!---------------------------------------------------------------------------------

<<<<<<< HEAD
USE PARKIND1    ,ONLY : JPIM, JPRB, JPRD
USE YOMHOOK     ,ONLY : LHOOK  ,DR_HOOK
=======
USE PARKIND1    ,ONLY : JPIM, JPRD
USE YOMHOOK     ,ONLY : LHOOK, DR_HOOK
>>>>>>> mf-CY46T1_bf.02
USE YOMLUN      ,ONLY : NULOUT

USE ECSORT_MIX  ,ONLY : KEYSORT

IMPLICIT NONE

INTEGER(KIND=JPIM) ,INTENT(IN)                 :: KBDX
REAL(KIND=JPRD)    ,INTENT(IN)  ,DIMENSION(1:) :: PDIR ,PMLE !size: nb bodies
REAL(KIND=JPRD)    ,INTENT(IN)                 :: PMISS
INTEGER(KIND=JPIM) ,INTENT(OUT) ,DIMENSION(1:) :: KDXSORT    !size: max idx supported

INTEGER(KIND=JPIM)   :: J ,IRET ,INBODIES ,INBIDX ,ISIZEKDX ,IDXSKIP
INTEGER(KIND=JPIM) ,DIMENSION(1:KBDX)   :: IDXMLE ,IDXOPP    !for KEYSORT, tab(1:)
INTEGER(KIND=JPIM) ,DIMENSION(1:MAX(2,KBDX)) :: IDXSORT      !local sorting array, size>1
REAL(KIND=JPRD)    ,DIMENSION(1:KBDX)   :: ZMLEVALID ,ZDIRVALID
REAL(KIND=JPRD)    ,DIMENSION(1:KBDX,1) :: ZSORT
REAL(KIND=JPRD)      :: ZMXOPP
<<<<<<< HEAD
REAL(KIND=JPRB)      :: ZHOOK_HANDLE
=======
REAL(KIND=JPRD)      :: ZHOOK_HANDLE
>>>>>>> mf-CY46T1_bf.02

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('SORTSCATIDX',0,ZHOOK_HANDLE)

IRET=0
INBODIES=SIZE(PMLE)
ISIZEKDX =SIZE(KDXSORT)
IF(INBODIES<ISIZEKDX) IRET=2
IF(INBODIES/=SIZE(PDIR)) IRET=3
IF(KBDX<1) IRET=4 ! nothing to sort
IF(IRET/=0) THEN
  WRITE(NULOUT,*)'** ERROR SortScatIdx: iret=',IRET
  STOP 1
ENDIF

INBIDX = 0
BODIES_VALID : DO J=1,INBODIES
  IF (PMLE(J) == PMISS) CYCLE BODIES_VALID 
  IF (PDIR(J) < 0._JPRD .OR. PDIR(J) > 360._JPRD) CYCLE BODIES_VALID
  IF (INBIDX>KBDX) EXIT BODIES_VALID
  INBIDX = INBIDX + 1                    ! nbr of (mle,dd) valid
  ZMLEVALID(INBIDX)=PMLE(J)
  ZDIRVALID(INBIDX)=PDIR(J)
ENDDO BODIES_VALID
IF (INBIDX /= KBDX) THEN          ! no consistency nbwind/info(mle,dd)
  CALL ABOR1('**ERROR SortScatIdx:  no consistency nbwind/info(mle,dd)')
ENDIF

! positive sign for mle values checking
IF (ANY(ZMLEVALID(:)<0._JPRD)) THEN
  CALL ABOR1('**ERROR SortScatIdx:  some mle values are negative, check them!')
ENDIF

! mle sort
ZSORT(:,1)=ZMLEVALID(:)
CALL KEYSORT(IRET,ZSORT,KBDX,KEY=1,INDEX=IDXMLE,INIT=.TRUE.)

! opp dd sort (can be itself in case kbdx=1)
ZMXOPP=MOD(ZDIRVALID(IDXMLE(1))+180._JPRD,360._JPRD)
ZSORT(:,1)=180._JPRD-ABS(180._JPRD-ABS(ZDIRVALID(:)-ZMXOPP))
CALL KEYSORT(IRET,ZSORT,KBDX,KEY=1,INDEX=IDXOPP,INIT=.TRUE.)

! kdxsort filling
DO J=1,ISIZEKDX
  IF(IDXMLE(J)==IDXOPP(1)) EXIT
ENDDO
IDXSKIP=J

IDXSORT(:)=(/ IDXMLE(1),IDXOPP(1) &
          & ,(IDXMLE(J),J=2,IDXSKIP-1) &
          & ,(IDXMLE(J),J=IDXSKIP+1,ISIZEKDX) /)
KDXSORT(:)=IDXSORT(1:ISIZEKDX)

! poor debugging
!write(*,*)'kbdx=',kbdx
!write(*,*)'isizekdx',isizekdx
!write(*,*)'pmle=',pmle
!write(*,*)'pdir=',pdir
!write(*,*)'idxmle=',idxmle
!write(*,*)'idxopp=',idxopp
!write(*,*)'idxskip=',idxskip
!write(*,*)'idxsort=',idxsort
!write(*,*)'kdxsort=',kdxsort

IF (LHOOK) CALL DR_HOOK('SORTSCATIDX',1,ZHOOK_HANDLE)

END SUBROUTINE SORTSCATIDX
