SUBROUTINE SortScatIdx(kbdx,pdir,pmle,pmiss,kdxsort)

!Author: christophe.payan@meteo.fr  April/2010

!Purpose:
! Wind scatt data ordered by the most likely solution, then the most opposite,
!   then the rest by the most likely decreasing.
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

!---------------------------------------------------------------------------------

USE PARKIND1    ,ONLY : jpim   ,jprb
USE YOMHOOK     ,ONLY : LHOOK  ,DR_HOOK
USE YOMLUN      ,ONLY : nulout

USE ECSORT_MIX  ,ONLY : KEYSORT

implicit none

integer(kind=jpim) ,intent(in)                 :: kbdx
real(kind=jprb)    ,intent(in)  ,dimension(1:) :: pdir ,pmle !size: nb bodies
real(kind=jprb)    ,intent(in)                 :: pmiss
integer(kind=jpim) ,intent(out) ,dimension(1:) :: kdxsort    !size: max idx supported

integer(kind=jpim)   :: j ,iret ,inbodies ,inbidx ,isizekdx ,idxskip
integer(kind=jpim) ,dimension(1:kbdx)   :: idxmle ,idxopp    !for KEYSORT, tab(1:)
integer(kind=jpim) ,dimension(1:max(2,kbdx)) :: idxsort      !local sorting array, size>1
real(kind=jprb)    ,dimension(1:kbdx)   :: zmlevalid ,zdirvalid
real(kind=jprb)    ,dimension(1:kbdx,1) :: zsort
real(kind=jprb)      :: zmxopp
real(kind=jprb)      :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SORTSCATIDX',0,ZHOOK_HANDLE)

WRITE(0,*) 'SORTSCATIDX: Debut'

iret=0
inbodies=size(pmle)
isizekdx =size(kdxsort)
IF(inbodies<isizekdx) iret=2
IF(inbodies/=size(pdir)) iret=3
IF(kbdx<1) iret=4 ! nothing to sort
IF(iret/=0) then
  WRITE(nulout,*)'** ERROR SortScatIdx: iret=',iret
  STOP 1
ENDIF

inbidx = 0
bodies_valid : DO j=1,inbodies
  WRITE(0,*) 'SORTSCATIDX: j/inbodies=',j,inbodies
  IF (pmle(j) == pmiss) CYCLE bodies_valid 
  IF (pdir(j) < 0._jprb .OR. pdir(j) > 360._jprb) CYCLE bodies_valid
  IF (inbidx>kbdx) EXIT bodies_valid
  inbidx = inbidx + 1                    ! nbr of (mle,dd) valid
  zmlevalid(inbidx)=pmle(j)
  zdirvalid(inbidx)=pdir(j)
ENDDO bodies_valid
IF (inbidx /= kbdx) THEN          ! no consistency nbwind/info(mle,dd)
  WRITE(nulout,*) '**ERROR SortScatIdx:  no consistency nbwind/info(mle,dd)'
  STOP 1           
ENDIF

! mle sort
zsort(:,1)=zmlevalid(:)
call KEYSORT(iret,zsort,kbdx,key=1,index=idxmle,init=.true.)
WRITE(0,*) 'SORTSCATIDX: apres KEYSORT n 1'

! opp dd sort (can be itself in case kbdx=1)
zmxopp=mod(zdirvalid(idxmle(1))+180._jprb,360._jprb)
zsort(:,1)=180._jprb-abs(180._jprb-abs(zdirvalid(:)-zmxopp))
call KEYSORT(iret,zsort,kbdx,key=1,index=idxopp,init=.true.)
WRITE(0,*) 'SORTSCATIDX: apres KEYSORT n 2'

! kdxsort filling
DO j=1,isizekdx
  IF(idxmle(j)==idxopp(1)) EXIT
ENDDO
idxskip=j
WRITE(0,*) 'SORTSCATIDX: idxskip,isizekdx=',idxskip,isizekdx

idxsort(:)=(/ idxmle(1),idxopp(1) &
          & ,(idxmle(j),j=2,idxskip-1) &
          & ,(idxmle(j),j=idxskip+1,isizekdx) /)
kdxsort(:)=idxsort(1:isizekdx)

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

WRITE(0,*) 'SORTSCATIDX: Fin'

IF (LHOOK) CALL DR_HOOK('SORTSCATIDX',1,ZHOOK_HANDLE)

END SUBROUTINE SortScatIdx
