SUBROUTINE FLTBGVARENS(ITRUNC)

!*** *FLTBGVARENS*
 
!   Purpose.
!   --------
!      To retrieve the vertical profiles of objective filtering
!      truncation

!   Interface.
!   ----------

!      CALL FLTBGVARENS(...)

!   Explicit arguments : 
!   --------------------           

!   Reference.
!   ----------

!   Author.
!   -------
!      Laure Raynaud

!   Modifications.
!   --------------
!      Original   09-
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : NPROC
USE YOMCT0B  , ONLY : LECMWF
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK 
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NS3D
USE YOMJG    , ONLY : SPJB_VARS_INFO, N_SPJB_VARS, NFLEVTR
USE YOMMP    , ONLY : MYPROC, NPRCIDS
USE MPL_MODULE

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(INOUT) :: ITRUNC(NFLEVTR,NS3D)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: j,iend,istart,IPTJB,JFIELD,JLEV,IOMASTER,JROC,ITAG
INTEGER(KIND=JPIM), ALLOCATABLE :: ITRUNC0(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

 CHARACTER(LEN=9) :: CLFILE
 CHARACTER(LEN=2) :: CPARAM

IF (LHOOK) CALL DR_HOOK('FLTBGVARENS',0,ZHOOK_HANDLE)

! Read truncation file

IOMASTER=1

ALLOCATE (ITRUNC0(NS3D*NFLEVTR))
 CLFILE='trunc_obj'

IF (MYPROC==IOMASTER .OR. .NOT.LECMWF) THEN
  OPEN(UNIT=60,FILE=TRIM(CLFILE),FORM='FORMATTED',ACCESS='SEQUENTIAL',STATUS='OLD')
  DO j=1,NS3D*NFLEVTR
    READ(60,'(A,I10)')CPARAM,ITRUNC0(j)
    WRITE(NULOUT,*)'CPARAM=',CPARAM,'trunc=',ITRUNC0(j)
  ENDDO
  CLOSE(60)
  iend=0
  DO JFIELD=1,N_SPJB_VARS
    IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB
    IF ((SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) .OR. (SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL)) THEN
      istart=iend+1
      iend=istart+NFLEVTR-1
      ITRUNC(1:NFLEVTR,IPTJB) = ITRUNC0(istart:iend) 
    ENDIF
  ENDDO
ENDIF

DEALLOCATE(ITRUNC0)

IF (LHOOK) CALL DR_HOOK('FLTBGVARENS',1,ZHOOK_HANDLE)

END SUBROUTINE FLTBGVARENS
