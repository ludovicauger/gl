SUBROUTINE FLTBGVARENS(KTRUNC,KTRUNC_PS)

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
!      Modified   09-11-25 S.Martinez - Fix norms violations
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK 
USE YOMCT0   , ONLY : LECMWF
USE YOMLUN   , ONLY : NULOUT
USE YOMDIMF  , ONLY : YRDIMF
USE YOMJG    , ONLY : JB_STRUCT
USE YOMMP0   , ONLY : MYPROC
USE MPL_MODULE

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(INOUT) :: KTRUNC(JB_STRUCT%CONFIG%NFLEVTR,YRDIMF%NS3D)
INTEGER(KIND=JPIM), INTENT(INOUT) :: KTRUNC_PS

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: j,iend,istart,IPTJB,JFIELD,IOMASTER
INTEGER(KIND=JPIM), ALLOCATABLE :: ITRUNC0(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

 CHARACTER(LEN=9) :: CLFILE
 CHARACTER(LEN=2) :: CLPARAM

IF (LHOOK) CALL DR_HOOK('FLTBGVARENS',0,ZHOOK_HANDLE)
ASSOCIATE(NS3D=>YRDIMF%NS3D)

! Read truncation file

IOMASTER=1

ALLOCATE (ITRUNC0(NS3D*JB_STRUCT%CONFIG%NFLEVTR+1))
CLFILE='trunc_obj'

IF (MYPROC==IOMASTER .OR. .NOT.LECMWF) THEN
  OPEN(UNIT=60,FILE=TRIM(CLFILE),FORM='FORMATTED',ACCESS='SEQUENTIAL',STATUS='OLD')
  DO j=1,NS3D*JB_STRUCT%CONFIG%NFLEVTR+1
    READ(60,'(A,I10)')CLPARAM,ITRUNC0(j)
    WRITE(NULOUT,*)'CLPARAM=',CLPARAM,'trunc=',ITRUNC0(j)
  ENDDO
  CLOSE(60)
  iend=0
  DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
    IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3 .OR. &
      & JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN
      istart=iend+1
      iend=istart+JB_STRUCT%CONFIG%NFLEVTR-1
      KTRUNC(1:JB_STRUCT%CONFIG%NFLEVTR,IPTJB) = ITRUNC0(istart:iend) 
    ENDIF
  ENDDO
  KTRUNC_PS=ITRUNC0(NS3D*JB_STRUCT%CONFIG%NFLEVTR+1)
ENDIF

DEALLOCATE(ITRUNC0)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FLTBGVARENS',1,ZHOOK_HANDLE)

END SUBROUTINE FLTBGVARENS
