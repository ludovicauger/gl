PROGRAM FESTAT

!       Modifications :
!       ---------------
!     06-10-17 S. Stefanescu: nam_stat added
!     11-05-03 T. Montmerle and L. Berre: some cleaning
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE OML_MOD    ,ONLY : OML_INIT_LOCK
USE STACK_MIX  ,ONLY : INIT_STACK
USE YOMABRT    ,ONLY : MAB_LOCK
USE MPL_MODULE

IMPLICIT NONE

CHARACTER(LEN=32)  :: CLENV

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!---------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FESTAT',0,ZHOOK_HANDLE)

CALL INIT_STACK(1)
CALL OML_INIT_LOCK(MAB_LOCK(1))

! Initialize message passing

CALL GET_ENVIRONMENT_VARIABLE('DR_HOOK_NOT_MPI',CLENV)
IF (CLENV == '1' .OR. CLENV == 'true' .OR. CLENV == 'TRUE') THEN
  CALL MPL_INIT(LDINFO=.FALSE.) ! Do not produce any output
  CALL C_DRHOOK_INIT_SIGNALS(1) ! Get Dr.Hooks signals anyway
ENDIF

! Setup
CALL SUFESTAT

! Computation 
CALL NMCSTAT

! Finalize
CALL MPL_END()

IF (LHOOK) CALL DR_HOOK('FESTAT',1,ZHOOK_HANDLE)

END PROGRAM FESTAT
