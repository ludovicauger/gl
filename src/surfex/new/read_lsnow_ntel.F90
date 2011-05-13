!     #######################
      SUBROUTINE READ_LSNOW_NTEL(HPROGRAM)
!     #######################
!
USE MODD_SNOW_PAR, ONLY : LSNOW_NTEL
USE MODI_READ_SURF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=6),     INTENT(IN)    :: HPROGRAM  ! program calling surf. schemes
!
!
!* local variables
!  ---------------
!
CHARACTER(LEN=16) :: YRECFM     ! Name of the article to be read
INTEGER           :: IRESP      ! reading return code
!
INTEGER           :: IVERSION   ! surface version
INTEGER           :: IBUGFIX    ! surface version
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_LSNOW_NTEL',0,ZHOOK_HANDLE)
YRECFM='VERSION'
CALL READ_SURF(HPROGRAM,YRECFM,IVERSION,IRESP)
!
YRECFM='BUG'
CALL READ_SURF(HPROGRAM,YRECFM,IBUGFIX,IRESP)
!
IF (IVERSION<5 .OR. (IVERSION==5 .AND.IBUGFIX<2) ) THEN
  LSNOW_NTEL = .FALSE.
ELSE
  YRECFM='SNOW_NTEL'
  CALL READ_SURF(HPROGRAM,YRECFM,LSNOW_NTEL,IRESP)
END IF
IF (LHOOK) CALL DR_HOOK('READ_LSNOW_NTEL',1,ZHOOK_HANDLE)
!
!------------------------------------------------------------------------------
!
END SUBROUTINE READ_LSNOW_NTEL
