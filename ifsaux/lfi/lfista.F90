! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFISTA64           &
&           (KREP, KNUMER)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFISTA_MT64               &
&           (LFI, KREP, KNUMER)

END SUBROUTINE LFISTA64

SUBROUTINE LFISTA             &
&           (KREP, KNUMER)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFISTA_MT                &
&           (LFI, KREP, KNUMER)

END SUBROUTINE LFISTA

SUBROUTINE LFISTA_MT             &
&           (LFI, KREP, KNUMER)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFISTA_MT64               &
&           (LFI, IREP, INUMER)

KREP       = INT (      IREP, JPLIKM)

END SUBROUTINE LFISTA_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
