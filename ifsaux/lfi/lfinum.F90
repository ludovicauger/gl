! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFINUM64           &
&           (KNUMER, KRANG)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  KRANG                                  !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFINUM_MT64                &
&           (LFI, KNUMER, KRANG)

END SUBROUTINE LFINUM64

SUBROUTINE LFINUM             &
&           (KNUMER, KRANG)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KRANG                                  !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFINUM_MT                 &
&           (LFI, KNUMER, KRANG)

END SUBROUTINE LFINUM

SUBROUTINE LFINUM_MT             &
&           (LFI, KNUMER, KRANG)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KRANG                                  !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  IRANG                                  !   OUT
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFINUM_MT64                &
&           (LFI, INUMER, IRANG)

KRANG      = INT (     IRANG, JPLIKM)

END SUBROUTINE LFINUM_MT

!INTF KNUMER        IN    
!INTF KRANG           OUT 
