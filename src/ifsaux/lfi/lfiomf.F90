! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIOMF64              &
&           (KREP, KNUMER, KNIMES)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  KNIMES                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOMF_MT64                       &
&           (LFI, KREP, KNUMER, KNIMES)

END SUBROUTINE LFIOMF64

SUBROUTINE LFIOMF                &
&           (KREP, KNUMER, KNIMES)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KNIMES                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOMF_MT                        &
&           (LFI, KREP, KNUMER, KNIMES)

END SUBROUTINE LFIOMF

SUBROUTINE LFIOMF_MT                  &
&           (LFI, KREP, KNUMER, KNIMES)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KNIMES                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  INIMES                                 !   OUT
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFIOMF_MT64                       &
&           (LFI, IREP, INUMER, INIMES)

KREP       = INT (      IREP, JPLIKM)
KNIMES     = INT (    INIMES, JPLIKM)

END SUBROUTINE LFIOMF_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF KNIMES          OUT 
