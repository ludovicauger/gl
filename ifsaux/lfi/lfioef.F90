! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIOEF64              &
&           (KREP, KNUMER, LDERFA)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
LOGICAL                LDERFA                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOEF_MT64                       &
&           (LFI, KREP, KNUMER, LDERFA)

END SUBROUTINE LFIOEF64

SUBROUTINE LFIOEF                &
&           (KREP, KNUMER, LDERFA)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
LOGICAL                LDERFA                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOEF_MT                        &
&           (LFI, KREP, KNUMER, LDERFA)

END SUBROUTINE LFIOEF

SUBROUTINE LFIOEF_MT                  &
&           (LFI, KREP, KNUMER, LDERFA)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
LOGICAL                LDERFA                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFIOEF_MT64                       &
&           (LFI, IREP, INUMER, LDERFA)

KREP       = INT (      IREP, JPLIKM)

END SUBROUTINE LFIOEF_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF LDERFA          OUT 
