! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFILAF64              &
&           (KREP, KNUMER, LDTOUT)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
LOGICAL                LDTOUT                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFILAF_MT64                       &
&           (LFI, KREP, KNUMER, LDTOUT)

END SUBROUTINE LFILAF64

SUBROUTINE LFILAF                &
&           (KREP, KNUMER, LDTOUT)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
LOGICAL                LDTOUT                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFILAF_MT                        &
&           (LFI, KREP, KNUMER, LDTOUT)

END SUBROUTINE LFILAF

SUBROUTINE LFILAF_MT                  &
&           (LFI, KREP, KNUMER, LDTOUT)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
LOGICAL                LDTOUT                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFILAF_MT64                       &
&           (LFI, IREP, INUMER, LDTOUT)

KREP       = INT (      IREP, JPLIKM)

END SUBROUTINE LFILAF_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF LDTOUT        IN    
