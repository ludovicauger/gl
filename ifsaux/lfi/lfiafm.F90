! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIAFM64              &
&           (KREP, KNUMER, KFACTM)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  KFACTM                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIAFM_MT64                       &
&           (LFI, KREP, KNUMER, KFACTM)

END SUBROUTINE LFIAFM64

SUBROUTINE LFIAFM                &
&           (KREP, KNUMER, KFACTM)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KFACTM                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIAFM_MT                        &
&           (LFI, KREP, KNUMER, KFACTM)

END SUBROUTINE LFIAFM

SUBROUTINE LFIAFM_MT                  &
&           (LFI, KREP, KNUMER, KFACTM)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KFACTM                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  IFACTM                                 ! IN   
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)
IFACTM     = INT (    KFACTM, JPLIKB)

CALL LFIAFM_MT64                       &
&           (LFI, IREP, INUMER, IFACTM)

KREP       = INT (      IREP, JPLIKM)

END SUBROUTINE LFIAFM_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF KFACTM        IN    
