! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIOFM64                      &
&           (KREP, KNUMER, KFACTM, LDOUVR)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  KFACTM                                 !   OUT
LOGICAL                LDOUVR                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOFM_MT64                               &
&           (LFI, KREP, KNUMER, KFACTM, LDOUVR)

END SUBROUTINE LFIOFM64

SUBROUTINE LFIOFM                        &
&           (KREP, KNUMER, KFACTM, LDOUVR)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KFACTM                                 !   OUT
LOGICAL                LDOUVR                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOFM_MT                                &
&           (LFI, KREP, KNUMER, KFACTM, LDOUVR)

END SUBROUTINE LFIOFM

SUBROUTINE LFIOFM_MT                          &
&           (LFI, KREP, KNUMER, KFACTM, LDOUVR)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KFACTM                                 !   OUT
LOGICAL                LDOUVR                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  IFACTM                                 !   OUT
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFIOFM_MT64                               &
&           (LFI, IREP, INUMER, IFACTM, LDOUVR)

KREP       = INT (      IREP, JPLIKM)
KFACTM     = INT (    IFACTM, JPLIKM)

END SUBROUTINE LFIOFM_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF KFACTM          OUT 
!INTF LDOUVR          OUT 
