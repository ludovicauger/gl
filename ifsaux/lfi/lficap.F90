! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFICAP64                                     &
&           (KREP, KNUMER, CDNOMA, KLONG, KPOSEX, LDRECU)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 !   OUT
INTEGER (KIND=JPLIKB)  KLONG                                  !   OUT
INTEGER (KIND=JPLIKB)  KPOSEX                                 !   OUT
LOGICAL                LDRECU                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFICAP_MT64                                              &
&           (LFI, KREP, KNUMER, CDNOMA, KLONG, KPOSEX, LDRECU)

END SUBROUTINE LFICAP64

SUBROUTINE LFICAP                                       &
&           (KREP, KNUMER, CDNOMA, KLONG, KPOSEX, LDRECU)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 !   OUT
INTEGER (KIND=JPLIKM)  KLONG                                  !   OUT
INTEGER (KIND=JPLIKM)  KPOSEX                                 !   OUT
LOGICAL                LDRECU                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFICAP_MT                                               &
&           (LFI, KREP, KNUMER, CDNOMA, KLONG, KPOSEX, LDRECU)

END SUBROUTINE LFICAP

SUBROUTINE LFICAP_MT                                         &
&           (LFI, KREP, KNUMER, CDNOMA, KLONG, KPOSEX, LDRECU)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 !   OUT
INTEGER (KIND=JPLIKM)  KLONG                                  !   OUT
INTEGER (KIND=JPLIKM)  KPOSEX                                 !   OUT
LOGICAL                LDRECU                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  ILONG                                  !   OUT
INTEGER (KIND=JPLIKB)  IPOSEX                                 !   OUT
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFICAP_MT64                                              &
&           (LFI, IREP, INUMER, CDNOMA, ILONG, IPOSEX, LDRECU)

KREP       = INT (      IREP, JPLIKM)
KLONG      = INT (     ILONG, JPLIKM)
KPOSEX     = INT (    IPOSEX, JPLIKM)

END SUBROUTINE LFICAP_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF CDNOMA          OUT 
!INTF KLONG           OUT 
!INTF KPOSEX          OUT 
!INTF LDRECU        IN    
