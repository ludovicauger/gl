! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFICAS64                                     &
&           (KREP, KNUMER, CDNOMA, KLONG, KPOSEX, LDAVAN)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                  LFICOM_DEFAULT_INIT,   &
&                  NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 !   OUT
INTEGER (KIND=JPLIKB)  KLONG                                  !   OUT
INTEGER (KIND=JPLIKB)  KPOSEX                                 !   OUT
LOGICAL                LDAVAN                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFICAS_MT64                                              &
&           (LFI, KREP, KNUMER, CDNOMA, KLONG, KPOSEX, LDAVAN)

END SUBROUTINE LFICAS64

SUBROUTINE LFICAS                                       &
&           (KREP, KNUMER, CDNOMA, KLONG, KPOSEX, LDAVAN)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                  LFICOM_DEFAULT_INIT,   &
&                  NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 !   OUT
INTEGER (KIND=JPLIKM)  KLONG                                  !   OUT
INTEGER (KIND=JPLIKM)  KPOSEX                                 !   OUT
LOGICAL                LDAVAN                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFICAS_MT                                               &
&           (LFI, KREP, KNUMER, CDNOMA, KLONG, KPOSEX, LDAVAN)

END SUBROUTINE LFICAS

SUBROUTINE LFICAS_MT                                         &
&           (LFI, KREP, KNUMER, CDNOMA, KLONG, KPOSEX, LDAVAN)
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
LOGICAL                LDAVAN                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  ILONG                                  !   OUT
INTEGER (KIND=JPLIKB)  IPOSEX                                 !   OUT
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFICAS_MT64                                              &
&           (LFI, IREP, INUMER, CDNOMA, ILONG, IPOSEX, LDAVAN)

KREP       = INT (      IREP, JPLIKM)
KLONG      = INT (     ILONG, JPLIKM)
KPOSEX     = INT (    IPOSEX, JPLIKM)

END SUBROUTINE LFICAS_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF CDNOMA          OUT 
!INTF KLONG           OUT 
!INTF KPOSEX          OUT 
!INTF LDAVAN        IN    
