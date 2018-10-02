! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIREN64                      &
&           (KREP, KNUMER, CDNOM1, CDNOM2)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOM1                                 ! IN   
CHARACTER (LEN=*)      CDNOM2                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIREN_MT64                               &
&           (LFI, KREP, KNUMER, CDNOM1, CDNOM2)

END SUBROUTINE LFIREN64

SUBROUTINE LFIREN                        &
&           (KREP, KNUMER, CDNOM1, CDNOM2)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOM1                                 ! IN   
CHARACTER (LEN=*)      CDNOM2                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIREN_MT                                &
&           (LFI, KREP, KNUMER, CDNOM1, CDNOM2)

END SUBROUTINE LFIREN

SUBROUTINE LFIREN_MT                          &
&           (LFI, KREP, KNUMER, CDNOM1, CDNOM2)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOM1                                 ! IN   
CHARACTER (LEN=*)      CDNOM2                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFIREN_MT64                               &
&           (LFI, IREP, INUMER, CDNOM1, CDNOM2)

KREP       = INT (      IREP, JPLIKM)

END SUBROUTINE LFIREN_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF CDNOM1        IN    
!INTF CDNOM2        IN    
