! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIFER64              &
&           (KREP, KNUMER, CDSTTC)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDSTTC                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIFER_MT64                       &
&           (LFI, KREP, KNUMER, CDSTTC)

END SUBROUTINE LFIFER64

SUBROUTINE LFIFER                &
&           (KREP, KNUMER, CDSTTC)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDSTTC                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIFER_MT                        &
&           (LFI, KREP, KNUMER, CDSTTC)

END SUBROUTINE LFIFER

SUBROUTINE LFIFER_MT                  &
&           (LFI, KREP, KNUMER, CDSTTC)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDSTTC                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFIFER_MT64                       &
&           (LFI, IREP, INUMER, CDSTTC)

KREP       = INT (      IREP, JPLIKM)

END SUBROUTINE LFIFER_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF CDSTTC        IN    
