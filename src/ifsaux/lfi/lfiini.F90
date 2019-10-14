! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIINI64           &
&           (KOPTIO)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KOPTIO                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIINI_FORT            &
&           (LFI, KOPTIO)

END SUBROUTINE LFIINI64

SUBROUTINE LFIINI             &
&           (KOPTIO)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KOPTIO                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIINI_MT             &
&           (LFI, KOPTIO)

END SUBROUTINE LFIINI

SUBROUTINE LFIINI_MT             &
&           (LFI, KOPTIO)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KOPTIO                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IOPTIO                                 ! IN   
! Convert arguments

IOPTIO     = INT (    KOPTIO, JPLIKB)

CALL LFIINI_FORT            &
&           (LFI, IOPTIO)


END SUBROUTINE LFIINI_MT

!INTF KOPTIO        IN    
