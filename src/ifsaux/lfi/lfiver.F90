! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIVER64           &
&           (PVEROU, CDSENS)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
REAL (KIND=JPDBLR)     PVEROU                                 ! IN   
CHARACTER (LEN=*)      CDSENS                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIVER_MT64                 &
&           (LFI, PVEROU, CDSENS)

END SUBROUTINE LFIVER64

SUBROUTINE LFIVER             &
&           (PVEROU, CDSENS)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
REAL (KIND=JPDBLR)     PVEROU                                 ! IN   
CHARACTER (LEN=*)      CDSENS                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIVER_MT                  &
&           (LFI, PVEROU, CDSENS)

END SUBROUTINE LFIVER

SUBROUTINE LFIVER_MT             &
&           (LFI, PVEROU, CDSENS)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
REAL (KIND=JPDBLR)     PVEROU                                 ! IN   
CHARACTER (LEN=*)      CDSENS                                 ! IN   
! Local integers
! Convert arguments


CALL LFIVER_MT64                 &
&           (LFI, PVEROU, CDSENS)


END SUBROUTINE LFIVER_MT

!INTF PVEROU        IN    
!INTF CDSENS        IN    
