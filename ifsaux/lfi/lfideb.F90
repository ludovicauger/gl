! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIDEB64           &
&           (LDEBUG)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
LOGICAL                LDEBUG                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIDEB_MT64            &
&           (LFI, LDEBUG)

END SUBROUTINE LFIDEB64

SUBROUTINE LFIDEB             &
&           (LDEBUG)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
LOGICAL                LDEBUG                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIDEB_MT             &
&           (LFI, LDEBUG)

END SUBROUTINE LFIDEB

SUBROUTINE LFIDEB_MT             &
&           (LFI, LDEBUG)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
LOGICAL                LDEBUG                                 ! IN   
! Local integers
! Convert arguments


CALL LFIDEB_MT64            &
&           (LFI, LDEBUG)


END SUBROUTINE LFIDEB_MT

!INTF LDEBUG        IN    
