! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIOFD64           &
&           (KFACMD)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KFACMD                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOFD_MT64            &
&           (LFI, KFACMD)

END SUBROUTINE LFIOFD64

SUBROUTINE LFIOFD             &
&           (KFACMD)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KFACMD                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOFD_MT             &
&           (LFI, KFACMD)

END SUBROUTINE LFIOFD

SUBROUTINE LFIOFD_MT             &
&           (LFI, KFACMD)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KFACMD                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IFACMD                                 !   OUT
! Convert arguments


CALL LFIOFD_MT64            &
&           (LFI, IFACMD)

KFACMD     = INT (    IFACMD, JPLIKM)

END SUBROUTINE LFIOFD_MT

!INTF KFACMD          OUT 
