! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIOMG64           &
&           (KNIVAU, KULOUT)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KNIVAU                                 !   OUT
INTEGER (KIND=JPLIKB)  KULOUT                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOMG_MT64            &
&           (LFI, KNIVAU, KULOUT)

END SUBROUTINE LFIOMG64

SUBROUTINE LFIOMG             &
&           (KNIVAU, KULOUT)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KNIVAU                                 !   OUT
INTEGER (KIND=JPLIKM)  KULOUT                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOMG_MT             &
&           (LFI, KNIVAU, KULOUT)

END SUBROUTINE LFIOMG

SUBROUTINE LFIOMG_MT             &
&           (LFI, KNIVAU, KULOUT)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KNIVAU                                 !   OUT
INTEGER (KIND=JPLIKM)  KULOUT                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  INIVAU                                 !   OUT
INTEGER (KIND=JPLIKB)  IULOUT                                 !   OUT
! Convert arguments


CALL LFIOMG_MT64            &
&           (LFI, INIVAU, IULOUT)

KNIVAU     = INT (    INIVAU, JPLIKM)
KULOUT     = INT (    IULOUT, JPLIKM)

END SUBROUTINE LFIOMG_MT

!INTF KNIVAU          OUT 
!INTF KULOUT          OUT 
