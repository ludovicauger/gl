! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIDAH64           &
&           (KDATE, KHEURE)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KDATE                                  !   OUT
INTEGER (KIND=JPLIKB)  KHEURE                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIDAH_FORT               &
&           (LFI, KDATE, KHEURE)

END SUBROUTINE LFIDAH64

SUBROUTINE LFIDAH             &
&           (KDATE, KHEURE)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KDATE                                  !   OUT
INTEGER (KIND=JPLIKM)  KHEURE                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIDAH_MT                 &
&           (LFI, KDATE, KHEURE)

END SUBROUTINE LFIDAH

SUBROUTINE LFIDAH_MT             &
&           (LFI, KDATE, KHEURE)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KDATE                                  !   OUT
INTEGER (KIND=JPLIKM)  KHEURE                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IDATE                                  !   OUT
INTEGER (KIND=JPLIKB)  IHEURE                                 !   OUT
! Convert arguments


CALL LFIDAH_FORT               &
&           (LFI, IDATE, IHEURE)

KDATE      = INT (     IDATE, JPLIKM)
KHEURE     = INT (    IHEURE, JPLIKM)

END SUBROUTINE LFIDAH_MT

!INTF KDATE           OUT 
!INTF KHEURE          OUT 
