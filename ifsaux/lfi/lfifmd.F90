! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIFMD64           &
&           (KFACMD)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KFACMD                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIFMD_MT64            &
&           (LFI, KFACMD)

END SUBROUTINE LFIFMD64

SUBROUTINE LFIFMD             &
&           (KFACMD)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KFACMD                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIFMD_MT             &
&           (LFI, KFACMD)

END SUBROUTINE LFIFMD

SUBROUTINE LFIFMD_MT             &
&           (LFI, KFACMD)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KFACMD                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IFACMD                                 ! IN   
! Convert arguments

IFACMD     = INT (    KFACMD, JPLIKB)

CALL LFIFMD_MT64            &
&           (LFI, IFACMD)


END SUBROUTINE LFIFMD_MT

!INTF KFACMD        IN    
