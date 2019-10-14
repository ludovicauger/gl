! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFINMG64           &
&           (KNIVAU, KULOUT)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KNIVAU                                 ! IN   
INTEGER (KIND=JPLIKB)  KULOUT                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFINMG_MT64                 &
&           (LFI, KNIVAU, KULOUT)

END SUBROUTINE LFINMG64

SUBROUTINE LFINMG             &
&           (KNIVAU, KULOUT)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KNIVAU                                 ! IN   
INTEGER (KIND=JPLIKM)  KULOUT                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFINMG_MT                  &
&           (LFI, KNIVAU, KULOUT)

END SUBROUTINE LFINMG

SUBROUTINE LFINMG_MT             &
&           (LFI, KNIVAU, KULOUT)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KNIVAU                                 ! IN   
INTEGER (KIND=JPLIKM)  KULOUT                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  INIVAU                                 ! IN   
INTEGER (KIND=JPLIKB)  IULOUT                                 ! IN   
! Convert arguments

INIVAU     = INT (    KNIVAU, JPLIKB)
IULOUT     = INT (    KULOUT, JPLIKB)

CALL LFINMG_MT64                 &
&           (LFI, INIVAU, IULOUT)


END SUBROUTINE LFINMG_MT

!INTF KNIVAU        IN    
!INTF KULOUT        IN    
