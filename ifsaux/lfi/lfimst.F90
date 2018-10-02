! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIMST64              &
&           (KREP, KNUMER, LDIMST)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
LOGICAL                LDIMST                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIMST_MT64                       &
&           (LFI, KREP, KNUMER, LDIMST)

END SUBROUTINE LFIMST64

SUBROUTINE LFIMST                &
&           (KREP, KNUMER, LDIMST)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
LOGICAL                LDIMST                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIMST_MT                        &
&           (LFI, KREP, KNUMER, LDIMST)

END SUBROUTINE LFIMST

SUBROUTINE LFIMST_MT                  &
&           (LFI, KREP, KNUMER, LDIMST)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
LOGICAL                LDIMST                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFIMST_MT64                       &
&           (LFI, IREP, INUMER, LDIMST)

KREP       = INT (      IREP, JPLIKM)

END SUBROUTINE LFIMST_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF LDIMST        IN    
