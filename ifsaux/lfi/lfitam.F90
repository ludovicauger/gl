! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFITAM64                      &
&           (KREP, KNUMER, LDTAML, LDTAME)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
LOGICAL                LDTAML                                 ! IN   
LOGICAL                LDTAME                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFITAM_MT64                               &
&           (LFI, KREP, KNUMER, LDTAML, LDTAME)

END SUBROUTINE LFITAM64

SUBROUTINE LFITAM                        &
&           (KREP, KNUMER, LDTAML, LDTAME)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
LOGICAL                LDTAML                                 ! IN   
LOGICAL                LDTAME                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFITAM_MT                                &
&           (LFI, KREP, KNUMER, LDTAML, LDTAME)

END SUBROUTINE LFITAM

SUBROUTINE LFITAM_MT                          &
&           (LFI, KREP, KNUMER, LDTAML, LDTAME)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
LOGICAL                LDTAML                                 ! IN   
LOGICAL                LDTAME                                 ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFITAM_MT64                               &
&           (LFI, IREP, INUMER, LDTAML, LDTAME)

KREP       = INT (      IREP, JPLIKM)

END SUBROUTINE LFITAM_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF LDTAML        IN    
!INTF LDTAME        IN    
