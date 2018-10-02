! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFICHI64                    &
&           (KREP, CDSTRU, KVAL, KPOSC2)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
CHARACTER (LEN=*)      CDSTRU                                 ! IN   
INTEGER (KIND=JPLIKB)  KVAL                                   !   OUT
INTEGER (KIND=JPLIKB)  KPOSC2                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFICHI_FORT                            &
&           (LFI, KREP, CDSTRU, KVAL, KPOSC2)

END SUBROUTINE LFICHI64

SUBROUTINE LFICHI                      &
&           (KREP, CDSTRU, KVAL, KPOSC2)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
CHARACTER (LEN=*)      CDSTRU                                 ! IN   
INTEGER (KIND=JPLIKM)  KVAL                                   !   OUT
INTEGER (KIND=JPLIKM)  KPOSC2                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFICHI_MT                              &
&           (LFI, KREP, CDSTRU, KVAL, KPOSC2)

END SUBROUTINE LFICHI

SUBROUTINE LFICHI_MT                        &
&           (LFI, KREP, CDSTRU, KVAL, KPOSC2)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
CHARACTER (LEN=*)      CDSTRU                                 ! IN   
INTEGER (KIND=JPLIKM)  KVAL                                   !   OUT
INTEGER (KIND=JPLIKM)  KPOSC2                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  IVAL                                   !   OUT
INTEGER (KIND=JPLIKB)  IPOSC2                                 !   OUT
! Convert arguments


CALL LFICHI_FORT                            &
&           (LFI, IREP, CDSTRU, IVAL, IPOSC2)

KREP       = INT (      IREP, JPLIKM)
KVAL       = INT (      IVAL, JPLIKM)
KPOSC2     = INT (    IPOSC2, JPLIKM)

END SUBROUTINE LFICHI_MT

!INTF KREP            OUT 
!INTF CDSTRU        IN    
!INTF KVAL            OUT 
!INTF KPOSC2          OUT 
