! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIDST64                            &
&           (KREP, KRANG, KRANIE, CDSTRU, KLONG)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KRANG                                  ! IN   
INTEGER (KIND=JPLIKB)  KRANIE                                 ! IN   
CHARACTER (LEN=*)      CDSTRU                                 ! IN   
INTEGER (KIND=JPLIKB)  KLONG                                  ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIDST_FORT                                    &
&           (LFI, KREP, KRANG, KRANIE, CDSTRU, KLONG)

END SUBROUTINE LFIDST64

SUBROUTINE LFIDST                              &
&           (KREP, KRANG, KRANIE, CDSTRU, KLONG)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KRANG                                  ! IN   
INTEGER (KIND=JPLIKM)  KRANIE                                 ! IN   
CHARACTER (LEN=*)      CDSTRU                                 ! IN   
INTEGER (KIND=JPLIKM)  KLONG                                  ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIDST_MT                                      &
&           (LFI, KREP, KRANG, KRANIE, CDSTRU, KLONG)

END SUBROUTINE LFIDST

SUBROUTINE LFIDST_MT                                &
&           (LFI, KREP, KRANG, KRANIE, CDSTRU, KLONG)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KRANG                                  ! IN   
INTEGER (KIND=JPLIKM)  KRANIE                                 ! IN   
CHARACTER (LEN=*)      CDSTRU                                 ! IN   
INTEGER (KIND=JPLIKM)  KLONG                                  ! IN   
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  IRANG                                  ! IN   
INTEGER (KIND=JPLIKB)  IRANIE                                 ! IN   
INTEGER (KIND=JPLIKB)  ILONG                                  ! IN   
! Convert arguments

IRANG      = INT (     KRANG, JPLIKB)
IRANIE     = INT (    KRANIE, JPLIKB)
ILONG      = INT (     KLONG, JPLIKB)

CALL LFIDST_FORT                                    &
&           (LFI, IREP, IRANG, IRANIE, CDSTRU, ILONG)

KREP       = INT (      IREP, JPLIKM)

END SUBROUTINE LFIDST_MT

!INTF KREP            OUT 
!INTF KRANG         IN    
!INTF KRANIE        IN    
!INTF CDSTRU        IN    
!INTF KLONG         IN    
