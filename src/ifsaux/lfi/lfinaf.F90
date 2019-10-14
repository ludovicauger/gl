! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFINAF64                                      &
&           (KREP, KNUMER, KNALDO, KNTROU, KNARES, KNAMAX)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                  LFICOM_DEFAULT_INIT,   &
&                  NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  KNALDO                                 !   OUT
INTEGER (KIND=JPLIKB)  KNTROU                                 !   OUT
INTEGER (KIND=JPLIKB)  KNARES                                 !   OUT
INTEGER (KIND=JPLIKB)  KNAMAX                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFINAF_MT64                                               &
&           (LFI, KREP, KNUMER, KNALDO, KNTROU, KNARES, KNAMAX)

END SUBROUTINE LFINAF64

SUBROUTINE LFINAF                                        &
&           (KREP, KNUMER, KNALDO, KNTROU, KNARES, KNAMAX)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                  LFICOM_DEFAULT_INIT,   &
&                  NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KNALDO                                 !   OUT
INTEGER (KIND=JPLIKM)  KNTROU                                 !   OUT
INTEGER (KIND=JPLIKM)  KNARES                                 !   OUT
INTEGER (KIND=JPLIKM)  KNAMAX                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFINAF_MT                                                &
&           (LFI, KREP, KNUMER, KNALDO, KNTROU, KNARES, KNAMAX)

END SUBROUTINE LFINAF

SUBROUTINE LFINAF_MT                                          &
&           (LFI, KREP, KNUMER, KNALDO, KNTROU, KNARES, KNAMAX)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KNALDO                                 !   OUT
INTEGER (KIND=JPLIKM)  KNTROU                                 !   OUT
INTEGER (KIND=JPLIKM)  KNARES                                 !   OUT
INTEGER (KIND=JPLIKM)  KNAMAX                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  INALDO                                 !   OUT
INTEGER (KIND=JPLIKB)  INTROU                                 !   OUT
INTEGER (KIND=JPLIKB)  INARES                                 !   OUT
INTEGER (KIND=JPLIKB)  INAMAX                                 !   OUT
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFINAF_MT64                                               &
&           (LFI, IREP, INUMER, INALDO, INTROU, INARES, INAMAX)

KREP       = INT (      IREP, JPLIKM)
KNALDO     = INT (    INALDO, JPLIKM)
KNTROU     = INT (    INTROU, JPLIKM)
KNARES     = INT (    INARES, JPLIKM)
KNAMAX     = INT (    INAMAX, JPLIKM)

END SUBROUTINE LFINAF_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF KNALDO          OUT 
!INTF KNTROU          OUT 
!INTF KNARES          OUT 
!INTF KNAMAX          OUT 
