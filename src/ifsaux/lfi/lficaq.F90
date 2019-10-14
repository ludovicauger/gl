! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFICAQ64                             &
&           (KREP, KRANG, KRGPIM, KARTEX, KRETIN)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KRANG                                  ! IN   
INTEGER (KIND=JPLIKB)  KRGPIM                                 !   OUT
INTEGER (KIND=JPLIKB)  KARTEX                                 !   OUT
INTEGER (KIND=JPLIKB)  KRETIN                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFICAQ_FORT                                     &
&           (LFI, KREP, KRANG, KRGPIM, KARTEX, KRETIN)

END SUBROUTINE LFICAQ64

SUBROUTINE LFICAQ                               &
&           (KREP, KRANG, KRGPIM, KARTEX, KRETIN)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KRANG                                  ! IN   
INTEGER (KIND=JPLIKM)  KRGPIM                                 !   OUT
INTEGER (KIND=JPLIKM)  KARTEX                                 !   OUT
INTEGER (KIND=JPLIKM)  KRETIN                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFICAQ_MT                                       &
&           (LFI, KREP, KRANG, KRGPIM, KARTEX, KRETIN)

END SUBROUTINE LFICAQ

SUBROUTINE LFICAQ_MT                                 &
&           (LFI, KREP, KRANG, KRGPIM, KARTEX, KRETIN)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KRANG                                  ! IN   
INTEGER (KIND=JPLIKM)  KRGPIM                                 !   OUT
INTEGER (KIND=JPLIKM)  KARTEX                                 !   OUT
INTEGER (KIND=JPLIKM)  KRETIN                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  IRANG                                  ! IN   
INTEGER (KIND=JPLIKB)  IRGPIM                                 !   OUT
INTEGER (KIND=JPLIKB)  IARTEX                                 !   OUT
INTEGER (KIND=JPLIKB)  IRETIN                                 !   OUT
! Convert arguments

IRANG      = INT (     KRANG, JPLIKB)

CALL LFICAQ_FORT                                     &
&           (LFI, IREP, IRANG, IRGPIM, IARTEX, IRETIN)

KREP       = INT (      IREP, JPLIKM)
KRGPIM     = INT (    IRGPIM, JPLIKM)
KARTEX     = INT (    IARTEX, JPLIKM)
KRETIN     = INT (    IRETIN, JPLIKM)

END SUBROUTINE LFICAQ_MT

!INTF KREP            OUT 
!INTF KRANG         IN    
!INTF KRGPIM          OUT 
!INTF KARTEX          OUT 
!INTF KRETIN          OUT 
