! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFILED64                                          &
&           (KREP, KRANG, KTAB, KLONG, KRGPIM, KPOSEX, KRETIN)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KRANG                                  ! IN   
INTEGER (KIND=JPLIKB)  KLONG                                  ! IN   
INTEGER (KIND=JPLIKB)  KTAB       (KLONG)                     ! IN   
INTEGER (KIND=JPLIKB)  KRGPIM                                 ! IN   
INTEGER (KIND=JPLIKB)  KPOSEX                                 ! IN   
INTEGER (KIND=JPLIKB)  KRETIN                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFILED_FORT                                          &
&           (LFI, KREP, KRANG, KTAB, KLONG, KRGPIM, KPOSEX, &
&           KRETIN)

END SUBROUTINE LFILED64

SUBROUTINE LFILED                                            &
&           (KREP, KRANG, KTAB, KLONG, KRGPIM, KPOSEX, KRETIN)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KRANG                                  ! IN   
INTEGER (KIND=JPLIKM)  KLONG                                  ! IN   
INTEGER (KIND=JPLIKB)  KTAB       (KLONG)                     ! IN   
INTEGER (KIND=JPLIKM)  KRGPIM                                 ! IN   
INTEGER (KIND=JPLIKM)  KPOSEX                                 ! IN   
INTEGER (KIND=JPLIKM)  KRETIN                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFILED_MT                                            &
&           (LFI, KREP, KRANG, KTAB, KLONG, KRGPIM, KPOSEX, &
&           KRETIN)

END SUBROUTINE LFILED

SUBROUTINE LFILED_MT                                      &
&           (LFI, KREP, KRANG, KTAB, KLONG, KRGPIM, KPOSEX, &
&           KRETIN)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KRANG                                  ! IN   
INTEGER (KIND=JPLIKM)  KLONG                                  ! IN   
INTEGER (KIND=JPLIKB)  KTAB       (KLONG)                     ! IN   
INTEGER (KIND=JPLIKM)  KRGPIM                                 ! IN   
INTEGER (KIND=JPLIKM)  KPOSEX                                 ! IN   
INTEGER (KIND=JPLIKM)  KRETIN                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  IRANG                                  ! IN   
INTEGER (KIND=JPLIKB)  ILONG                                  ! IN   
INTEGER (KIND=JPLIKB)  IRGPIM                                 ! IN   
INTEGER (KIND=JPLIKB)  IPOSEX                                 ! IN   
INTEGER (KIND=JPLIKB)  IRETIN                                 !   OUT
! Convert arguments

IRANG      = INT (     KRANG, JPLIKB)
ILONG      = INT (     KLONG, JPLIKB)
IRGPIM     = INT (    KRGPIM, JPLIKB)
IPOSEX     = INT (    KPOSEX, JPLIKB)

CALL LFILED_FORT                                          &
&           (LFI, IREP, IRANG, KTAB, ILONG, IRGPIM, IPOSEX, &
&           IRETIN)

KREP       = INT (      IREP, JPLIKM)
KRETIN     = INT (    IRETIN, JPLIKM)

END SUBROUTINE LFILED_MT

!INTF KREP            OUT                                                              
!INTF KRANG         IN                                                                 
!INTF KTAB          IN    DIMS=KLONG                     KIND=JPLIKB                   
!INTF KLONG         IN                                                                 
!INTF KRGPIM        IN                                                                 
!INTF KPOSEX        IN                                                                 
!INTF KRETIN          OUT                                                              
