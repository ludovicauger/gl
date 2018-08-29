! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIPXA64                                      &
&           (KREP, KNUMER, CDNOMA, CDSTRU, CDSUIV, KLSUIV)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 ! IN   
CHARACTER (LEN=*)      CDSTRU                                 ! IN   
CHARACTER (LEN=*)      CDSUIV                                 !   OUT
INTEGER (KIND=JPLIKB)  KLSUIV                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIPXA_MT64                                               &
&           (LFI, KREP, KNUMER, CDNOMA, CDSTRU, CDSUIV, KLSUIV)

END SUBROUTINE LFIPXA64

SUBROUTINE LFIPXA                                        &
&           (KREP, KNUMER, CDNOMA, CDSTRU, CDSUIV, KLSUIV)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 ! IN   
CHARACTER (LEN=*)      CDSTRU                                 ! IN   
CHARACTER (LEN=*)      CDSUIV                                 !   OUT
INTEGER (KIND=JPLIKM)  KLSUIV                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIPXA_MT                                                &
&           (LFI, KREP, KNUMER, CDNOMA, CDSTRU, CDSUIV, KLSUIV)

END SUBROUTINE LFIPXA

SUBROUTINE LFIPXA_MT                                          &
&           (LFI, KREP, KNUMER, CDNOMA, CDSTRU, CDSUIV, KLSUIV)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 ! IN   
CHARACTER (LEN=*)      CDSTRU                                 ! IN   
CHARACTER (LEN=*)      CDSUIV                                 !   OUT
INTEGER (KIND=JPLIKM)  KLSUIV                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  ILSUIV                                 !   OUT
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFIPXA_MT64                                               &
&           (LFI, IREP, INUMER, CDNOMA, CDSTRU, CDSUIV, ILSUIV)

KREP       = INT (      IREP, JPLIKM)
KLSUIV     = INT (    ILSUIV, JPLIKM)

END SUBROUTINE LFIPXA_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF CDNOMA        IN    
!INTF CDSTRU        IN    
!INTF CDSUIV          OUT 
!INTF KLSUIV          OUT 
