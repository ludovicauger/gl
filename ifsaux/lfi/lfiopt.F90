! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIOPT64                                      &
&           (KREP, KNUMER, LDNOMM, CDNOMF, CDSTTO, LDERFA, &
&           LDIMST, KNIMES)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
LOGICAL                LDNOMM                                 !   OUT
CHARACTER (LEN=*)      CDNOMF                                 !   OUT
CHARACTER (LEN=*)      CDSTTO                                 !   OUT
LOGICAL                LDERFA                                 !   OUT
LOGICAL                LDIMST                                 !   OUT
INTEGER (KIND=JPLIKB)  KNIMES                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOPT_MT64                                               &
&           (LFI, KREP, KNUMER, LDNOMM, CDNOMF, CDSTTO, LDERFA, &
&           LDIMST, KNIMES)

END SUBROUTINE LFIOPT64

SUBROUTINE LFIOPT                                        &
&           (KREP, KNUMER, LDNOMM, CDNOMF, CDSTTO, LDERFA, &
&           LDIMST, KNIMES)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
LOGICAL                LDNOMM                                 !   OUT
CHARACTER (LEN=*)      CDNOMF                                 !   OUT
CHARACTER (LEN=*)      CDSTTO                                 !   OUT
LOGICAL                LDERFA                                 !   OUT
LOGICAL                LDIMST                                 !   OUT
INTEGER (KIND=JPLIKM)  KNIMES                                 !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIOPT_MT                                                &
&           (LFI, KREP, KNUMER, LDNOMM, CDNOMF, CDSTTO, LDERFA, &
&           LDIMST, KNIMES)

END SUBROUTINE LFIOPT

SUBROUTINE LFIOPT_MT                                          &
&           (LFI, KREP, KNUMER, LDNOMM, CDNOMF, CDSTTO, LDERFA, &
&           LDIMST, KNIMES)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
LOGICAL                LDNOMM                                 !   OUT
CHARACTER (LEN=*)      CDNOMF                                 !   OUT
CHARACTER (LEN=*)      CDSTTO                                 !   OUT
LOGICAL                LDERFA                                 !   OUT
LOGICAL                LDIMST                                 !   OUT
INTEGER (KIND=JPLIKM)  KNIMES                                 !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  INIMES                                 !   OUT
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)

CALL LFIOPT_MT64                                               &
&           (LFI, IREP, INUMER, LDNOMM, CDNOMF, CDSTTO, LDERFA, &
&           LDIMST, INIMES)

KREP       = INT (      IREP, JPLIKM)
KNIMES     = INT (    INIMES, JPLIKM)

END SUBROUTINE LFIOPT_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF LDNOMM          OUT 
!INTF CDNOMF          OUT 
!INTF CDSTTO          OUT 
!INTF LDERFA          OUT 
!INTF LDIMST          OUT 
!INTF KNIMES          OUT 
