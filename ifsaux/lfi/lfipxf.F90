! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIPXF64                                      &
&           (KREP, KNUMER, KNUMEX, CDCFGX, KLAREX, KXCNEX, &
&           KFACEX, KNUTRA, CDNOMA, KLONG)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKB)  KREP                                   !   OUT
INTEGER (KIND=JPLIKB)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  KNUMEX                                 ! IN   
CHARACTER (LEN=*)      CDCFGX                                 ! IN   
INTEGER (KIND=JPLIKB)  KLAREX                                 ! IN   
INTEGER (KIND=JPLIKB)  KXCNEX                                 ! IN   
INTEGER (KIND=JPLIKB)  KFACEX                                 ! IN   
INTEGER (KIND=JPLIKB)  KNUTRA                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 !   OUT
INTEGER (KIND=JPLIKB)  KLONG                                  !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIPXF_MT64                                               &
&           (LFI, KREP, KNUMER, KNUMEX, CDCFGX, KLAREX, KXCNEX, &
&           KFACEX, KNUTRA, CDNOMA, KLONG)

END SUBROUTINE LFIPXF64

SUBROUTINE LFIPXF                                        &
&           (KREP, KNUMER, KNUMEX, CDCFGX, KLAREX, KXCNEX, &
&           KFACEX, KNUTRA, CDNOMA, KLONG)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KNUMEX                                 ! IN   
CHARACTER (LEN=*)      CDCFGX                                 ! IN   
INTEGER (KIND=JPLIKM)  KLAREX                                 ! IN   
INTEGER (KIND=JPLIKM)  KXCNEX                                 ! IN   
INTEGER (KIND=JPLIKM)  KFACEX                                 ! IN   
INTEGER (KIND=JPLIKM)  KNUTRA                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 !   OUT
INTEGER (KIND=JPLIKM)  KLONG                                  !   OUT

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIPXF_MT                                                &
&           (LFI, KREP, KNUMER, KNUMEX, CDCFGX, KLAREX, KXCNEX, &
&           KFACEX, KNUTRA, CDNOMA, KLONG)

END SUBROUTINE LFIPXF

SUBROUTINE LFIPXF_MT                                          &
&           (LFI, KREP, KNUMER, KNUMEX, CDCFGX, KLAREX, KXCNEX, &
&           KFACEX, KNUTRA, CDNOMA, KLONG)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
INTEGER (KIND=JPLIKM)  KREP                                   !   OUT
INTEGER (KIND=JPLIKM)  KNUMER                                 ! IN   
INTEGER (KIND=JPLIKM)  KNUMEX                                 ! IN   
CHARACTER (LEN=*)      CDCFGX                                 ! IN   
INTEGER (KIND=JPLIKM)  KLAREX                                 ! IN   
INTEGER (KIND=JPLIKM)  KXCNEX                                 ! IN   
INTEGER (KIND=JPLIKM)  KFACEX                                 ! IN   
INTEGER (KIND=JPLIKM)  KNUTRA                                 ! IN   
CHARACTER (LEN=*)      CDNOMA                                 !   OUT
INTEGER (KIND=JPLIKM)  KLONG                                  !   OUT
! Local integers
INTEGER (KIND=JPLIKB)  IREP                                   !   OUT
INTEGER (KIND=JPLIKB)  INUMER                                 ! IN   
INTEGER (KIND=JPLIKB)  INUMEX                                 ! IN   
INTEGER (KIND=JPLIKB)  ILAREX                                 ! IN   
INTEGER (KIND=JPLIKB)  IXCNEX                                 ! IN   
INTEGER (KIND=JPLIKB)  IFACEX                                 ! IN   
INTEGER (KIND=JPLIKB)  INUTRA                                 ! IN   
INTEGER (KIND=JPLIKB)  ILONG                                  !   OUT
! Convert arguments

INUMER     = INT (    KNUMER, JPLIKB)
INUMEX     = INT (    KNUMEX, JPLIKB)
ILAREX     = INT (    KLAREX, JPLIKB)
IXCNEX     = INT (    KXCNEX, JPLIKB)
IFACEX     = INT (    KFACEX, JPLIKB)
INUTRA     = INT (    KNUTRA, JPLIKB)

CALL LFIPXF_MT64                                               &
&           (LFI, IREP, INUMER, INUMEX, CDCFGX, ILAREX, IXCNEX, &
&           IFACEX, INUTRA, CDNOMA, ILONG)

KREP       = INT (      IREP, JPLIKM)
KLONG      = INT (     ILONG, JPLIKM)

END SUBROUTINE LFIPXF_MT

!INTF KREP            OUT 
!INTF KNUMER        IN    
!INTF KNUMEX        IN    
!INTF CDCFGX        IN    
!INTF KLAREX        IN    
!INTF KXCNEX        IN    
!INTF KFACEX        IN    
!INTF KNUTRA        IN    
!INTF CDNOMA          OUT 
!INTF KLONG           OUT 
