MODULE MODI_READ_NAMELISTS_GARDEN_n
!
INTERFACE
!
        SUBROUTINE READ_NAMELISTS_GARDEN_n(HPROGRAM,HINIT)
                CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM    ! program calling surf. schemes
                CHARACTER(LEN=3),   INTENT(IN)  :: HINIT     ! choice of fields to initialize
        END SUBROUTINE READ_NAMELISTS_GARDEN_n
!
END INTERFACE
!
END MODULE MODI_READ_NAMELISTS_GARDEN_n
!
!     #######################################################
SUBROUTINE READ_NAMELISTS_GARDEN_n(HPROGRAM, HINIT)
!     #######################################################
!
!------------------------------------
!
USE MODN_TEB_GARDEN_n   
!
USE MODI_DEFAULT_ISBA
USE MODI_READ_DEFAULT_TEB_GARDEN_n
USE MODI_READ_TEB_GARDEN_CONF_n
!
USE MODI_READ_NAMELIST_PREP_GARDEN_n
!
!------------------------------------
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=3),   INTENT(IN)  :: HINIT     ! choice of fields to initialize
!
REAL                              :: ZTSTEP
REAL                              :: ZOUT_TSTEP
!
CHARACTER(LEN=3)                  :: HRAIN 
LOGICAL                           :: OCANOPY_DRAG
LOGICAL                           :: OGLACIER
LOGICAL                           :: OTRIP
LOGICAL                           :: OFLOOD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

                       
IF (LHOOK) CALL DR_HOOK('MODI_READ_NAMELISTS_GARDEN_N:READ_NAMELISTS_GARDEN_N',0,ZHOOK_HANDLE)
CALL DEFAULT_ISBA(ZTSTEP, ZOUT_TSTEP,                          &
                    CROUGH,CRUNOFF,CALBEDO,CSCOND,              &
                    CC1DRY, CSOILFRZ, CDIFSFCOND, CSNOWRES,     &
                    CCPSURF, XCGMAX, CKSAT, CTOPREG,            &
                    HRAIN, CHORT, OFLOOD, OTRIP , OGLACIER,     &
                    OCANOPY_DRAG                                )     

CALL READ_DEFAULT_TEB_GARDEN_n(HPROGRAM)

CALL READ_TEB_GARDEN_CONF_n(HPROGRAM)

IF (HINIT=='PRE') CALL READ_NAMELIST_PREP_GARDEN_n(HPROGRAM)
IF (LHOOK) CALL DR_HOOK('MODI_READ_NAMELISTS_GARDEN_N:READ_NAMELISTS_GARDEN_N',1,ZHOOK_HANDLE)
               

END SUBROUTINE READ_NAMELISTS_GARDEN_n
