!     #######################
      MODULE MODI_GET_LONLAT_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################
INTERFACE
      SUBROUTINE GET_LONLAT_n(HPROGRAM)
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM
!
END SUBROUTINE GET_LONLAT_n
!
END INTERFACE
END MODULE MODI_GET_LONLAT_n
!
!     ####################################
      SUBROUTINE GET_LONLAT_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ####################################
!
!!****  *GET_LONLAT_n* - routine to get some surface fields
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	P. Le Moigne   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    08/2008
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODI_GET_LUOUT
USE MODI_GET_COORD_n
USE MODI_GET_SURF_SIZE_n
USE MODI_WRITE_SURF
USE MODI_INIT_IO_SURF_n
USE MODI_END_IO_SURF_n
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: ILUOUT
!
INTEGER            :: IRET      
CHARACTER(LEN=100) :: YCOMMENT
!
INTEGER            :: INI      
REAL, DIMENSION(:), ALLOCATABLE :: ZLON, ZLAT
!
!-------------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_LONLAT_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!-------------------------------------------------------------------------------
!
CALL GET_SURF_SIZE_n('FULL', INI)
!
ALLOCATE(ZLON(INI))
ALLOCATE(ZLAT(INI))
!
CALL GET_COORD_n(HPROGRAM,INI,ZLON,ZLAT)      
!
CALL IO_BUFF_CLEAN_n
CALL INIT_IO_SURF_n(HPROGRAM,'FULL  ','SURF  ','WRITE')
!
YCOMMENT='XLON'
CALL WRITE_SURF(HPROGRAM,'XLON',ZLON(:),IRET,HCOMMENT=YCOMMENT)
!
YCOMMENT='XLAT'
CALL WRITE_SURF(HPROGRAM,'XLAT',ZLAT(:),IRET,HCOMMENT=YCOMMENT)
!
CALL END_IO_SURF_n(HPROGRAM)
!
!==============================================================================
!
IF (LHOOK) CALL DR_HOOK('GET_LONLAT_N',1,ZHOOK_HANDLE)
END SUBROUTINE GET_LONLAT_n
