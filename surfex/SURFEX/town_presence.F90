!     #########
SUBROUTINE TOWN_PRESENCE(HFILETYPE,OTEB)
!     #################################################################################
!
USE MODI_READ_SURF
USE MODI_INIT_IO_SURF_n
USE MODI_END_IO_SURF_n
USE MODI_SET_SURFEX_FILEIN
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HFILETYPE ! type of input file
LOGICAL,            INTENT(OUT) :: OTEB      ! TRUE if TEB data exist in the file
!
!*      0.2    declarations of local variables
!
INTEGER           :: IRESP     ! reading return code
CHARACTER(LEN=6)  :: YTOWN     ! scheme for towns in input file
INTEGER           :: IDIM_TOWN ! number of TEB points in input file
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------------
!
!*      1.     reads if TEB fields exist in the input file
!              -------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('TOWN_PRESENCE',0,ZHOOK_HANDLE)
CALL END_IO_SURF_n(HFILETYPE)
CALL SET_SURFEX_FILEIN(HFILETYPE,'PGD ') ! change input file name to pgd name
CALL INIT_IO_SURF_n(HFILETYPE,'TOWN  ','TEB   ','READ ')
!

CALL READ_SURF(HFILETYPE,'TOWN',YTOWN,IRESP)
CALL READ_SURF(HFILETYPE,'DIM_TOWN',IDIM_TOWN,IRESP)
!
CALL END_IO_SURF_n(HFILETYPE)
CALL SET_SURFEX_FILEIN(HFILETYPE,'PREP')
CALL INIT_IO_SURF_n(HFILETYPE,'TOWN  ','TEB   ','READ ')
!
OTEB = (YTOWN=='TEB   ') .AND. (IDIM_TOWN > 0)
IF (LHOOK) CALL DR_HOOK('TOWN_PRESENCE',1,ZHOOK_HANDLE)
!
!---------------------------------------------------------------------------------------
!
END SUBROUTINE TOWN_PRESENCE
