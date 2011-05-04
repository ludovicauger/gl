!     ###########################################################
      SUBROUTINE PGD_SURF_ATM(HPROGRAM,HFILE,HFILETYPE,OGRID,OZS)
!     ###########################################################
!!
!!    PURPOSE
!!    -------
!!   This program prepares the physiographic data fields.
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson                   Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original     13/10/03
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_SURF_CONF,       ONLY : CPROGNAME
USE MODD_PGD_GRID,        ONLY : LLATLONMASK
USE MODD_SURF_ATM_GRID_n, ONLY : CGRID, XGRID_PAR, NGRID_PAR
USE MODD_SURF_ATM_n,      ONLY : CNATURE, CSEA, CWATER, CTOWN,   &
                                  XSEA, XWATER,                   &
                                  NDIM_NATURE, NDIM_SEA,          &
                                  NDIM_TOWN,NDIM_WATER,           &
                                  LECOCLIMAP, LWATER_TO_NATURE,   &
                                  LTOWN_TO_ROCK, LGARDEN  
USE MODD_CH_SURF_n,       ONLY : LCH_EMIS, LRW_CH_EMIS
!
USE MODI_READ_NAM_WRITE_COVER_TEX
USE MODI_READ_PGD_ARRANGE_COVER
USE MODI_READ_PGD_COVER_GARDEN
USE MODI_PGD_GRID
USE MODI_PGD_GRID_IO_INIT
USE MODI_LATLONMASK
USE MODI_READ_PGD_SCHEMES
USE MODI_PGD_FRAC
USE MODI_PGD_COVER
USE MODI_PGD_OROGRAPHY
USE MODI_PGD_NATURE
USE MODI_PGD_TOWN
USE MODI_PGD_INLAND_WATER
USE MODI_PGD_SEA
USE MODI_PGD_DUMMY
USE MODI_PGD_CHEMISTRY
USE MODI_WRITE_COVER_TEX_START
USE MODI_WRITE_COVER_TEX_END
USE MODI_PGD_GAUSS_INDEX
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of dummy arguments
!            ------------------------------
!
CHARACTER(LEN=6),     INTENT(IN)  :: HPROGRAM ! program calling
CHARACTER(LEN=28),    INTENT(IN)  :: HFILE    ! atmospheric file name
CHARACTER(LEN=6),     INTENT(IN)  :: HFILETYPE! atmospheric file type
LOGICAL,              INTENT(IN)  :: OGRID    ! .true. if grid is imposed by atm. model
LOGICAL,              INTENT(IN)  :: OZS      ! .true. if orography is imposed by atm. model
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
!------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PGD_SURF_ATM',0,ZHOOK_HANDLE)
CPROGNAME=HPROGRAM
!
!*    1.      Set default constant values 
!             ---------------------------
!
CALL SURF_VERSION
!
CALL INI_CSTS
!
CALL READ_PGD_ARRANGE_COVER(HPROGRAM,LWATER_TO_NATURE,LTOWN_TO_ROCK)
!
CALL READ_PGD_COVER_GARDEN(HPROGRAM,LGARDEN)
!
CALL READ_NAM_WRITE_COVER_TEX
!
CALL INI_DATA_COVER(HPROGRAM)
!
CALL WRITE_COVER_TEX_START(HPROGRAM)
CALL WRITE_COVER_TEX_COVER
!-------------------------------------------------------------------------------
!
!*    2.      Initialisation of output grid and schemes
!             -----------------------------------------
!
!*    2.1     Grid
CALL PGD_GRID        (HPROGRAM,HFILE,HFILETYPE,OGRID,CGRID,NGRID_PAR,XGRID_PAR)
! 
!*    2.2     Additional actions for I/O
CALL PGD_GRID_IO_INIT(HPROGRAM)
!
!*    2.3     mask to limit the number of input data to read
CALL LATLONMASK      (CGRID,NGRID_PAR,XGRID_PAR,LLATLONMASK)
!
!*    2.4     surface schemes
CALL READ_PGD_SCHEMES(HPROGRAM,CNATURE,CSEA,CTOWN,CWATER)
!
!*    2.5     gaussien grid mesh index
!
IF(CGRID=='GAUSS')THEN
  CALL PGD_GAUSS_INDEX(HPROGRAM,OZS)
ENDIF
!
!-------------------------------------------------------------------------------
!
!*    3.      surface cover
!             -------------
!
CALL PGD_FRAC(HPROGRAM,LECOCLIMAP)
IF (LECOCLIMAP) CALL PGD_COVER(HPROGRAM)
!
!-------------------------------------------------------------------------------
!
!*    4.      Orography
!             ---------
!
CALL PGD_OROGRAPHY(HPROGRAM,XSEA,XWATER,HFILE,HFILETYPE,OZS)
!
!_______________________________________________________________________________
!
!*    5.      Additionnal fields for nature scheme
!             ------------------------------------
!
IF (NDIM_NATURE>0)                                 &
 CALL PGD_NATURE(HPROGRAM,LECOCLIMAP) 
!_______________________________________________________________________________
!
!*    6.      Additionnal fields for town scheme
!             ----------------------------------
!
IF (NDIM_TOWN>0)                                 &
 CALL PGD_TOWN(HPROGRAM,LECOCLIMAP,LGARDEN) 
!_______________________________________________________________________________
!
!*    7.      Additionnal fields for inland water scheme
!             ------------------------------------------
!
IF (NDIM_WATER>0)                                 &
 CALL PGD_INLAND_WATER(HPROGRAM)  
!_______________________________________________________________________________
!
!*    8.      Additionnal fields for sea scheme
!             ---------------------------------
!
IF (NDIM_SEA>0)                                 &
 CALL PGD_SEA(HPROGRAM) 
!
!_______________________________________________________________________________
!
!*    9.      Dummy fields
!             ------------
!
CALL PGD_DUMMY(HPROGRAM)
!_______________________________________________________________________________
!
!*   10.      Chemical Emission fields
!             ------------------------
!
CALL PGD_CHEMISTRY(HPROGRAM,LCH_EMIS)
LRW_CH_EMIS = .FALSE.
!_______________________________________________________________________________
!
!*   11.     Writing in cover latex file
!            ---------------------------
!
CALL WRITE_COVER_TEX_END(HPROGRAM)
IF (LHOOK) CALL DR_HOOK('PGD_SURF_ATM',1,ZHOOK_HANDLE)
!_______________________________________________________________________________
!
END SUBROUTINE PGD_SURF_ATM
