!####################
MODULE MODI_DIAG_MISC_TEB_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!####################
!
INTERFACE
!
       SUBROUTINE DIAG_MISC_TEB_n(PTSTEP, PDQS_TOWN,PQF_BLD,PQF_BLDWFR,PQF_TOWN,          &
                                  PFLX_BLD,PTI_BLD_EQ,PTI_BLDWFR,                         &
                                  PRN_ROAD, PH_ROAD, PLE_ROAD, PGFLUX_ROAD,               &
                                  PRN_WALL, PH_WALL, PGFLUX_WALL,                         &
                                  PRN_ROOF, PH_ROOF, PLE_ROOF, PGFLUX_ROOF,               &
                                  PRUNOFF                                                 )
!
       REAL,               INTENT(IN) :: PTSTEP        ! time step
       REAL, DIMENSION(:), INTENT(IN) :: PQF_BLD       ! domestic heating
       REAL, DIMENSION(:), INTENT(IN) :: PQF_BLDWFR    ! domestic heating
       REAL, DIMENSION(:), INTENT(IN) :: PFLX_BLD      !heat flx from bld !through its structure
       REAL, DIMENSION(:), INTENT(IN) :: PTI_BLD_EQ    ! inside bld T without heat
       REAL, DIMENSION(:), INTENT(IN) :: PTI_BLDWFR    ! inside bld T without heat
       REAL, DIMENSION(:), INTENT(IN) :: PQF_TOWN      ! total anthropogenic heat
       REAL, DIMENSION(:), INTENT(IN) :: PDQS_TOWN     ! storage inside town mat.
       REAL, DIMENSION(:), INTENT(IN) :: PRN_ROAD      ! net radiation for roads
       REAL, DIMENSION(:), INTENT(IN) :: PH_ROAD       ! sensible heat flux for roads
       REAL, DIMENSION(:), INTENT(IN) :: PLE_ROAD      ! latent heat flux for roads
       REAL, DIMENSION(:), INTENT(IN) :: PGFLUX_ROAD   ! storage flux for roads
       REAL, DIMENSION(:), INTENT(IN) :: PRN_WALL      ! net radiation for wall
       REAL, DIMENSION(:), INTENT(IN) :: PH_WALL       ! sensible heat flux for walls
       REAL, DIMENSION(:), INTENT(IN) :: PGFLUX_WALL   ! storage flux for walls
       REAL, DIMENSION(:), INTENT(IN) :: PRN_ROOF      ! net radiation for roofs
       REAL, DIMENSION(:), INTENT(IN) :: PH_ROOF       ! sensible heat flux for roofs
       REAL, DIMENSION(:), INTENT(IN) :: PLE_ROOF      ! latent heat flux for roofs
       REAL, DIMENSION(:), INTENT(IN) :: PGFLUX_ROOF   ! storage flux for roofs
       REAL, DIMENSION(:), INTENT(IN) :: PRUNOFF       ! runoff for town
       
!
       END SUBROUTINE DIAG_MISC_TEB_n

!
END INTERFACE
!
END MODULE MODI_DIAG_MISC_TEB_n
!     ###############################################################################
       SUBROUTINE DIAG_MISC_TEB_n(PTSTEP, PDQS_TOWN,PQF_BLD,PQF_BLDWFR,PQF_TOWN,          &
                                  PFLX_BLD,PTI_BLD_EQ,PTI_BLDWFR,                         &
                                  PRN_ROAD, PH_ROAD, PLE_ROAD, PGFLUX_ROAD,               &
                                  PRN_WALL, PH_WALL, PGFLUX_WALL,                         &
                                  PRN_ROOF, PH_ROOF, PLE_ROOF, PGFLUX_ROOF,               &
                                  PRUNOFF                                                 )
       USE PARKIND1, ONLY : JPRB
       USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################################################################
!
!!****  *DIAG_MISC-TEB_n * - additional diagnostics for TEB
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     P. Le Moigne 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2005
!!------------------------------------------------------------------
!
!
!
USE MODD_DIAG_MISC_TEB_n,    ONLY : XQF_BLD, XQF_TOWN, XDQS_TOWN,             &
                                    XFLX_BLD,XTI_BLD_EQ,XQF_BLDWFR,           &
                                    LSURF_MISC_BUDGET,LSURF_BUDGETC,          &
                                    XTI_BLDWFR,XRN_ROAD, XH_ROAD, XLE_ROAD,   &
                                    XGFLUX_ROAD, XRN_WALL, XH_WALL,           &
                                    XGFLUX_WALL, XRN_ROOF, XH_ROOF, XLE_ROOF, &
                                    XGFLUX_ROOF, XRUNOFF, XRUNOFFC
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
       REAL,               INTENT(IN) :: PTSTEP        ! time step
       REAL, DIMENSION(:), INTENT(IN) :: PQF_BLD       ! domestic heating
       REAL, DIMENSION(:), INTENT(IN) :: PQF_BLDWFR    ! domestic heating
       REAL, DIMENSION(:), INTENT(IN) :: PFLX_BLD      ! heat flux from bld
       REAL, DIMENSION(:), INTENT(IN) :: PTI_BLD_EQ    ! internal T without heating
       REAL, DIMENSION(:), INTENT(IN) :: PTI_BLDWFR    ! internal T without F/R
       REAL, DIMENSION(:), INTENT(IN) :: PQF_TOWN      ! total anthropogenic heat
       REAL, DIMENSION(:), INTENT(IN) :: PDQS_TOWN     ! storage inside town mat.
       REAL, DIMENSION(:), INTENT(IN) :: PRN_ROAD      ! net radiation for roads
       REAL, DIMENSION(:), INTENT(IN) :: PH_ROAD       ! sensible heat flux for roads
       REAL, DIMENSION(:), INTENT(IN) :: PLE_ROAD      ! latent heat flux for roads
       REAL, DIMENSION(:), INTENT(IN) :: PGFLUX_ROAD   ! storage flux for roads
       REAL, DIMENSION(:), INTENT(IN) :: PRN_WALL      ! net radiation for wall
       REAL, DIMENSION(:), INTENT(IN) :: PH_WALL       ! sensible heat flux for walls
       REAL, DIMENSION(:), INTENT(IN) :: PGFLUX_WALL   ! storage flux for walls
       REAL, DIMENSION(:), INTENT(IN) :: PRN_ROOF      ! net radiation for roofs
       REAL, DIMENSION(:), INTENT(IN) :: PH_ROOF       ! sensible heat flux for roofs
       REAL, DIMENSION(:), INTENT(IN) :: PLE_ROOF      ! latent heat flux for roofs
       REAL, DIMENSION(:), INTENT(IN) :: PGFLUX_ROOF   ! storage flux for roofs   
       REAL, DIMENSION(:), INTENT(IN) :: PRUNOFF       ! runoff for town    
!
!*      0.2    declarations of local variables
!
!
!-------------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DIAG_MISC_TEB_N',0,ZHOOK_HANDLE)
IF (LSURF_MISC_BUDGET) THEN
   XQF_BLD            =  PQF_BLD
   XQF_BLDWFR         =  PQF_BLDWFR
   XFLX_BLD           =  PFLX_BLD
   XTI_BLD_EQ         =  PTI_BLD_EQ
   XTI_BLDWFR         =  PTI_BLDWFR
   XQF_TOWN           =  PQF_TOWN
   XDQS_TOWN          =  PDQS_TOWN
   XRN_ROAD           = PRN_ROAD
   XH_ROAD            = PH_ROAD
   XLE_ROAD           = PLE_ROAD
   XGFLUX_ROAD        = PGFLUX_ROAD
   XRN_WALL           = PRN_WALL
   XH_WALL            = PH_WALL
   XGFLUX_WALL        = PGFLUX_WALL
   XRN_ROOF           = PRN_ROOF
   XH_ROOF            = PH_ROOF
   XLE_ROOF           = PLE_ROOF
   XGFLUX_ROOF        = PGFLUX_ROOF   
   XRUNOFF            = PRUNOFF
END IF
!
IF (LSURF_BUDGETC) THEN
   XRUNOFFC           = XRUNOFFC + PRUNOFF * PTSTEP
ENDIF
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DIAG_MISC_TEB_N',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_MISC_TEB_n
