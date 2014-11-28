!     #################################################################################
SUBROUTINE DEALLOC_FLAKE_n
!     #################################################################################
!
!!****  *DEALLOC_FLAKE_n * - Deallocate all arrays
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
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      P. Marguinaud10/2014, Free and nullify fields
!!------------------------------------------------------------------
!

!
USE MODD_FLAKE_n,      ONLY : LCOVER          , XCOVER        , &
                                XZS           , XEMIS         , &
                                XWATER_DEPTH  , XWATER_FETCH  , &
                                XT_BS         , XDEPTH_BS     , &
                                XCORIO        , XDIR_ALB      , &
                                XSCA_ALB      , XICE_ALB      , &
                                XSNOW_ALB     , XEXTCOEF_WATER, &
                                XEXTCOEF_ICE  , XEXTCOEF_SNOW , &
                                XT_SNOW       , XT_ICE        , &
                                XT_MNW        , XT_WML        , &
                                XT_BOT        , XT_B1         , &
                                XCT           , XH_SNOW       , &
                                XH_ICE        , XH_ML         , &
                                XH_B1         , XTS             
USE MODD_FLAKE_GRID_n, ONLY : XGRID_PAR, XLAT, XLON, XMESH_SIZE
USE MODD_CH_WATFLUX_n,   ONLY : XDEP, CCH_NAMES, CSV


!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!*      0.2    declarations of local variables
!
!-------------------------------------------------------------------------------------
!

#define FREE(x) IF (ASSOCIATED (x)) THEN; DEALLOCATE (x); NULLIFY (x); ENDIF; IERR
INTEGER :: IERR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('DEALLOC_FLAKE_N',0,ZHOOK_HANDLE)
FREE(LCOVER ) = 0
FREE(XCOVER ) = 0
FREE(XZS    ) = 0
FREE(XEMIS         ) = 0
FREE(XWATER_DEPTH  ) = 0
FREE(XWATER_FETCH  ) = 0
FREE(XT_BS         ) = 0
FREE(XDEPTH_BS     ) = 0
FREE(XCORIO        ) = 0
FREE(XDIR_ALB      ) = 0
FREE(XSCA_ALB      ) = 0
FREE(XICE_ALB      ) = 0
FREE(XSNOW_ALB     ) = 0
FREE(XEXTCOEF_WATER) = 0
FREE(XEXTCOEF_ICE  ) = 0
FREE(XEXTCOEF_SNOW ) = 0
FREE(XT_SNOW       ) = 0
FREE(XT_ICE        ) = 0
FREE(XT_MNW        ) = 0
FREE(XT_WML        ) = 0
FREE(XT_BOT        ) = 0
FREE(XT_B1         ) = 0
FREE(XCT           ) = 0
FREE(XH_SNOW       ) = 0
FREE(XH_ICE        ) = 0
FREE(XH_ML         ) = 0
FREE(XH_B1         ) = 0
FREE(XTS           ) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(XGRID_PAR ) = 0
FREE(XLAT      ) = 0
FREE(XLON      ) = 0
FREE(XMESH_SIZE) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(XDEP) = 0
FREE(CCH_NAMES) = 0
FREE(CSV) = 0
IF (LHOOK) CALL DR_HOOK('DEALLOC_FLAKE_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE DEALLOC_FLAKE_n


