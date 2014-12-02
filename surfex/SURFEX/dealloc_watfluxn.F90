!     #################################################################################
SUBROUTINE DEALLOC_WATFLUX_n
!     #################################################################################
!
!!****  *DEALLOC_WATFLUX_n * - Deallocate all arrays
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
USE MODD_WATFLUX_n,      ONLY : LCOVER, XCOVER, XZS, XTS, XZ0, &
                                  XEMIS, XDIR_ALB, XSCA_ALB,     &
                                  XCPL_WATER_WIND,               &
                                  XCPL_WATER_FWSU,               &
                                  XCPL_WATER_FWSV,               &
                                  XCPL_WATER_SNET,               &
                                  XCPL_WATER_HEAT,               &
                                  XCPL_WATER_EVAP,               &
                                  XCPL_WATER_RAIN,               &
                                  XCPL_WATER_SNOW  
USE MODD_WATFLUX_GRID_n, ONLY : XGRID_PAR, XLAT, XLON, XMESH_SIZE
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

IF (LHOOK) CALL DR_HOOK('DEALLOC_WATFLUX_N',0,ZHOOK_HANDLE)
FREE(LCOVER ) = 0
FREE(XCOVER ) = 0
FREE(XZS    ) = 0
FREE(XTS    ) = 0
FREE(XZ0    ) = 0
FREE(XEMIS  ) = 0
!
FREE(XDIR_ALB) = 0
FREE(XSCA_ALB) = 0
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
!
!-------------------------------------------------------------------------------------
!
FREE(XCPL_WATER_WIND) = 0
FREE(XCPL_WATER_FWSU) = 0
FREE(XCPL_WATER_FWSV) = 0
FREE(XCPL_WATER_SNET) = 0
FREE(XCPL_WATER_HEAT) = 0
FREE(XCPL_WATER_EVAP) = 0
FREE(XCPL_WATER_RAIN) = 0
FREE(XCPL_WATER_SNOW) = 0
IF (LHOOK) CALL DR_HOOK('DEALLOC_WATFLUX_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE DEALLOC_WATFLUX_n


