!     #################################################################################
SUBROUTINE DEALLOC_SURF_ATM_n
!     #################################################################################
!
!!****  *DEALLOC_SURF_ATM_n * - Deallocate all arrays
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
USE MODD_SURF_ATM_n,          ONLY : XNATURE, XTOWN, XSEA, XWATER,                &
                                       LCOVER, XCOVER, XZS,                         &
                                       NR_NATURE, NR_SEA, NR_TOWN, NR_WATER,        &
                                       NDIM_SEA, NDIM_WATER, NDIM_NATURE, NDIM_TOWN   
!
USE MODD_SURF_ATM_GRID_n,     ONLY : XGRID_PAR, XLAT, XLON, XMESH_SIZE, XJPDIR
USE MODD_SURF_ATM_SSO_n,      ONLY : XAOSIP, XAOSIM, XAOSJP, XAOSJM,      &
                                       XHO2IP, XHO2IM, XHO2JP, XHO2JM,      &
                                       XZ0REL, XSSO_SLOPE, XSSO_ANIS,       &
                                       XSSO_DIR, XSSO_STDEV,                &
                                       XAVG_ZS, XSIL_ZS, XMAX_ZS, XMIN_ZS, &
                                       XAVG_SLO, XFRAC_DIR, XSLOPE_DIR, &
                                       XSLOPE, XASPECT, &
                                       XSVF, XHMINS_DIR, XHMAXS_DIR, XSHA_DIR, XSHB_DIR
USE MODD_CH_EMIS_FIELD_n,     ONLY : CEMIS_NAME, CEMIS_AREA, NEMIS_TIME, &
                                       TSEMISS, XEMIS_FIELDS, CEMIS_COMMENT  
USE MODD_DUMMY_SURF_FIELDS_n, ONLY : XDUMMY_FIELDS
USE MODD_CH_SURF_n,           ONLY : CCH_NAMES
USE MODD_SV_n,                ONLY : CSV
!
USE MODI_DEALLOC_SEA_n
USE MODI_DEALLOC_INLAND_WATER_n
USE MODI_DEALLOC_NATURE_n
USE MODI_DEALLOC_TOWN_n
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

IF (LHOOK) CALL DR_HOOK('DEALLOC_SURF_ATM_N',0,ZHOOK_HANDLE)
FREE(XNATURE) = 0
FREE(XTOWN  ) = 0
FREE(XWATER ) = 0
FREE(XSEA   ) = 0
!
FREE(LCOVER ) = 0
FREE(XCOVER ) = 0
FREE(XZS    ) = 0
!
FREE(NR_NATURE) = 0
FREE(NR_TOWN  ) = 0
FREE(NR_WATER ) = 0
FREE(NR_SEA   ) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(XGRID_PAR ) = 0
FREE(XLAT      ) = 0
FREE(XLON      ) = 0
FREE(XMESH_SIZE) = 0
FREE(XJPDIR    ) = 0
!
!-------------------------------------------------------------------------------------
!
FREE( XAOSIP) = 0
FREE( XAOSIM) = 0
FREE( XAOSJP) = 0
FREE( XAOSJM) = 0
FREE( XHO2IP) = 0
FREE( XHO2IM) = 0
FREE( XHO2JP) = 0
FREE( XHO2JM) = 0
FREE( XZ0REL) = 0
FREE( XSSO_SLOPE) = 0
FREE( XSSO_ANIS) = 0
FREE( XSSO_DIR) = 0
FREE( XSSO_STDEV) = 0
FREE( XAVG_ZS) = 0
FREE( XSIL_ZS) = 0
FREE( XMAX_ZS) = 0
FREE( XMIN_ZS) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(CEMIS_AREA) = 0
FREE(CEMIS_COMMENT) = 0
FREE(CEMIS_NAME) = 0
FREE(NEMIS_TIME) = 0
FREE(XEMIS_FIELDS) = 0
FREE(TSEMISS) = 0
!
!-------------------------------------------------------------------------------------
!
FREE( XDUMMY_FIELDS) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(CSV) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(CCH_NAMES) = 0
FREE(CEMIS_NAME) = 0
FREE(CEMIS_AREA) = 0
FREE(NEMIS_TIME ) = 0
FREE(TSEMISS) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(XAVG_SLO) = 0
FREE(XSLOPE) = 0
FREE(XASPECT) = 0
FREE(XSLOPE_DIR) = 0
FREE(XFRAC_DIR) = 0
FREE(XSVF) = 0
FREE(XHMINS_DIR) = 0
FREE(XHMAXS_DIR) = 0
FREE(XSHA_DIR) = 0
FREE(XSHB_DIR) = 0
!
!-------------------------------------------------------------------------------------
!
IF (NDIM_SEA    >0) CALL DEALLOC_SEA_n
IF (NDIM_WATER  >0) CALL DEALLOC_INLAND_WATER_n
IF (NDIM_NATURE >0) CALL DEALLOC_NATURE_n
IF (NDIM_TOWN   >0) CALL DEALLOC_TOWN_n
IF (LHOOK) CALL DR_HOOK('DEALLOC_SURF_ATM_N',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------------
!
END SUBROUTINE DEALLOC_SURF_ATM_n