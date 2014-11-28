!     #################################################################################
SUBROUTINE DEALLOC_TEB_n
!     #################################################################################
!
!!****  *DEALLOC_TEB_n * - Deallocate all arrays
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
!!      G. Pigeon   09/2012: deallocate ROUGH_WALL/ROUGH_ROOF
!!      G. Pigeon   10/2012: deallocate BEM variables
!!      P. Marguinaud10/2014, Free and nullify fields
!!------------------------------------------------------------------
!

!
USE MODD_TEB_n,      ONLY : LCOVER, XCOVER, XZS,                                     &
                              XH_TRAFFIC, XLE_TRAFFIC, XH_INDUSTRY, XLE_INDUSTRY,    &
                              XZ0_TOWN, XBLD, XGARDEN, XROAD_DIR, XGREENROOF,        &
                              XBLD_HEIGHT, XWALL_O_HOR, XCAN_HW_RATIO,               &
                              XROAD_O_GRND, XGARDEN_O_GRND, XWALL_O_GRND,            &
                              XALB_ROOF, XEMIS_ROOF, XHC_ROOF,XTC_ROOF, XD_ROOF,     &
                              XALB_ROAD, XEMIS_ROAD, XHC_ROAD,XTC_ROAD, XD_ROAD,     &
                              XALB_WALL, XEMIS_WALL, XHC_WALL,XTC_WALL, XD_WALL,     &
                              XSVF_ROAD, XSVF_WALL, TSNOW_ROOF, TSNOW_ROAD,          &
                              NROOF_LAYER, NROAD_LAYER, NWALL_LAYER,                 &
                              XT_ROOF, XT_ROAD, XT_WALL_A, XT_WALL_B,                &
                              XAC_ROOF, XAC_ROAD, XAC_WALL, XAC_TOP,                 &
                              XAC_ROOF_WAT, XAC_ROAD_WAT,                            &
                              XQSAT_ROOF, XQSAT_ROAD, XDELT_ROOF, XDELT_ROAD, &
                              XROUGH_ROOF, XROUGH_WALL
USE MODD_TEB_GRID_n, ONLY : XGRID_PAR, XLAT, XLON, XMESH_SIZE
USE MODD_CH_TEB_n,   ONLY : XDEP, CCH_NAMES, CSV
!
USE MODD_DATA_TEB_n, ONLY : XPAR_Z0_TOWN, XPAR_BLD, XPAR_ALB_ROOF,         &
                              XPAR_EMIS_ROOF, XPAR_HC_ROOF, XPAR_TC_ROOF,  &
                              XPAR_D_ROOF, XPAR_ALB_ROAD, XPAR_EMIS_ROAD,  &
                              XPAR_HC_ROAD, XPAR_TC_ROAD, XPAR_D_ROAD,     &
                              XPAR_ALB_WALL, XPAR_EMIS_WALL, XPAR_HC_WALL, &
                              XPAR_TC_WALL, XPAR_D_WALL, XPAR_BLD_HEIGHT,  &
                              XPAR_WALL_O_HOR,                             &
                              XPAR_H_TRAFFIC, XPAR_LE_TRAFFIC,             &
                              XPAR_H_INDUSTRY, XPAR_LE_INDUSTRY ,          &
                              XPAR_GARDEN, NPAR_BLDTYPE,                   &
                              XPAR_ROAD_DIR, NPAR_USETYPE, NPAR_BLD_AGE,   &
                              NPAR_BLDCODE,                                &
                              XPAR_ROUGH_ROOF, XPAR_ROUGH_WALL
!
USE MODD_BEM_n,      ONLY : XHC_FLOOR, XTC_FLOOR, XD_FLOOR, XTCOOL_TARGET,           &
                            XTHEAT_TARGET, XF_WASTE_CAN, XEFF_HEAT, XTI_BLD,         &
                            XT_FLOOR, XT_MASS, XQIN, XQIN_FRAD, XSHGC, XSHGC_SH,     &
                            XU_WIN, XGR, XINF, CHEAT_COIL,                           &
                            XF_WATER_COND, XAUX_MAX, XQIN_FLAT,                      &
                            XHR_TARGET, XT_WIN2, XQI_BLD, XV_VENT, XCAP_SYS_HEAT,    &
                            XCAP_SYS_RAT, XT_ADP, XM_SYS_RAT, XCOP_RAT, XT_WIN1,     &
                            XALB_WIN, XABS_WIN, XT_SIZE_MAX, XT_SIZE_MIN, XUGG_WIN,  &
                            LSHADE, CNATVENT, LSHAD_DAY, LNATVENT_NIGHT,             &
                            XN_FLOOR, XGLAZ_O_BLD, XMASS_O_BLD, XFLOOR_HW_RATIO,     &
                            XF_FLOOR_MASS, XF_FLOOR_WALL, XF_FLOOR_WIN,              &
                            XF_FLOOR_ROOF, XF_WALL_FLOOR, XF_WALL_MASS,              &
                            XF_WALL_WIN, XF_WIN_FLOOR, XF_WIN_MASS, XF_WIN_WALL,     &
                            XF_MASS_FLOOR, XF_MASS_WALL, XF_MASS_WIN, &
                            XTRAN_WIN, XFLOOR_HEIGHT
!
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

IF (LHOOK) CALL DR_HOOK('DEALLOC_TEB_N',0,ZHOOK_HANDLE)
FREE(LCOVER ) = 0
FREE(XCOVER ) = 0
FREE(XZS    ) = 0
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
FREE(XZ0_TOWN     ) = 0
FREE(XALB_ROOF    ) = 0
FREE(XEMIS_ROOF   ) = 0
FREE(XALB_ROAD    ) = 0
FREE(XEMIS_ROAD   ) = 0
FREE(XALB_WALL    ) = 0
FREE(XEMIS_WALL   ) = 0
FREE(XBLD         ) = 0
FREE(XGARDEN      ) = 0
FREE(XROAD_DIR    ) = 0
FREE(XGREENROOF   ) = 0
FREE(XBLD_HEIGHT  ) = 0
FREE(XWALL_O_HOR  ) = 0
FREE(XCAN_HW_RATIO) = 0
FREE(XROAD_O_GRND) = 0
FREE(XGARDEN_O_GRND) = 0
FREE(XWALL_O_GRND) = 0
FREE(XH_TRAFFIC   ) = 0
FREE(XLE_TRAFFIC  ) = 0
FREE(XH_INDUSTRY  ) = 0
FREE(XLE_INDUSTRY ) = 0
FREE(XHC_ROOF ) = 0
FREE(XTC_ROOF ) = 0
FREE(XD_ROOF  ) = 0
FREE(XHC_ROAD ) = 0
FREE(XTC_ROAD ) = 0
FREE(XD_ROAD  ) = 0
FREE(XHC_WALL ) = 0
FREE(XTC_WALL ) = 0
FREE(XD_WALL  ) = 0
FREE(XSVF_ROAD) = 0
FREE(XSVF_WALL) = 0
!
FREE(XT_ROOF) = 0
FREE(XT_ROAD) = 0
FREE(XT_WALL_A) = 0
FREE(XT_WALL_B) = 0
FREE(XAC_ROOF) = 0
FREE(XAC_ROAD) = 0
FREE(XAC_WALL) = 0
FREE(XAC_TOP) = 0
FREE(XAC_ROOF_WAT) = 0
FREE(XAC_ROAD_WAT) = 0
FREE(XQSAT_ROOF) = 0
FREE(XQSAT_ROAD) = 0
FREE(XDELT_ROOF) = 0
FREE(XDELT_ROAD) = 0
!-------------------------------------------------------------------------------------
!
FREE(XAC_ROOF    ) = 0
FREE(XAC_ROAD    ) = 0
FREE(XAC_WALL    ) = 0
FREE(XAC_TOP     ) = 0
FREE(XAC_ROOF_WAT) = 0
FREE(XAC_ROAD_WAT) = 0
FREE(XQSAT_ROOF  ) = 0
FREE(XQSAT_ROAD  ) = 0
FREE(XDELT_ROOF  ) = 0
FREE(XDELT_ROAD  ) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(XDEP) = 0
FREE(CCH_NAMES) = 0
FREE(CSV) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(XPAR_Z0_TOWN    ) = 0
FREE(XPAR_BLD        ) = 0
FREE(XPAR_ALB_ROOF   ) = 0
FREE(XPAR_EMIS_ROOF  ) = 0
FREE(XPAR_HC_ROOF    ) = 0
FREE(XPAR_TC_ROOF    ) = 0
FREE(XPAR_D_ROOF     ) = 0
FREE(XPAR_ALB_ROAD   ) = 0
FREE(XPAR_EMIS_ROAD  ) = 0
FREE(XPAR_HC_ROAD    ) = 0
FREE(XPAR_TC_ROAD    ) = 0
FREE(XPAR_D_ROAD     ) = 0
FREE(XPAR_ALB_WALL   ) = 0
FREE(XPAR_EMIS_WALL  ) = 0
FREE(XPAR_HC_WALL    ) = 0
FREE(XPAR_TC_WALL    ) = 0
FREE(XPAR_D_WALL     ) = 0
FREE(XPAR_BLD_HEIGHT ) = 0
FREE(XPAR_WALL_O_HOR ) = 0
FREE(XPAR_H_TRAFFIC  ) = 0
FREE(XPAR_LE_TRAFFIC ) = 0
FREE(XPAR_H_INDUSTRY ) = 0
FREE(XPAR_LE_INDUSTRY) = 0
FREE(XPAR_GARDEN     ) = 0
FREE(XPAR_ROAD_DIR   ) = 0
FREE(NPAR_BLDTYPE    ) = 0
FREE(NPAR_BLD_AGE    ) = 0
FREE(NPAR_BLDCODE    ) = 0
FREE(NPAR_USETYPE    ) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(XHC_FLOOR   ) = 0
FREE(XTC_FLOOR   ) = 0
FREE(XD_FLOOR    ) = 0
!
FREE(XF_WASTE_CAN) = 0
FREE(XEFF_HEAT   ) = 0
FREE(XQIN        ) = 0
FREE(XQIN_FRAD   ) = 0
FREE(XSHGC       ) = 0
FREE(XU_WIN      ) = 0
FREE(XTRAN_WIN   ) = 0
FREE(XGR         ) = 0
FREE(XFLOOR_HEIGHT) = 0
FREE(XINF        ) = 0
!
FREE(XQIN_FLAT   ) = 0
FREE(XHR_TARGET  ) = 0
FREE(XV_VENT     ) = 0
FREE(XCAP_SYS_HEAT) = 0
FREE(XCAP_SYS_RAT) = 0
FREE(XT_ADP      ) = 0
FREE(XM_SYS_RAT  ) = 0
FREE(XCOP_RAT    ) = 0
FREE(XT_SIZE_MAX ) = 0
FREE(XT_SIZE_MIN ) = 0
!
FREE(XABS_WIN    ) = 0
FREE(XALB_WIN    ) = 0
FREE(XUGG_WIN    ) = 0
FREE(LSHAD_DAY   ) = 0
FREE(LNATVENT_NIGHT) = 0
FREE(CNATVENT) = 0
FREE(LSHADE) = 0
FREE(XF_WATER_COND) = 0
FREE(XSHGC_SH) = 0

FREE(XPAR_ROUGH_ROOF) = 0
FREE(XPAR_ROUGH_WALL) = 0
FREE(XROUGH_ROOF) = 0
FREE(XROUGH_WALL) = 0

FREE(XN_FLOOR) = 0
FREE(XGLAZ_O_BLD) = 0
FREE(XMASS_O_BLD) = 0
FREE(XFLOOR_HW_RATIO) = 0
FREE(XF_FLOOR_MASS) = 0
FREE(XF_FLOOR_WALL) = 0
FREE(XF_FLOOR_WIN) = 0
FREE(XF_FLOOR_ROOF) = 0
FREE(XF_WALL_FLOOR) = 0
FREE(XF_WALL_MASS) = 0
FREE(XF_WALL_WIN) = 0
FREE(XF_WIN_FLOOR) = 0
FREE(XF_WIN_MASS) = 0
FREE(XF_WIN_WALL) = 0
FREE(XF_MASS_FLOOR) = 0
FREE(XF_MASS_WALL) = 0
FREE(XF_MASS_WIN) = 0
FREE(XTI_BLD) = 0
FREE(XQI_BLD) = 0
FREE(XT_FLOOR) = 0
FREE(XT_MASS) = 0
FREE(XAUX_MAX) = 0
FREE(XT_WIN2) = 0
FREE(XT_WIN1) = 0
!
!
IF (LHOOK) CALL DR_HOOK('DEALLOC_TEB_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE DEALLOC_TEB_n


