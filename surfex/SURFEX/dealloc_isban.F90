!     #################################################################################
SUBROUTINE DEALLOC_ISBA_n
!     #################################################################################
!
!!****  *DEALLOC_ISBA_n * - Deallocate all arrays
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
USE MODD_ISBA_n,      ONLY : LCOVER, XCOVER, XZS, XZ0EFFJPDIR, XCLAY, XSAND,       &
                               XSOC, XRUNOFFB,                                     &
                               XAOSIP, XAOSIM, XAOSJP, XAOSJM,                     &
                               XHO2IP, XHO2IM, XHO2JP, XHO2JM,                     &
                               XZ0EFFIP, XZ0EFFIM, XZ0EFFJP, XZ0EFFJM,             &
                               XZ0REL, XSSO_SLOPE,                                 &
                               XWWILT, XWFC, XWSAT,                                &
                               XVEG, XLAI, XRSMIN, XGAMMA, XRGL, XCV,              &
                               XDG, NWG_LAYER, XDROOT, XDG2, XDZG, XDZDIF,         &
                               XZ0, XZ0_O_Z0H,                                     &
                               XALBNIR_VEG, XALBVIS_VEG, XALBUV_VEG,               &
                               XEMIS, XVEGTYPE, XGMES, XRE25, XBSLAI, XLAIMIN, XGC,&
                               XDMAX, LSTRESS, XF2I,                               &
                               XSEFOLD, XH_TREE, XPATCH, NPATCH, XWRMAX_CF,        &
                               NR_NATURE_P, NSIZE_NATURE_P,NPATCH,                 &
                               XALBNIR_DRY, XALBVIS_DRY, XALBUV_DRY,               &
                               XALBNIR_WET, XALBVIS_WET, XALBUV_WET,               &
                               XALBNIR_SOIL, XALBVIS_SOIL, XALBUV_SOIL,            &
                               XWG, XTG, TSNOW, XALBNIR, XALBVIS, XALBUV,          &
                               XEMIS_NAT, XTSRAD_NAT,                              &
                               XVEGTYPE_PATCH,XROOTFRAC,XRUNOFFD,XSOILWGHT,        &
                               XCGSAT, XC1SAT, XC2REF, XC3, XC4B, XACOEF, XPCOEF,  &
                               XTAUICE, XACOEF, XBCOEF, XCONDSAT,                  &
                               XHCAPSOIL, XCONDDRY, XCONDSLD, XC4REF, XMPOTSAT,    &
                               XTDEEP, XGAMMAT, XWDRAIN,                           &
                               XCE_NITRO, XCF_NITRO, XCNA_NITRO, XBSLAI_NITRO,     &
                               XTI_MIN,XTI_MAX,XTI_MEAN,XTI_STD,XTI_SKEW,XTAB_FSAT,&
                               XTAB_WTOP,XD_ICE,XKSAT_ICE,XMUF,XFSAT,              &
                               XFFLOOD, XPIFLOOD, XZ0_FLOOD,                       &
                               XPSNG,XPSNV,XPSNV_A,XPSN,XDIR_ALB_WITH_SNOW,        &
                               XSCA_ALB_WITH_SNOW,XFFG,XFFV,XFF,XALBF,XEMISF,      &
                               XCPL_EFLOOD,XCPL_PFLOOD,XCPL_IFLOOD,XCPL_DRAIN,     &
                               XCPL_RUNOFF, XCPL_ICEFLUX, XICE_STO, XFFROZEN,      &
                               XDG_OLD,XPATCH_OLD,XABC,XPOI,XFRACSOC

USE MODD_DATA_ISBA_n,    ONLY : XPAR_VEGTYPE,  XPAR_LAI, XPAR_H_TREE, XPAR_DG, &
                                XPAR_ROOTFRAC, XPAR_VEG, XPAR_Z0, XPAR_EMIS, XPAR_DICE, &
                                XPAR_RSMIN, XPAR_GAMMA, XPAR_WRMAX_CF, XPAR_RGL, &
                                XPAR_CV, XPAR_Z0_O_Z0H, &
                                XPAR_ALBNIR_VEG, XPAR_ALBVIS_VEG, XPAR_ALBUV_VEG,      &
                                XPAR_ALBNIR_SOIL, XPAR_ALBVIS_SOIL, XPAR_ALBUV_SOIL,   &
                                XPAR_GMES, XPAR_BSLAI, XPAR_SEFOLD, XPAR_GC, XPAR_DMAX, &
                                XPAR_RE25, XPAR_LAIMIN, XPAR_F2I,  &
                                XPAR_CE_NITRO,XPAR_CF_NITRO,XPAR_CNA_NITRO, &
                                LPAR_STRESS, XPAR_IRRIG, XPAR_WATSUP                               
!                             
USE MODD_ISBA_GRID_n, ONLY : XGRID_PAR, XLAT, XLON, XMESH_SIZE
USE MODD_GR_BIOG_n,   ONLY : XISOPOT, XMONOPOT
USE MODD_CH_ISBA_n,   ONLY : XDEP, CCH_NAMES, CSV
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

IF (LHOOK) CALL DR_HOOK('DEALLOC_ISBA_N',0,ZHOOK_HANDLE)
FREE(LCOVER ) = 0
FREE(XCOVER ) = 0
FREE(XZS    ) = 0
FREE(XZ0EFFJPDIR) = 0
FREE(XCLAY  ) = 0
FREE(XSAND  ) = 0
FREE(XSOC   ) = 0
FREE(XRUNOFFB) = 0
!
FREE( XAOSIP) = 0
FREE( XAOSIM) = 0
FREE( XAOSJP) = 0
FREE( XAOSJM) = 0
FREE( XHO2IP) = 0
FREE( XHO2IM) = 0
FREE( XHO2JP) = 0
FREE( XHO2JM) = 0
FREE( XZ0EFFIP) = 0
FREE( XZ0EFFIM) = 0
FREE( XZ0EFFJP) = 0
FREE( XZ0EFFJM) = 0
FREE( XZ0REL) = 0
FREE( XSSO_SLOPE) = 0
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
FREE(XMONOPOT) = 0
FREE(XISOPOT) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(XLAI       ) = 0
FREE(XVEG       ) = 0
FREE(XRSMIN     ) = 0
FREE(XGAMMA     ) = 0
FREE(XWRMAX_CF  ) = 0
FREE(XRGL       ) = 0
FREE(XCV        ) = 0
FREE(XDG        ) = 0
FREE(XDZG       ) = 0
FREE(XDZDIF     ) = 0
FREE(XDG_OLD    ) = 0
FREE(NWG_LAYER  ) = 0
FREE(XDROOT     ) = 0
FREE(XDG2       ) = 0
FREE(XROOTFRAC  ) = 0
FREE(XZ0        ) = 0
FREE(XZ0_O_Z0H  ) = 0
FREE(XALBNIR_VEG) = 0
FREE(XALBVIS_VEG) = 0
FREE(XALBUV_VEG ) = 0
FREE(XEMIS      ) = 0
FREE(XVEGTYPE   ) = 0
FREE(XGMES      ) = 0
FREE(XRE25      ) = 0
FREE(XBSLAI     ) = 0
FREE(XLAIMIN    ) = 0
FREE(XSEFOLD    ) = 0
FREE(XGC        ) = 0
FREE(XDMAX      ) = 0
FREE(XF2I       ) = 0
FREE(LSTRESS    ) = 0
FREE(XH_TREE    ) = 0
FREE(XCE_NITRO  ) = 0
FREE(XCF_NITRO  ) = 0
FREE(XCNA_NITRO ) = 0
FREE(XBSLAI_NITRO) = 0
FREE(XPATCH        ) = 0
FREE(XVEGTYPE_PATCH) = 0
FREE(XPATCH_OLD  ) = 0
FREE(NSIZE_NATURE_P) = 0
FREE(NR_NATURE_P) = 0
FREE(XWDRAIN) = 0
FREE(XTDEEP ) = 0
FREE(XGAMMAT) = 0
FREE(XWWILT) = 0
FREE(XWFC  ) = 0
FREE(XWSAT ) = 0
FREE(XTAUICE) = 0
FREE(XBCOEF) = 0
FREE(XRUNOFFD) = 0
FREE(XSOILWGHT) = 0
FREE(XHCAPSOIL) = 0
FREE(XCONDDRY ) = 0
FREE(XCONDSLD ) = 0
FREE(XCGSAT ) = 0
FREE(XC1SAT) = 0
FREE(XC2REF) = 0
FREE(XC3   ) = 0
FREE(XC4B  ) = 0
FREE(XACOEF) = 0
FREE(XPCOEF) = 0
FREE(XC4REF) = 0
FREE(XCONDSAT) = 0
FREE(XMPOTSAT) = 0
FREE(XALBNIR_DRY) = 0
FREE(XALBVIS_DRY) = 0
FREE(XALBUV_DRY ) = 0
FREE(XALBNIR_WET) = 0
FREE(XALBVIS_WET) = 0
FREE(XALBUV_WET ) = 0
FREE(XABC) = 0
FREE(XPOI) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(XDEP) = 0
FREE(CCH_NAMES) = 0
FREE(CSV) = 0
!
!-------------------------------------------------------------------------------------
!
FREE(XTI_MIN) = 0
FREE(XTI_MAX) = 0
FREE(XTI_MEAN) = 0
FREE(XTI_STD) = 0
FREE(XTI_SKEW) = 0
FREE(XTAB_FSAT) = 0
FREE(XTAB_WTOP) = 0
FREE(XMUF) = 0
FREE(XFSAT) = 0
FREE(XD_ICE) = 0
FREE(XKSAT_ICE) = 0
FREE(XFRACSOC) = 0
!
FREE(XFFLOOD) = 0
FREE(XPIFLOOD) = 0
FREE(XZ0_FLOOD) = 0
!
FREE(XPSNG) = 0
FREE(XPSNV) = 0
FREE(XPSNV_A) = 0
FREE(XPSN) = 0
FREE(XDIR_ALB_WITH_SNOW) = 0
FREE(XSCA_ALB_WITH_SNOW) = 0
FREE(XFFG) = 0
FREE(XFFV) = 0
FREE(XFF) = 0
FREE(XFFROZEN) = 0
FREE(XALBF) = 0
FREE(XEMISF) = 0
!-------------------------------------------------------------------------------------
FREE(XCPL_EFLOOD) = 0
FREE(XCPL_PFLOOD) = 0
FREE(XCPL_IFLOOD) = 0
FREE(XCPL_DRAIN) = 0
FREE(XCPL_RUNOFF) = 0
!-------------------------------------------------------------------------------------
FREE(XICE_STO) = 0
FREE(XCPL_ICEFLUX) = 0
!-------------------------------------------------------------------------------------
FREE(XPAR_VEGTYPE    ) = 0
FREE(XPAR_LAI        ) = 0
FREE(XPAR_H_TREE     ) = 0
FREE(XPAR_DG         ) = 0
FREE(XPAR_ROOTFRAC   ) = 0
FREE(XPAR_VEG        ) = 0
FREE(XPAR_Z0         ) = 0
FREE(XPAR_EMIS       ) = 0
FREE(XPAR_DICE       ) = 0
FREE(XPAR_RSMIN      ) = 0
FREE(XPAR_GAMMA      ) = 0
FREE(XPAR_WRMAX_CF   ) = 0
FREE(XPAR_RGL        ) = 0
FREE(XPAR_CV         ) = 0
FREE(XPAR_Z0_O_Z0H   ) = 0
FREE(XPAR_ALBNIR_VEG ) = 0
FREE(XPAR_ALBVIS_VEG ) = 0
FREE(XPAR_ALBUV_VEG  ) = 0
FREE(XPAR_ALBNIR_SOIL) = 0
FREE(XPAR_ALBVIS_SOIL) = 0
FREE(XPAR_ALBUV_SOIL ) = 0
FREE(XPAR_GMES       ) = 0
FREE(XPAR_BSLAI      ) = 0
FREE(XPAR_SEFOLD     ) = 0
FREE(XPAR_GC         ) = 0
FREE(XPAR_DMAX       ) = 0
FREE(XPAR_RE25       ) = 0
FREE(XPAR_LAIMIN     ) = 0
FREE(XPAR_F2I        ) = 0
FREE(XPAR_CE_NITRO   ) = 0
FREE(XPAR_CF_NITRO   ) = 0
FREE(XPAR_CNA_NITRO  ) = 0
FREE(LPAR_STRESS     ) = 0
FREE(XPAR_IRRIG      ) = 0
FREE(XPAR_WATSUP     ) = 0
!-------------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEALLOC_ISBA_N',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------------
!
END SUBROUTINE DEALLOC_ISBA_n

