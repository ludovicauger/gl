!     #########
    SUBROUTINE ALLOCATE_TEB_GARDEN(HINIT,KLU,KVEGTYPE,KGROUND_LAYER,KPATCH,KLW, &
                                     KDIMTAB)  
!   ##########################################################################
!
USE MODD_TEB_GARDEN_n
USE MODD_DIAG_TEB_GARDEN_n
USE MODD_AGRI_GARDEN_n
USE MODD_AGRI_GARDEN, ONLY : LAGRIP
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
CHARACTER(LEN=3),INTENT(IN)  :: HINIT     ! choice of fields to initialize
INTEGER, INTENT(IN) :: KLU
INTEGER, INTENT(IN) :: KVEGTYPE
INTEGER, INTENT(IN) :: KGROUND_LAYER
INTEGER, INTENT(IN) :: KPATCH
INTEGER, INTENT(IN) :: KLW
INTEGER, INTENT(IN) :: KDIMTAB
INTEGER :: ISIZE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
! Mask and number of grid elements containing patches/tiles:
!
IF (LHOOK) CALL DR_HOOK('ALLOCATE_TEB_GARDEN',0,ZHOOK_HANDLE)
ALLOCATE(XPATCH                  (KLU,KPATCH              ))
ALLOCATE(XVEGTYPE                (KLU,KVEGTYPE            ))
ALLOCATE(XVEGTYPE_PATCH          (KLU,KVEGTYPE,KPATCH     ))
ALLOCATE(NSIZE_NATURE_P          (KPATCH                  ))
ALLOCATE(NR_NATURE_P             (KLU,KPATCH              ))
!
!-------------------------------------------------------------------------------
!
! Averaged Surface radiative parameters:
!
ALLOCATE(XALBNIR_DRY             (KLU                     )) 
ALLOCATE(XALBVIS_DRY             (KLU                     )) 
ALLOCATE(XALBUV_DRY              (KLU                     )) 
ALLOCATE(XALBNIR_WET             (KLU                     )) 
ALLOCATE(XALBVIS_WET             (KLU                     )) 
ALLOCATE(XALBUV_WET              (KLU                     )) 
ALLOCATE(XALBNIR_SOIL            (KLU,KPATCH              )) 
ALLOCATE(XALBVIS_SOIL            (KLU,KPATCH              )) 
ALLOCATE(XALBUV_SOIL             (KLU,KPATCH              )) 
ALLOCATE(XEMIST                  (KLU                     )) 
!
! Subgrid orography parameters
!
!ALLOCATE(XAOSIP                  (KLU                     )) 
!ALLOCATE(XAOSIM                  (KLU                     )) 
!ALLOCATE(XAOSJP                  (KLU                     )) 
!ALLOCATE(XAOSJM                  (KLU                     )) 
!ALLOCATE(XHO2IP                  (KLU                     )) 
!ALLOCATE(XHO2IM                  (KLU                     )) 
!ALLOCATE(XHO2JP                  (KLU                     )) 
!ALLOCATE(XHO2JM                  (KLU                     )) 
ALLOCATE(XZ0EFFIP                (KLU,KPATCH              )) 
ALLOCATE(XZ0EFFIM                (KLU,KPATCH              )) 
ALLOCATE(XZ0EFFJP                (KLU,KPATCH              )) 
ALLOCATE(XZ0EFFJM                (KLU,KPATCH              )) 
ALLOCATE(XZ0EFFJPDIR             (KLU                     )) 
ALLOCATE(XZ0REL                  (KLU                     )) 
!ALLOCATE(XSSO_SLOPE              (KLU                     )) 
!ALLOCATE(XSSO_STDEV              (KLU                     )) 
!
!-------------------------------------------------------------------------------
!
! Input Parameters, per patch:
!
! - vegetation + bare soil:
!
ALLOCATE(XZ0_O_Z0H               (KLU,KPATCH              )) 
ALLOCATE(XALBNIR                 (KLU,KPATCH              )) 
ALLOCATE(XALBVIS                 (KLU,KPATCH              )) 
ALLOCATE(XALBUV                  (KLU,KPATCH              )) 
ALLOCATE(XEMIS                   (KLU,KPATCH              )) 
ALLOCATE(XZ0                     (KLU,KPATCH              )) 
!
! - vegetation:
!
ALLOCATE(XALBNIR_VEG             (KLU,KPATCH              )) 
ALLOCATE(XALBVIS_VEG             (KLU,KPATCH              )) 
ALLOCATE(XALBUV_VEG              (KLU,KPATCH              )) 
!
ALLOCATE(XALBNIR_TVEG            (KLU              ))
ALLOCATE(XALBVIS_TVEG            (KLU              ))
ALLOCATE(XALBNIR_TSOIL           (KLU              ))
ALLOCATE(XALBVIS_TSOIL           (KLU              ))
!
! - vegetation: default option (Jarvis) and general parameters:
!
ALLOCATE(XVEG                    (KLU,KPATCH              )) 
ALLOCATE(XWRMAX_CF               (KLU,KPATCH              )) 
ALLOCATE(XGAMMA                  (KLU,KPATCH              )) 
ALLOCATE(XCV                     (KLU,KPATCH              )) 
ALLOCATE(XRGL                    (KLU,KPATCH              )) 
ALLOCATE(XRSMIN                  (KLU,KPATCH              )) 
!
!-------------------------------------------------------------------------------
!
! - vegetation: Ags parameters ('AGS', 'LAI', 'AST', 'LST', 'NIT' options)
!
IF (CPHOTO/='NON') THEN
  ALLOCATE(XH_TREE                 (KLU,KPATCH              )) 
  ALLOCATE(XRE25                   (KLU,KPATCH              )) 
  ALLOCATE(XLAIMIN                 (KLU,KPATCH              )) 
  ALLOCATE(XBSLAI                  (KLU,KPATCH              )) 
  ALLOCATE(XSEFOLD                 (KLU,KPATCH              )) 
  ALLOCATE(XGMES                   (KLU,KPATCH              )) 
  ALLOCATE(XGC                     (KLU,KPATCH              )) 
  IF (CPHOTO/='AGS' .AND. CPHOTO/='LAI') THEN
    ALLOCATE(XF2I                    (KLU,KPATCH              )) 
    ALLOCATE(XDMAX                   (KLU,KPATCH              )) 
    ALLOCATE(LSTRESS                 (KLU,KPATCH              )) 
    IF (CPHOTO=='NIT' .OR. CPHOTO=='NCB') THEN
      ALLOCATE(XCE_NITRO               (KLU,KPATCH              )) 
      ALLOCATE(XCF_NITRO               (KLU,KPATCH              )) 
      ALLOCATE(XCNA_NITRO              (KLU,KPATCH              )) 
      ALLOCATE(XBSLAI_NITRO            (KLU,KPATCH              ))   
    ELSE
      ALLOCATE(XCE_NITRO    (0,0))
      ALLOCATE(XCF_NITRO    (0,0))
      ALLOCATE(XCNA_NITRO   (0,0))
      ALLOCATE(XBSLAI_NITRO (0,0))      
    ENDIF
  ELSE
    ALLOCATE(XF2I   (0,0))
    ALLOCATE(XDMAX  (0,0))
    ALLOCATE(LSTRESS(0,0))
    ALLOCATE(XCE_NITRO    (0,0))
    ALLOCATE(XCF_NITRO    (0,0))
    ALLOCATE(XCNA_NITRO   (0,0))
    ALLOCATE(XBSLAI_NITRO (0,0))
  ENDIF
ELSE
  ALLOCATE(XH_TREE    (0,0)) 
  ALLOCATE(XRE25      (0,0))
  ALLOCATE(XLAIMIN    (0,0))
  ALLOCATE(XBSLAI     (0,0))  
  ALLOCATE(XSEFOLD    (0,0))  
  ALLOCATE(XGMES      (0,0))
  ALLOCATE(XGC        (0,0))
  ALLOCATE(XF2I   (0,0))
  ALLOCATE(XDMAX  (0,0))
  ALLOCATE(LSTRESS(0,0))
  ALLOCATE(XCE_NITRO    (0,0))
  ALLOCATE(XCF_NITRO    (0,0))
  ALLOCATE(XCNA_NITRO   (0,0))
  ALLOCATE(XBSLAI_NITRO (0,0))
ENDIF  
!
IF (CPHOTO/='NON') THEN
  IF (LTR_ML) THEN
    ALLOCATE(XFAPARC   (KLU, NPATCH))
    ALLOCATE(XFAPIRC   (KLU, NPATCH))
    ALLOCATE(XLAI_EFFC (KLU, NPATCH))
    ALLOCATE(XMUS      (KLU, NPATCH))          
    ISIZE = 10
  ELSE
    ISIZE = 3
  ENDIF
  ALLOCATE(XABC(ISIZE))
  ALLOCATE(XPOI(ISIZE))  
ENDIF
!
!-------------------------------------------------------------------------------
!
! - soil: primary parameters
!
!ALLOCATE(XSAND                   (KLU,KGROUND_LAYER       )) 
!ALLOCATE(XCLAY                   (KLU,KGROUND_LAYER       )) 
!ALLOCATE(XRUNOFFB                (KLU                     )) 
!ALLOCATE(XWDRAIN                 (KLU                     )) 
ALLOCATE(XTAUICE                 (KLU                     )) 
ALLOCATE(XDG                     (KLU,KGROUND_LAYER,KPATCH)) 
ALLOCATE(XRUNOFFD                (KLU,KPATCH              )) 
!
!-------------------------------------------------------------------------------
!
! - soil: Secondary parameters: hydrology
!
IF (CISBA=='2-L' .OR. CISBA=='3-L') THEN
  ALLOCATE(XC1SAT                  (KLU,KPATCH              )) 
  ALLOCATE(XC2REF                  (KLU,KPATCH              )) 
  ALLOCATE(XC3                     (KLU,2,KPATCH            )) 
  ALLOCATE(XC4B                    (KLU                     )) 
  ALLOCATE(XC4REF                  (KLU,KPATCH              )) 
  ALLOCATE(XACOEF                  (KLU                     )) 
  ALLOCATE(XPCOEF                  (KLU                     )) 
ELSE
  ALLOCATE(XCGSAT (0))
  ALLOCATE(XC1SAT (0,0))
  ALLOCATE(XC2REF (0,0))
  ALLOCATE(XC3    (0,0,0))
  ALLOCATE(XC4B   (0))
  ALLOCATE(XC4REF (0,0))
  ALLOCATE(XACOEF (0))
  ALLOCATE(XPCOEF (0))        
ENDIF
!
ALLOCATE(XWFC                    (KLU,KGROUND_LAYER       )) 
ALLOCATE(XW33                    (KLU,KGROUND_LAYER       )) 
ALLOCATE(XWWILT                  (KLU,KGROUND_LAYER       )) 
ALLOCATE(XWSAT                   (KLU,KGROUND_LAYER       )) 
ALLOCATE(XBCOEF                  (KLU,KGROUND_LAYER       )) 
ALLOCATE(XCONDSAT                (KLU,KGROUND_LAYER,KPATCH))
ALLOCATE(XMPOTSAT                (KLU,KGROUND_LAYER       )) 
!
!-------------------------------------------------------------------------------
!
! - soil: Secondary parameters: thermal 
!
IF (CISBA=='2-L' .OR. CISBA=='3-L') THEN
  ALLOCATE(XCGSAT                  (KLU                     )) 
ELSE
  ALLOCATE(XCGSAT (0))
ENDIF
!
IF (CSCOND=='PL98'.OR.CISBA=='DIF') THEN
  ALLOCATE(XHCAPSOIL               (KLU,KGROUND_LAYER       )) 
  IF (CSCOND=='PL98') THEN  
    ALLOCATE(XCONDDRY                (KLU,KGROUND_LAYER       )) 
    ALLOCATE(XCONDSLD                (KLU,KGROUND_LAYER       ))
  ELSE
    ALLOCATE(XCONDDRY (0,0))
    ALLOCATE(XCONDSLD (0,0))          
  ENDIF
ELSE
  ALLOCATE(XHCAPSOIL(0,0))
  ALLOCATE(XCONDDRY (0,0))
  ALLOCATE(XCONDSLD (0,0))
ENDIF 
!
ALLOCATE(XTDEEP                  (KLU                     )) 
ALLOCATE(XGAMMAT                 (KLU                     )) 
!
! Prognostic variables:
!
! - Soil and vegetation heat and water:
!
ALLOCATE(XPCPS                   (KLU,KPATCH              )) 
ALLOCATE(XPLVTT                  (KLU,KPATCH              )) 
ALLOCATE(XPLSTT                  (KLU,KPATCH              )) 
!
! - Vegetation: Ags Prognostic (YPHOTO = ('LAI', 'LST', or 'NIT') or prescribed (YPHOTO='NON', 'AGS' or 'LST')
!
ALLOCATE(XLAI                    (KLU,KPATCH              )) 
!
! - SGH scheme
!                                   
ALLOCATE(XD_ICE                  (KLU,KPATCH              )) 
ALLOCATE(XKSAT_ICE               (KLU,KPATCH              )) 
!
! - Irrigation, seeding and reaping
!
IF (CPHOTO == 'LAI' .OR. CPHOTO == 'LST' .OR. CPHOTO == 'NIT')  THEN
  ALLOCATE(TSEED                   (KLU,KPATCH              )) 
  ALLOCATE(TREAP                   (KLU,KPATCH              )) 
  ALLOCATE(XWATSUP                 (KLU,KPATCH              )) 
  ALLOCATE(XIRRIG                  (KLU,KPATCH              ))
ELSE
  ALLOCATE(TSEED      (0,0))
  ALLOCATE(TREAP      (0,0))
  ALLOCATE(XWATSUP    (0,0))
  ALLOCATE(XIRRIG     (0,0))        
ENDIF
!
! - ISBA-DF scheme
!
IF(CISBA=='DIF')THEN
  ALLOCATE(XDZG       (KLU,KGROUND_LAYER,KPATCH))
  ALLOCATE(XDZDIF     (KLU,KGROUND_LAYER,KPATCH))
  ALLOCATE(XROOTFRAC  (KLU,KGROUND_LAYER,KPATCH))
  ALLOCATE(XSOILWGHT  (KLU,KGROUND_LAYER,KPATCH))
  ALLOCATE(NWG_LAYER  (KLU,KPATCH))
  ALLOCATE(XDROOT     (KLU,KPATCH))
  ALLOCATE(XDG2       (KLU,KPATCH))
ELSE  
  ALLOCATE(XDZG       (0,0,0))
  ALLOCATE(XDZDIF     (0,0,0))
  ALLOCATE(XROOTFRAC  (0,0,0))
  ALLOCATE(XSOILWGHT  (0,0,0))
  ALLOCATE(NWG_LAYER  (0,0)  )
  ALLOCATE(XDROOT     (0,0)  )        
  ALLOCATE(XDG2       (0,0)  )        
ENDIF
!
!-------------------------------------------------------------------------------
!
! Prognostic variables:
!
! - Soil and vegetation heat and water:
!
ALLOCATE(XWR                     (KLU,KPATCH              )) 
ALLOCATE(XTG                     (KLU,KGROUND_LAYER,KPATCH)) 
ALLOCATE(XWG                     (KLU,KGROUND_LAYER,KPATCH)) 
ALLOCATE(XWGI                    (KLU,KGROUND_LAYER,KPATCH)) 
ALLOCATE(XRESA                   (KLU,KPATCH              )) 
!
! - Vegetation: Ags Prognostic (YPHOTO = 'LAI', 'LST', 'AGS' or 'LST')
!
IF (CPHOTO/='NON') THEN
  ALLOCATE(XAN                     (KLU,KPATCH              )) 
  ALLOCATE(XANDAY                  (KLU,KPATCH              )) 
  ALLOCATE(XANFM                   (KLU,KPATCH              )) 
ELSE
  ALLOCATE(XAN                     (0,0)) 
  ALLOCATE(XANDAY                  (0,0)) 
  ALLOCATE(XANFM                   (0,0)) 
ENDIF
ALLOCATE(XLE                     (KLU,KPATCH              ))
!
! - Vegetation (Ags 'NIT' 'NCB' option):
!
IF(CPHOTO/='NON') THEN
  ALLOCATE(XBIOMASS                (KLU,NNBIOMASS,KPATCH    ))
  ALLOCATE(XRESP_BIOMASS           (KLU,NNBIOMASS,KPATCH    ))
ELSE
  ALLOCATE(XBIOMASS                (0,0,0))
  ALLOCATE(XRESP_BIOMASS           (0,0,0))
ENDIF
!
! - Vegetation (ISBA-CC, YRESPSL = 'CNT'):
!
IF (CRESPSL=='CNT') THEN
  ALLOCATE(XLITTER                 (KLU,NNLITTER,NNLITTLEVS,KPATCH))
  ALLOCATE(XSOILCARB               (KLU,NNSOILCARB,KPATCH))
  ALLOCATE(XLIGNIN_STRUC           (KLU,NNLITTLEVS,KPATCH))
ELSE
  ALLOCATE(XLITTER                 (0,0,0,0))
  ALLOCATE(XSOILCARB               (0,0,0))
  ALLOCATE(XLIGNIN_STRUC           (0,0,0))
ENDIF
!
!-------------------------------------------------------------------------------
!
! - Snow and flood fractions and total albedo at time t:
!
ALLOCATE(XPSN                    (KLU,KPATCH              ))
ALLOCATE(XPSNG                   (KLU,KPATCH              ))
ALLOCATE(XPSNV                   (KLU,KPATCH              ))
ALLOCATE(XPSNV_A                 (KLU,KPATCH              ))
!
IF (LAGRIP) THEN
  ALLOCATE(LIRRIGATE               (KLU,KPATCH              ))
  ALLOCATE(LIRRIDAY                (KLU,KPATCH              ))
  ALLOCATE(NIRRINUM                (KLU,KPATCH              ))
  ALLOCATE(XTHRESHOLDSPT           (KLU,KPATCH              ))
ELSE
  ALLOCATE(LIRRIGATE               (0,0))
  ALLOCATE(LIRRIDAY                (0,0))
  ALLOCATE(NIRRINUM                (0,0))
  ALLOCATE(XTHRESHOLDSPT           (0,0))
ENDIF
!
IF (LHOOK) CALL DR_HOOK('ALLOCATE_TEB_GARDEN',1,ZHOOK_HANDLE)
!
END SUBROUTINE ALLOCATE_TEB_GARDEN
