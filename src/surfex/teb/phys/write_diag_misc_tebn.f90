!     ##########################
      MODULE MODI_WRITE_DIAG_MISC_TEB_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE WRITE_DIAG_MISC_TEB_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling
END SUBROUTINE WRITE_DIAG_MISC_TEB_n
!
END INTERFACE
END MODULE MODI_WRITE_DIAG_MISC_TEB_n
!
!     #################################
      SUBROUTINE WRITE_DIAG_MISC_TEB_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################
!
!!****  *WRITE_DIAG_MISC_TEB* - writes the TEB diagnostic fields
!!
!!    PURPOSE
!!    -------
!!
!!
!!**  METHOD
!!    ------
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
!!      Original    10/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
USE MODI_INIT_IO_SURF_n
USE MODI_WRITE_SURF
USE MODI_END_IO_SURF_n
USE MODD_TEB_n,ONLY : XZ0_TOWN, XTI_BLD
USE MODD_DIAG_MISC_TEB_n,ONLY : LSURF_MISC_BUDGET, LSURF_BUDGETC,          &
                                LRESET_BUDGETC,TIME_BUDGETC,               &
                                XQF_BLD,XFLX_BLD,                          &
                                XQF_TOWN, XDQS_TOWN,XTI_BLD_EQ,XQF_BLDWFR, &
                                XTI_BLDWFR,                                &
                                XRN_ROAD, XH_ROAD, XLE_ROAD, XGFLUX_ROAD,  &
                                XRN_WALL, XH_WALL, XGFLUX_WALL,            &
                                XRN_ROOF, XH_ROOF, XLE_ROOF, XGFLUX_ROOF,  &
                                XRUNOFF, XRUNOFFC
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP          ! IRESP  : return-code if a problem appears
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
CHARACTER(LEN=100):: YCOMMENT       ! Comment string
!
!-------------------------------------------------------------------------------
!
!         Initialisation for IO
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_DIAG_MISC_TEB_N',0,ZHOOK_HANDLE)
CALL INIT_IO_SURF_n(HPROGRAM,'TOWN  ','TEB   ','WRITE')
!
!-------------------------------------------------------------------------------
!
IF (LSURF_MISC_BUDGET) THEN
!
!*       Miscellaneous fields :
!        ----------------------
YRECFM='Z0_TOWN'
YCOMMENT='town roughness length'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XZ0_TOWN(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='XQF_BLD'
YCOMMENT='domestic heating'//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XQF_BLD(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='XQF_BLDWFR'
YCOMMENT='domestic heating'//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XQF_BLDWFR(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='XFLX_BLD'
YCOMMENT='heat flux from bld'//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XFLX_BLD(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='XQF_TOWN'
YCOMMENT='total anthropogenic heat'//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XQF_TOWN(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='XDQS_TOWN'
YCOMMENT='heat storage inside building'//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XDQS_TOWN(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='XTI_BLD_EQ'
YCOMMENT='building internal temperature'//' (°C)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XTI_BLD_EQ(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='XTI_BLDWFR'
YCOMMENT='building internal temperature'//' (°C)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XTI_BLDWFR(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='RN_ROAD'
YCOMMENT=' net radiation at road'//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XRN_ROAD(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='H_ROAD'
YCOMMENT='road sensible heat flux'//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XH_ROAD(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='LE_ROAD'
YCOMMENT='road latent heat flux'//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XLE_ROAD(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='GFLUX_ROAD'
YCOMMENT='net road conduction flux'//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XGFLUX_ROAD(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='RN_WALL'
YCOMMENT='net radiation for wall'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XRN_WALL(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='H_WALL'
YCOMMENT='wall sensible heat flux'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XH_WALL(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='GFLUX_WALL'
YCOMMENT='net wall conduction flux'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XGFLUX_WALL(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='RN_ROOF'
YCOMMENT='net radiation for roof'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XRN_ROOF(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='H_ROOF'
YCOMMENT='roof sensible heat flux'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XH_ROOF(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='LE_ROOF'
YCOMMENT='roof latent heat flux'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XLE_ROOF(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='GFLUX_ROOF'
YCOMMENT='net roof conduction flux'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XGFLUX_ROOF(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='RUNOFF_TWN'
YCOMMENT='X_Y_'//YRECFM//' (kg/m2/s)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XRUNOFF(:),IRESP,HCOMMENT=YCOMMENT)
!
END IF
!
YRECFM='XTI_BLD'
YCOMMENT='building interior temperature'//YRECFM//' (°C)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XTI_BLD(:),IRESP,HCOMMENT=YCOMMENT)
!
!*       5.    Cumulated Energy fluxes 
!
YRECFM='BUDC_TWN'
YCOMMENT=YRECFM//' (-)'
CALL WRITE_SURF(HPROGRAM,YRECFM,LSURF_BUDGETC,IRESP,HCOMMENT=YCOMMENT)
!
IF (LSURF_BUDGETC) THEN
!
YRECFM='RESBUDC_TWN'
YCOMMENT=YRECFM//' (-)'
CALL WRITE_SURF(HPROGRAM,YRECFM,LRESET_BUDGETC,IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='TIME_BUDCTWN'
YCOMMENT=YRECFM//' (date time)'
CALL WRITE_SURF(HPROGRAM,YRECFM,TIME_BUDGETC,IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='RUNOFFC_TWN'
YCOMMENT='X_Y_'//YRECFM//' (kg/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XRUNOFFC(:),IRESP,HCOMMENT=YCOMMENT)
!
ENDIF
!
!-------------------------------------------------------------------------------
!
!         End of IO
!
CALL END_IO_SURF_n(HPROGRAM)
!
IF (LHOOK) CALL DR_HOOK('WRITE_DIAG_MISC_TEB_N',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_DIAG_MISC_TEB_n
