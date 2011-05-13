!     ##########################
      MODULE MODI_WRITE_DIAG_MISC_ISBA_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE WRITE_DIAG_MISC_ISBA_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling
END SUBROUTINE WRITE_DIAG_MISC_ISBA_n
!
END INTERFACE
END MODULE MODI_WRITE_DIAG_MISC_ISBA_n
!
!     #################################
      SUBROUTINE WRITE_DIAG_MISC_ISBA_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################
!
!!****  *WRITE_DIAG_MISC_ISBA* - writes the ISBA diagnostic fields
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
!!      B. Decharme   2008  Total Albedo and Total SWI
!!                          Floodplains
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
USE MODI_INIT_IO_SURF_n
USE MODI_WRITE_SURF
USE MODI_END_IO_SURF_n
USE MODD_ISBA_n,          ONLY : NGROUND_LAYER,       &
                                 CRUNOFF, CRAIN,      &
                                 XFSAT, XMUF, XFWET,  &
                                 CPHOTO, LFLOOD,      &
                                 XHFLOOD, XFFLOOD,    &
                                 XWATERTABLED

                                 
USE MODD_AGRI,            ONLY : LAGRIP
USE MODD_DIAG_MISC_ISBA_n,ONLY : LSURF_MISC_BUDGET,   &
                                 XHV  , XAVG_HV   ,   &
                                 XSWI , XAVG_SWI  ,   &
                                 XTSWI , XAVG_TSWI  , &
                                 XPSNG, XAVG_PSNG ,   &
                                 XPSNV, XAVG_PSNV ,   &
                                 XPSN , XAVG_PSN  ,   &
                                 XSEUIL,              &
                                 XGPPD, XRDKD,        &
                                 XALBT, XAVG_ALBT,    &
                                 XTWSNOW, XAVG_TWSNOW,&
                                 XTDSNOW, XAVG_TDSNOW,&
                                 XFFG, XAVG_FFG ,     &
                                 XFFV, XAVG_FFV ,     &
                                 XFF , XAVG_FF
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
CHARACTER(LEN=2)  :: YLVL
CHARACTER(LEN=20) :: YFORM
!
INTEGER           :: JLAYER
!
REAL, DIMENSION(:,:), ALLOCATABLE :: ZWORK
!
!-------------------------------------------------------------------------------
!
!         Initialisation for IO
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_DIAG_MISC_ISBA_N',0,ZHOOK_HANDLE)
CALL INIT_IO_SURF_n(HPROGRAM,'NATURE','ISBA  ','WRITE')
!
!-------------------------------------------------------------------------------
!
IF (LSURF_MISC_BUDGET) THEN
!
!*       2.     Miscellaneous fields :
!               ----------------------
!
!        2.1    Halstead coefficient
!               --------------------
!
YRECFM='HV_ISBA'
YCOMMENT='Halstead coefficient averaged over tile nature'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_HV(:),IRESP,HCOMMENT=YCOMMENT)
!
!        2.2    Snow fractions
!               --------------
!
YRECFM='PSNG_ISBA'
YCOMMENT='snow fraction over ground averaged over tile nature'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_PSNG(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='PSNV_ISBA'
YCOMMENT='snow fraction over vegetation averaged over tile nature'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_PSNV(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='PSN_ISBA'
YCOMMENT='total snow fraction averaged over tile nature'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_PSN(:),IRESP,HCOMMENT=YCOMMENT)
!
!        2.3    Total Albedo
!               --------------
!
YRECFM='TALB_ISBA'
YCOMMENT='total albedo over tile nature'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_ALBT(:),IRESP,HCOMMENT=YCOMMENT)
!
!        2.4    Soil Wetness Index
!               ------------------
!
DO JLAYER=1,NGROUND_LAYER
!
  WRITE(YLVL,'(I2)') JLAYER
!
  YRECFM='SWI_ISBA'//ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
  YFORM='(A29,I1.1,A4)'
  IF (JLAYER >= 10)  YFORM='(A29,I2.2,A4)'
  WRITE(YCOMMENT,FMT=YFORM) 'soil wetness index for layer ',JLAYER,' (-)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_SWI(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='TSWI_ISBA'//ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
  YFORM='(A29,I1.1,A4)'
  IF (JLAYER >= 10)  YFORM='(A29,I2.2,A4)'
  WRITE(YCOMMENT,FMT=YFORM) 'total swi (liquid+solid) for layer ',JLAYER,' (-)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_TSWI(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
!
END DO
!
!        2.4    Snow outputs
!               ------------
!
YRECFM='WSNOW_T_ISBA'
YCOMMENT='X_Y_WSNOW_VEG_TOT (kg/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_TWSNOW(:),IRESP,HCOMMENT=YCOMMENT)
!
!
YRECFM='DSNOW_T_ISBA'
YCOMMENT='X_Y_DSNOW_VEG_TOT (m)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_TDSNOW(:),IRESP,HCOMMENT=YCOMMENT)
!
!
!        2.5    SGH scheme
!               ----------
!
IF(CRUNOFF=='SGH ')THEN
!        
  YRECFM='FSAT_ISBA'
  YCOMMENT='topmodel saturation fraction'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XFSAT(:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='FWET_ISBA'
  YCOMMENT='diagnostic wetland fraction'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XFWET(:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='WATERTABLED'
  YCOMMENT='watertable depth'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XWATERTABLED(:),IRESP,HCOMMENT=YCOMMENT)
!
ENDIF
!
IF(CRAIN=='SGH ')THEN
!
  YRECFM='MUF_ISBA'
  YCOMMENT='fraction of the grid cell reached by the rainfall'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XMUF(:),IRESP,HCOMMENT=YCOMMENT)
!  
ENDIF
!
!        2.6    Flooding scheme
!               ---------------
!
IF(LFLOOD)THEN
!
  YRECFM='FFG_ISBA'
  YCOMMENT='flood fraction over ground averaged over tile nature'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_FFG(:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='FFV_ISBA'
  YCOMMENT='flood fraction over vegetation averaged over tile nature'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_FFV(:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='FF_ISBA'
  YCOMMENT='total flood fraction averaged over tile nature'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_FF(:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='FFLOOD_ISBA'
  YCOMMENT='Grdi-cell potential flood fraction'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XFFLOOD(:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='HF_ISBA'
  YCOMMENT='Floodplains height'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XHFLOOD(:),IRESP,HCOMMENT=YCOMMENT)
!
ENDIF
!
!*       3.     Miscellaneous fields for each patch :
!               -------------------------------------
!
!        3.2    Snow fractions
!               --------------
!
YRECFM='PSNG'
YCOMMENT='snow fraction per patch over ground '
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XPSNG(:,:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='PSNV'
YCOMMENT='snow fraction per patch over vegetation'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XPSNV(:,:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='PSN'
YCOMMENT='total snow fraction per patch'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XPSN(:,:),IRESP,HCOMMENT=YCOMMENT)
!
!        3.3    Flood fractions
!               --------------
!
IF(LFLOOD)THEN
!        
  YRECFM='FFG'
  YCOMMENT='flood fraction per patch over ground '
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XFFG(:,:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='FFV'
  YCOMMENT='flood fraction per patch over vegetation'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XFFV(:,:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='FF'
  YCOMMENT='total flood fraction per patch'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XFF(:,:),IRESP,HCOMMENT=YCOMMENT)
!
ENDIF
!
!        3.4    Total Albedo
!               ------------
!
YRECFM='TALB'
YCOMMENT='total albedo per patch'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XALBT(:,:),IRESP,HCOMMENT=YCOMMENT)
!
!        3.5    Halstead coefficient
!               --------------------
!
YRECFM='HV'
YCOMMENT='Halstead coefficient per patch'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XHV(:,:),IRESP,HCOMMENT=YCOMMENT)
!
!        3.6    Soil Wetness Index
!               ------------------
!
ALLOCATE(ZWORK(SIZE(XSWI,1),SIZE(XSWI,3)))
!
DO JLAYER=1,NGROUND_LAYER
!
  WRITE(YLVL,'(I2)') JLAYER
!
  YRECFM='SWI'//ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
  YFORM='(A39,I1.1,A4)'
  IF (JLAYER >= 10)  YFORM='(A39,I2.2,A4)'
  WRITE(YCOMMENT,FMT=YFORM) 'soil wetness index per patch for layer ',JLAYER,' (-)'
  ZWORK=XSWI(:,JLAYER,:)
  CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='TSWI'//ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
  YFORM='(A39,I1.1,A4)'
  IF (JLAYER >= 10)  YFORM='(A39,I2.2,A4)'
  WRITE(YCOMMENT,FMT=YFORM) 'total swi (liquid+solid) per patch for layer ',JLAYER,' (-)'
  ZWORK=XTSWI(:,JLAYER,:)
  CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HCOMMENT=YCOMMENT)
!
END DO
!
DEALLOCATE(ZWORK)
!
!
!        3.5  Snow outputs 
!        -----------------
!
!
YRECFM='WSNOW_VEGT'
YCOMMENT='X_Y_WSNOW_VEG_TOT (kg/m2) per patch'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XTWSNOW(:,:),IRESP,HCOMMENT=YCOMMENT)
!
!
YRECFM='DSNOW_VEGT'
YCOMMENT='X_Y_DSNOW_VEG_TOT (m) per patch'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XTDSNOW(:,:),IRESP,HCOMMENT=YCOMMENT)
!
!
  IF (CPHOTO/='NON') THEN
!
!        3.7    Gross Primary Production
!               ------------------------
!
  YRECFM='GPP'
  YCOMMENT='gross primary production per patch'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XGPPD(:,:),IRESP,HCOMMENT=YCOMMENT)
!
!        3.8    Dark Respiration
!               ----------------
!
  YRECFM='RDK'
  YCOMMENT='dark respiration per patch'
!
  CALL WRITE_SURF(HPROGRAM,YRECFM,XRDKD(:,:),IRESP,HCOMMENT=YCOMMENT)
!
  END IF
!
END IF
!
IF (LAGRIP) THEN
!
!        3.9    Irrigation threshold
!               --------------------
!
YRECFM='IRRISEUIL'
YCOMMENT='irrigation threshold per patch'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XSEUIL(:,:),IRESP,HCOMMENT=YCOMMENT)
!
ENDIF
!
!-------------------------------------------------------------------------------
!
!         End of IO
!
CALL END_IO_SURF_n(HPROGRAM)
!
IF (LHOOK) CALL DR_HOOK('WRITE_DIAG_MISC_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_DIAG_MISC_ISBA_n
