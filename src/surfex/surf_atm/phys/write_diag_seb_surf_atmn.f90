!     ##########################
      MODULE MODI_WRITE_DIAG_SEB_SURF_ATM_n
!     ##########################
INTERFACE
      SUBROUTINE WRITE_DIAG_SEB_SURF_ATM_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling
END SUBROUTINE WRITE_DIAG_SEB_SURF_ATM_n
!
END INTERFACE
END MODULE MODI_WRITE_DIAG_SEB_SURF_ATM_n
!
!     #################################
      SUBROUTINE WRITE_DIAG_SEB_SURF_ATM_n(HPROGRAM)
!     #################################
!
!!****  *WRITE_DIAG_SEB_SURF_ATM_n* - writes surface diagnostics
!!
!!    PURPOSE
!!    -------
!!
!!
!!**  METHOD
!!    ------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      Modified    01/2006 : sea flux parameterization.
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_DIAG_SURF_ATM_n,ONLY : N2M, L2M_MIN_ZS, LSURF_BUDGET,                 &
                                LRAD_BUDGET, LCOEF,                            &
                                XAVG_RN, XAVG_H, XAVG_LE, XAVG_GFLUX,          &
                                XAVG_RI, XAVG_CD, XAVG_CH, XAVG_CE,            &
                                XAVG_T2M, XAVG_Q2M, XAVG_HU2M,                 &
                                XAVG_ZON10M, XAVG_MER10M, XAVG_Z0, XAVG_Z0H,   &
                                XAVG_T2M_MIN_ZS,XAVG_Q2M_MIN_ZS,XAVG_HU2M_MIN_ZS, &
                                XDIAG_UREF, XDIAG_ZREF,                        &
                                XAVG_SWD, XAVG_SWU, XAVG_SWBD, XAVG_SWBU,      &
                                XAVG_LWD, XAVG_LWU, XAVG_FMU, XAVG_FMV
!
USE MODI_INIT_IO_SURF_n
USE MODI_WRITE_SURF
USE MODI_END_IO_SURF_n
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
CHARACTER(LEN=2)  :: YNUM
!
INTEGER           :: JSW
!
!-------------------------------------------------------------------------------
!
!         Initialisation for IO
!
CALL INIT_IO_SURF_n(HPROGRAM,'FULL  ','SURF  ','WRITE')
!
IF (N2M>=1) THEN
!
!*       1.     Richardson number :
!               -----------------
!
YRECFM='RI'
YCOMMENT='X_Y_'//YRECFM
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_RI(:),IRESP,HCOMMENT=YCOMMENT)
!
!
!*       2.     parameters at 2 and 10 meters :
!               -----------------------------
!
YRECFM='T2M'
YCOMMENT='X_Y_'//YRECFM//' (K)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_T2M(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='Q2M'
YCOMMENT='X_Y_'//YRECFM//' (KG/KG)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_Q2M(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='HU2M'
YCOMMENT='X_Y_'//YRECFM//' (KG/KG)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_HU2M(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='ZON10M'
YCOMMENT='X_Y_'//YRECFM//' (M/S)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_ZON10M(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='MER10M'
YCOMMENT='X_Y_'//YRECFM//' (M/S)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_MER10M(:),IRESP,HCOMMENT=YCOMMENT)
!
IF (L2M_MIN_ZS) THEN
  YRECFM='T2M_MIN_ZS'
  YCOMMENT='X_Y_'//YRECFM//' (K)'
  !
  CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_T2M_MIN_ZS(:),IRESP,HCOMMENT=YCOMMENT)
  !
  YRECFM='Q2M_MIN_ZS'
  YCOMMENT='X_Y_'//YRECFM//' (KG/KG)'
  !
  CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_Q2M_MIN_ZS(:),IRESP,HCOMMENT=YCOMMENT)
  !
  YRECFM='HU2M_MIN_ZS'
  YCOMMENT='X_Y_'//YRECFM//' (KG/KG)'
  !
  CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_HU2M_MIN_ZS(:),IRESP,HCOMMENT=YCOMMENT)
END IF
!
END IF
!
!*       3.     Energy fluxes :
!               -------------
!
IF (LSURF_BUDGET) THEN

YRECFM='RN'
YCOMMENT='X_Y_'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_RN(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='H'
YCOMMENT='X_Y_'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_H(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='LE'
YCOMMENT='X_Y_'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_LE(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='GFLUX'
YCOMMENT='X_Y_'//YRECFM//' (W/m2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_GFLUX(:),IRESP,HCOMMENT=YCOMMENT)
!
IF (LRAD_BUDGET) THEN
!        
   YRECFM='SWD'
   YCOMMENT='X_Y_'//YRECFM//' (W/m2)'
   !
   CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_SWD(:),IRESP,HCOMMENT=YCOMMENT)
   !
   YRECFM='SWU'
   YCOMMENT='X_Y_'//YRECFM//' (W/m2)'
   !
   CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_SWU(:),IRESP,HCOMMENT=YCOMMENT)
   !
   YRECFM='LWD'
   YCOMMENT='X_Y_'//YRECFM//' (W/m2)'
   !
   CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_LWD(:),IRESP,HCOMMENT=YCOMMENT)
   !
   YRECFM='LWU'
   YCOMMENT='X_Y_'//YRECFM//' (W/m2)'
   !
   CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_LWU(:),IRESP,HCOMMENT=YCOMMENT)
   !
   DO JSW=1, SIZE(XAVG_SWBD,2)
      YNUM=ACHAR(48+JSW)
      !
      YRECFM='SWD_'//YNUM
      YCOMMENT='X_Y_'//YRECFM//' (W/m2)'
      !
      CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_SWBD(:,JSW),IRESP,HCOMMENT=YCOMMENT)
      !
      YRECFM='SWU_'//YNUM
      YCOMMENT='X_Y_'//YRECFM//' (W/m2)'
      !
      CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_SWBU(:,JSW),IRESP,HCOMMENT=YCOMMENT)
      !
   ENDDO
!
ENDIF
!
YRECFM='FMU'
YCOMMENT='X_Y_'//YRECFM//' (kg/ms2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_FMU(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='FMV'
YCOMMENT='X_Y_'//YRECFM//' (kg/ms2)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_FMV(:),IRESP,HCOMMENT=YCOMMENT)
!
END IF
!
!
!*       4.     Transfer coefficients
!               ---------------------
!
IF (LCOEF) THEN

YRECFM='CD'
YCOMMENT='X_Y_'//YRECFM
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_CD(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='CH'
YCOMMENT='X_Y_'//YRECFM
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_CH(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='CE'
YCOMMENT='X_Y_'//YRECFM
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_CE(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='Z0'
YCOMMENT='X_Y_'//YRECFM
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_Z0(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='Z0H'
YCOMMENT='X_Y_'//YRECFM
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XAVG_Z0H(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='UREF'
YCOMMENT='X_Y_'//YRECFM
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XDIAG_UREF(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='ZREF'
YCOMMENT='X_Y_'//YRECFM
!
CALL WRITE_SURF(HPROGRAM,YRECFM,XDIAG_ZREF(:),IRESP,HCOMMENT=YCOMMENT)
!
END IF
!
!-------------------------------------------------------------------------------
!
!         End of IO
!
CALL END_IO_SURF_n(HPROGRAM)
!
!
END SUBROUTINE WRITE_DIAG_SEB_SURF_ATM_n
