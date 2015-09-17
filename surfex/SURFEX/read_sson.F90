!     #########
      SUBROUTINE READ_SSO_n(HPROGRAM)
!     ################################
!
!!****  *READ_SSO_n* - routine to read a file for
!!                         physiographic data file of model _n 
!!
!!    PURPOSE
!!    -------
!!       The purpose of this routine is to initialise the 
!!       physiographic data file.
!!
!!
!!**  METHOD
!!    ------
!!      The data are read in the initial surface file :
!!        - 2D physiographic data fields
!!          
!!      It does not read the grid definition. This should have been
!!      read already.
!!
!!    EXTERNAL
!!    --------
!!      
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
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
!!      Original    01/2003
!!      Wastl C.    09/2014  adaptations for orographic shadowing
!!      A. Mary     04/2015    Ororad rewriting
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_ATM_SSO_n,     ONLY : XAVG_ZS, XSIL_ZS, XSSO_STDEV,    &
                                      XSSO_ANIS, XSSO_DIR, XSSO_SLOPE, &
                                      XMIN_ZS, XMAX_ZS,                &
                                      XAOSIP, XAOSIM, XAOSJP, XAOSJM,  &
                                      XHO2IP, XHO2IM, XHO2JP, XHO2JM, & 
                                      XAVG_SLO, XSLOPE, XASPECT, &
                                      XFRAC_DIR, XSLOPE_DIR, &
                                      XSHA_DIR, XSHB_DIR, XHMINS_DIR, XHMAXS_DIR, &
                                      XSVF, LORORAD, NSECTORS
USE MODD_SURF_ATM_n    ,     ONLY : NSIZE_FULL, XSEA
!
!
USE MODI_READ_SURF
!
USE MODD_SURF_PAR, ONLY : XUNDEF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
USE MODI_GET_LUOUT
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
 CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
!*       0.2   Declarations of local variables
!              -------------------------------
!

!
INTEGER           :: IRESP          ! Error code after redding
! 
 CHARACTER(LEN=12) :: YRECFM         ! Name of the article to be read
REAL(KIND=JPRB) :: ZEPS             ! Imposed minimum difference between Hmin and Hmax for the system to have a solution
REAL(KIND=JPRB) :: ZHMAXFRAC        ! Fraction of direct solar radiation seen if zenith == hmax
REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE :: ZDIFF            ! Difference between Hmin and Hmax
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER          :: JK      !loop variable for orographic shadowing
INTEGER :: ILUOUT    ! output listing logical unit
!
!-------------------------------------------------------------------------------
!
!*       2.     Orography :
!               ---------
!
!
IF (LHOOK) CALL DR_HOOK('READ_SSO_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
IF(.NOT.ASSOCIATED(XAVG_ZS)) ALLOCATE(XAVG_ZS(NSIZE_FULL))
YRECFM='AVG_ZS'
 CALL READ_SURF(HPROGRAM,YRECFM,XAVG_ZS(:),IRESP)
!
IF(.NOT.ASSOCIATED(XSIL_ZS)) ALLOCATE(XSIL_ZS(NSIZE_FULL))
YRECFM='SIL_ZS'
 CALL READ_SURF(HPROGRAM,YRECFM,XSIL_ZS(:),IRESP)
!
!
!*       3.     Subgrid Orography :
!               -----------------
!
!
IF(.NOT.ASSOCIATED(XSSO_STDEV)) ALLOCATE(XSSO_STDEV(NSIZE_FULL))
YRECFM='SSO_STDEV'
 CALL READ_SURF(HPROGRAM,YRECFM,XSSO_STDEV(:),IRESP)
WHERE (XSEA(:) == 1.) XSSO_STDEV(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XMIN_ZS)) ALLOCATE(XMIN_ZS(NSIZE_FULL))
YRECFM='MIN_ZS'
 CALL READ_SURF(HPROGRAM,YRECFM,XMIN_ZS(:),IRESP)
!
IF(.NOT.ASSOCIATED(XMAX_ZS)) ALLOCATE(XMAX_ZS(NSIZE_FULL))
YRECFM='MAX_ZS'
 CALL READ_SURF(HPROGRAM,YRECFM,XMAX_ZS(:),IRESP)
!
IF(.NOT.ASSOCIATED(XSSO_ANIS)) ALLOCATE(XSSO_ANIS(NSIZE_FULL))
YRECFM='SSO_ANIS'
 CALL READ_SURF(HPROGRAM,YRECFM,XSSO_ANIS(:),IRESP)
WHERE (XSEA(:) == 1.) XSSO_ANIS(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XSSO_DIR)) ALLOCATE(XSSO_DIR(NSIZE_FULL))
YRECFM='SSO_DIR'
 CALL READ_SURF(HPROGRAM,YRECFM,XSSO_DIR(:),IRESP)
WHERE (XSEA(:) == 1.) XSSO_DIR(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XSSO_SLOPE)) ALLOCATE(XSSO_SLOPE(NSIZE_FULL))
YRECFM='SSO_SLOPE'
 CALL READ_SURF(HPROGRAM,YRECFM,XSSO_SLOPE(:),IRESP)
WHERE (XSEA(:) == 1.) XSSO_SLOPE(:) = XUNDEF
!
!-------------------------------------------------------------------------------
!
!*       3.     Subgrid Orography roughness:
!               ---------------------------
!
!
IF(.NOT.ASSOCIATED(XHO2IP)) ALLOCATE(XHO2IP(NSIZE_FULL))
YRECFM='HO2IP'
 CALL READ_SURF(HPROGRAM,YRECFM,XHO2IP(:),IRESP)
WHERE (XSEA(:) == 1.) XHO2IP(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XHO2JP)) ALLOCATE(XHO2JP(NSIZE_FULL))
YRECFM='HO2JP'
 CALL READ_SURF(HPROGRAM,YRECFM,XHO2JP(:),IRESP)
WHERE (XSEA(:) == 1.) XHO2JP(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XHO2IM)) ALLOCATE(XHO2IM(NSIZE_FULL))
YRECFM='HO2IM'
 CALL READ_SURF(HPROGRAM,YRECFM,XHO2IM(:),IRESP)
WHERE (XSEA(:) == 1.) XHO2IM(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XHO2JM)) ALLOCATE(XHO2JM(NSIZE_FULL))
YRECFM='HO2JM'
 CALL READ_SURF(HPROGRAM,YRECFM,XHO2JM(:),IRESP)
WHERE (XSEA(:) == 1.) XHO2JM(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XAOSIP)) ALLOCATE(XAOSIP(NSIZE_FULL))
YRECFM='AOSIP'
 CALL READ_SURF(HPROGRAM,YRECFM,XAOSIP(:),IRESP)
WHERE (XSEA(:) == 1.) XAOSIP(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XAOSJP)) ALLOCATE(XAOSJP(NSIZE_FULL))
YRECFM='AOSJP'
 CALL READ_SURF(HPROGRAM,YRECFM,XAOSJP(:),IRESP)
WHERE (XSEA(:) == 1.) XAOSJP(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XAOSIM)) ALLOCATE(XAOSIM(NSIZE_FULL))
YRECFM='AOSIM'
 CALL READ_SURF(HPROGRAM,YRECFM,XAOSIM(:),IRESP)
WHERE (XSEA(:) == 1.) XAOSIM(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XAOSJM)) ALLOCATE(XAOSJM(NSIZE_FULL))
YRECFM='AOSJM'
 CALL READ_SURF(HPROGRAM,YRECFM,XAOSJM(:),IRESP)
WHERE (XSEA(:) == 1.) XAOSJM(:) = XUNDEF
IF (LHOOK) CALL DR_HOOK('READ_SSO_N',1,ZHOOK_HANDLE)
!
!
!-------------------------------------------------------------------------------
!
!*       4.     Orographic radiation parameters:
!               -------------------------------
!
IF (LORORAD) THEN

  IF(.NOT.ASSOCIATED(XAVG_SLO)) ALLOCATE(XAVG_SLO(NSIZE_FULL))
  YRECFM='AVG_SLO'
  CALL READ_SURF(HPROGRAM,YRECFM,XAVG_SLO(:),IRESP)
  WHERE (XSEA(:) == 1.) XAVG_SLO(:) = XUNDEF
  !
  IF(.NOT.ASSOCIATED(XSLOPE)) ALLOCATE(XSLOPE(NSIZE_FULL))
  YRECFM='SLOPE'
  CALL READ_SURF(HPROGRAM,YRECFM,XSLOPE(:),IRESP)
  WHERE (XSEA(:) == 1.) XSLOPE(:) = XUNDEF
  !
  IF(.NOT.ASSOCIATED(XASPECT)) ALLOCATE(XASPECT(NSIZE_FULL))
  YRECFM='ASPECT'
  CALL READ_SURF(HPROGRAM,YRECFM,XASPECT(:),IRESP)
  WHERE (XSEA(:) == 1.) XASPECT(:) = XUNDEF
  !
  IF(.NOT.ASSOCIATED(XSLOPE_DIR)) ALLOCATE(XSLOPE_DIR(NSIZE_FULL,NSECTORS))
  DO JK = 1,NSECTORS
  WRITE(YRECFM,"(a9,i0.2)") 'SLOPE_DIR',JK
  CALL READ_SURF(HPROGRAM,YRECFM,XSLOPE_DIR(:,JK),IRESP)
  WHERE (XSEA(:) == 1.) XSLOPE_DIR(:,JK) = XUNDEF
  END DO
  ! 
  IF(.NOT.ASSOCIATED(XFRAC_DIR)) ALLOCATE(XFRAC_DIR(NSIZE_FULL,NSECTORS))
  DO JK = 1,NSECTORS
  WRITE(YRECFM,"(a8,i0.2)") 'FRAC_DIR',JK
  CALL READ_SURF(HPROGRAM,YRECFM,XFRAC_DIR(:,JK),IRESP)
  WHERE (XSEA(:) == 1.) XFRAC_DIR(:,JK) = XUNDEF
  END DO
  !
  IF(.NOT.ASSOCIATED(XSVF)) ALLOCATE(XSVF(NSIZE_FULL))
  YRECFM='SVF'
  CALL READ_SURF(HPROGRAM,YRECFM,XSVF(:),IRESP)
  !
  IF(.NOT.ASSOCIATED(XHMINS_DIR)) ALLOCATE(XHMINS_DIR(NSIZE_FULL,NSECTORS))
  DO JK = 1,NSECTORS
  WRITE(YRECFM,"(a9,i0.2)") 'HMINS_DIR',JK
  CALL READ_SURF(HPROGRAM,YRECFM,XHMINS_DIR(:,JK),IRESP)
  END DO
  !
  IF(.NOT.ASSOCIATED(XHMAXS_DIR)) ALLOCATE(XHMAXS_DIR(NSIZE_FULL,NSECTORS))
  DO JK = 1,NSECTORS
  WRITE(YRECFM,"(a9,i0.2)") 'HMAXS_DIR',JK
  CALL READ_SURF(HPROGRAM,YRECFM,XHMAXS_DIR(:,JK),IRESP)
  END DO
  ! compute and A/B factors for shadowing
  IF(.NOT.ASSOCIATED(XSHA_DIR)) ALLOCATE(XSHA_DIR(NSIZE_FULL,NSECTORS))
  IF(.NOT.ASSOCIATED(XSHB_DIR)) ALLOCATE(XSHB_DIR(NSIZE_FULL,NSECTORS))
  ALLOCATE(ZDIFF(NSIZE_FULL,NSECTORS))
  ZEPS = 0.001
  ZHMAXFRAC = 1.
  ZDIFF(:,:) = XHMAXS_DIR(:,:) - XHMINS_DIR(:,:)
  WHERE (ZDIFF(:,:) < ZEPS)
    XHMAXS_DIR(:,:) = XHMINS_DIR(:,:) + ZEPS
    ZDIFF(:,:) = ZEPS
  END WHERE
  XSHA_DIR(:,:) = ZHMAXFRAC / ZDIFF(:,:)
  XSHB_DIR(:,:) = -XSHA_DIR(:,:) * XHMINS_DIR(:,:)

END IF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_SSO_n