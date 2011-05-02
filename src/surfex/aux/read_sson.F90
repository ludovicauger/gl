!     ##########################
      MODULE MODI_READ_SSO_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE READ_SSO_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
END SUBROUTINE READ_SSO_n
!
END INTERFACE
END MODULE MODI_READ_SSO_n
!
!     ################################
      SUBROUTINE READ_SSO_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_ATM_SSO_n,     ONLY : XAVG_ZS, XSIL_ZS, XSSO_STDEV,    &
                                    XSSO_ANIS, XSSO_DIR, XSSO_SLOPE, &
                                    XMIN_ZS, XMAX_ZS,                &
                                    XAOSIP, XAOSIM, XAOSJP, XAOSJM,  &
                                    XHO2IP, XHO2IM, XHO2JP, XHO2JM
USE MODD_SURF_ATM_n    ,     ONLY : NSIZE_FULL
!
!
USE MODI_READ_SURF
!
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
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
!
!-------------------------------------------------------------------------------
!
!*       2.     Orography :
!               ---------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SSO_N',0,ZHOOK_HANDLE)
ALLOCATE(XAVG_ZS(NSIZE_FULL))
YRECFM='AVG_ZS'
CALL READ_SURF(HPROGRAM,YRECFM,XAVG_ZS(:),IRESP)
!
ALLOCATE(XSIL_ZS(NSIZE_FULL))
YRECFM='SIL_ZS'
CALL READ_SURF(HPROGRAM,YRECFM,XSIL_ZS(:),IRESP)
!
!
!*       3.     Subgrid Orography :
!               -----------------
!
!
ALLOCATE(XSSO_STDEV(NSIZE_FULL))
YRECFM='SSO_STDEV'
CALL READ_SURF(HPROGRAM,YRECFM,XSSO_STDEV(:),IRESP)
!
ALLOCATE(XMIN_ZS(NSIZE_FULL))
YRECFM='MIN_ZS'
CALL READ_SURF(HPROGRAM,YRECFM,XMIN_ZS(:),IRESP)
!
ALLOCATE(XMAX_ZS(NSIZE_FULL))
YRECFM='MAX_ZS'
CALL READ_SURF(HPROGRAM,YRECFM,XMAX_ZS(:),IRESP)
!
ALLOCATE(XSSO_ANIS(NSIZE_FULL))
YRECFM='SSO_ANIS'
CALL READ_SURF(HPROGRAM,YRECFM,XSSO_ANIS(:),IRESP)
!
ALLOCATE(XSSO_DIR(NSIZE_FULL))
YRECFM='SSO_DIR'
CALL READ_SURF(HPROGRAM,YRECFM,XSSO_DIR(:),IRESP)
!
ALLOCATE(XSSO_SLOPE(NSIZE_FULL))
YRECFM='SSO_SLOPE'
CALL READ_SURF(HPROGRAM,YRECFM,XSSO_SLOPE(:),IRESP)
!
!-------------------------------------------------------------------------------
!
!*       3.     Subgrid Orography roughness:
!               ---------------------------
!
!
ALLOCATE(XHO2IP(NSIZE_FULL))
YRECFM='HO2IP'
CALL READ_SURF(HPROGRAM,YRECFM,XHO2IP(:),IRESP)
!
ALLOCATE(XHO2JP(NSIZE_FULL))
YRECFM='HO2JP'
CALL READ_SURF(HPROGRAM,YRECFM,XHO2JP(:),IRESP)
!
ALLOCATE(XHO2IM(NSIZE_FULL))
YRECFM='HO2IM'
CALL READ_SURF(HPROGRAM,YRECFM,XHO2IM(:),IRESP)
!
ALLOCATE(XHO2JM(NSIZE_FULL))
YRECFM='HO2JM'
CALL READ_SURF(HPROGRAM,YRECFM,XHO2JM(:),IRESP)
!
ALLOCATE(XAOSIP(NSIZE_FULL))
YRECFM='AOSIP'
CALL READ_SURF(HPROGRAM,YRECFM,XAOSIP(:),IRESP)
!
ALLOCATE(XAOSJP(NSIZE_FULL))
YRECFM='AOSJP'
CALL READ_SURF(HPROGRAM,YRECFM,XAOSJP(:),IRESP)
!
ALLOCATE(XAOSIM(NSIZE_FULL))
YRECFM='AOSIM'
CALL READ_SURF(HPROGRAM,YRECFM,XAOSIM(:),IRESP)
!
ALLOCATE(XAOSJM(NSIZE_FULL))
YRECFM='AOSJM'
CALL READ_SURF(HPROGRAM,YRECFM,XAOSJM(:),IRESP)
!
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_SSO_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SSO_n

