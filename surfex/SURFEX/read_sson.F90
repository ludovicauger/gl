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
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_ATM_SSO_n,     ONLY : XAVG_ZS, XSIL_ZS, XSSO_STDEV,    &
                                      XSSO_ANIS, XSSO_DIR, XSSO_SLOPE, &
                                      XMIN_ZS, XMAX_ZS,                &
                                      XAOSIP, XAOSIM, XAOSJP, XAOSJM,  &
                                      XHO2IP, XHO2IM, XHO2JP, XHO2JM, & !orographic shadowing
                                      XAVG_SLO, RSLOPE, FRASP, XAVG_SVF, &
                                      XSHA, XSHB, LSHAD, NFRAC_SHA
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!orographic shadowing
INTEGER          :: isha      !loop variable for orographic shadowing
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
!*       4.     Orographic shadowing:
!               ---------------------------
!
!
!IF (HPROGRAM(1:5)=="AROME")THEN
!OSHAD=TSHAD
!NFRAC_SHA=TFRAC_SHA
!END IF
IF (LSHAD) THEN
IF(.NOT.ASSOCIATED(XAVG_SLO)) ALLOCATE(XAVG_SLO(NSIZE_FULL))
YRECFM='AVG_SLO'
CALL READ_SURF(HPROGRAM,YRECFM,XAVG_SLO(:),IRESP)
WHERE (XSEA(:) == 1.) XAVG_SLO(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(RSLOPE)) ALLOCATE(RSLOPE(NSIZE_FULL,NFRAC_SHA))
DO isha = 1,NFRAC_SHA
WRITE(YRECFM,"(a11,i1)") 'AVG_SLO_DIR',isha
CALL READ_SURF(HPROGRAM,YRECFM,RSLOPE(:,isha),IRESP)
WHERE (XSEA(:) == 1.) RSLOPE(:,isha) = XUNDEF
END DO
!
IF(.NOT.ASSOCIATED(FRASP)) ALLOCATE(FRASP(NSIZE_FULL,NFRAC_SHA))
DO isha = 1,NFRAC_SHA
WRITE(YRECFM,"(a9,i1)") 'FRASP_DIR',isha
CALL READ_SURF(HPROGRAM,YRECFM,FRASP(:,isha),IRESP)
WHERE (XSEA(:) == 1.) FRASP(:,isha) = XUNDEF
END DO
!
IF(.NOT.ASSOCIATED(XAVG_SVF)) ALLOCATE(XAVG_SVF(NSIZE_FULL))
YRECFM='AVG_SVF'
 CALL READ_SURF(HPROGRAM,YRECFM,XAVG_SVF(:),IRESP)
WHERE (XSEA(:) == 1.) XAVG_SVF(:) = XUNDEF
!
IF(.NOT.ASSOCIATED(XSHA)) ALLOCATE(XSHA(NSIZE_FULL,NFRAC_SHA))
DO isha = 1,NFRAC_SHA
WRITE(YRECFM,"(a8,i1)") 'RSHA_DIR',isha
CALL READ_SURF(HPROGRAM,YRECFM,XSHA(:,isha),IRESP)
WHERE (XSEA(:) == 1.) XSHA(:,isha) = XUNDEF
END DO
!
IF(.NOT.ASSOCIATED(XSHB)) ALLOCATE(XSHB(NSIZE_FULL,NFRAC_SHA))
DO isha = 1,NFRAC_SHA
WRITE(YRECFM,"(a8,i1)") 'RSHB_DIR',isha
CALL READ_SURF(HPROGRAM,YRECFM,XSHB(:,isha),IRESP)
WHERE (XSEA(:) == 1.) XSHB(:,isha) = XUNDEF
END DO
END IF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_SSO_n
