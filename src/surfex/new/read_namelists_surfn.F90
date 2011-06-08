MODULE MODI_READ_NAMELISTS_SURF_n
!
INTERFACE
!
        SUBROUTINE READ_NAMELISTS_SURF_n(HPROGRAM,HINIT)
                CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM    ! program calling surf. schemes
                CHARACTER(LEN=3),   INTENT(IN)  :: HINIT     ! choice of fields to initialize
        END SUBROUTINE READ_NAMELISTS_SURF_n
!
END INTERFACE
!
END MODULE MODI_READ_NAMELISTS_SURF_n
!
!     #######################################################
SUBROUTINE READ_NAMELISTS_SURF_n(HPROGRAM,HINIT)
!     #######################################################
!
!---------------------------    
!
USE MODN_SURF_ATM_n
!
USE MODN_SSO_n
!
USE MODI_DEFAULT_SSO
!
USE MODI_DEFAULT_CH_SURF_ATM
!
USE MODI_DEFAULT_DIAG_SURF_ATM
!
USE MODI_READ_DEFAULT_SURF_ATM_n
!
USE MODI_READ_SURF_ATM_CONF_n
!
USE MODI_READ_NAMELIST_PREP_SURF_n
!
!------------------------------------
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM    ! program calling surf. schemes
CHARACTER(LEN=3),   INTENT(IN)  :: HINIT     ! choice of fields to initialize
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!---------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_READ_NAMELISTS_SURF_N:READ_NAMELISTS_SURF_N',0,ZHOOK_HANDLE)
CALL DEFAULT_SSO(CROUGH,XFRACZ0)
CALL DEFAULT_CH_SURF_ATM(CCHEM_SURF_FILE,LCH_SURF_EMIS)
!
CALL DEFAULT_DIAG_SURF_ATM(N2M,L2M_MIN_ZS,LSURF_BUDGET,LRAD_BUDGET, &
                             LCOEF, LSURF_VARS,LFRAC,XDIAG_TSTEP,     &
                             LDIAG_GRID,LSURF_BUDGETC,LRESET_BUDGETC, &
                             LPROVAR_TO_DIAG, LSELECT                 )  
!      
CALL READ_DEFAULT_SURF_ATM_n(HPROGRAM) 
!
CALL READ_SURF_ATM_CONF_n(HPROGRAM)    
!       
!---------------------------------------------------------------------------
!PREP
IF (HINIT=='PRE') CALL READ_NAMELIST_PREP_SURF_n(HPROGRAM)
IF (LHOOK) CALL DR_HOOK('MODI_READ_NAMELISTS_SURF_N:READ_NAMELISTS_SURF_N',1,ZHOOK_HANDLE)
!
!------------------------------------------------------------------------------------
END SUBROUTINE READ_NAMELISTS_SURF_n
