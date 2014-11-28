!     #########
      SUBROUTINE READ_NAM_PGD_OROGRAPHY(HPROGRAM, HZS, HFILETYPE, PUNIF_ZS, &
                                          HOROGTYPE, PENV, OIMP_ZS, &
                                          OSHA_ZS, HFILETYPE_SHA, HFRAC_SHA, HSLO, & !orographic shadowing
                                          PUNIF_SLO, HASP, PUNIF_ASP, HSVF, PUNIF_SVF, &
                                          HLHA, PUNIF_LHA )  

!     ##############################################################
!
!!**** *READ_NAM_PGD_OROGRAPHY* reads namelist for Orography
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    B. Decharme        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    02/2010
!!    09/2014 C. Wastl, ZAMG : adaptations for orographic shadowing
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
!
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODE_POS_SURF
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!                                   
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM    ! Type of program
CHARACTER(LEN=28),   INTENT(OUT)   :: HZS         ! file name for orography
CHARACTER(LEN=6),    INTENT(OUT)   :: HFILETYPE   ! data file type
REAL,                INTENT(OUT)   :: PUNIF_ZS    ! uniform orography
CHARACTER(LEN=3),    INTENT(OUT)   :: HOROGTYPE   ! orogpraphy type 
REAL,                INTENT(OUT)   :: PENV        ! parameter for enveloppe orography:
LOGICAL,             INTENT(OUT)   :: OIMP_ZS     ! Imposed orography from another PGD file
!orographic shadowing
LOGICAL,             INTENT(OUT)   :: OSHA_ZS     ! switch for orographic shadowing
CHARACTER(LEN=28),   INTENT(OUT)   :: HSLO        ! file name for slope for orographic shadowing
CHARACTER(LEN=28),   INTENT(OUT)   :: HASP        ! file name for aspect for orographic shadowing
CHARACTER(LEN=28),   INTENT(OUT)   :: HSVF        ! file name for svf for orographic shadowing
CHARACTER(LEN=28),   INTENT(OUT)   :: HLHA        ! file name for local horizont angle for orographic shadowing
CHARACTER(LEN=6),    INTENT(OUT)   :: HFILETYPE_SHA ! data file type for orographic shadowing
REAL,                INTENT(OUT)   :: PUNIF_SLO   ! uniform slope
REAL,                INTENT(OUT)   :: PUNIF_ASP   ! uniform aspect
REAL,                INTENT(OUT)   :: PUNIF_SVF   ! uniform svf
REAL,                INTENT(OUT)   :: PUNIF_LHA   ! uniform local horizont angle
INTEGER,             INTENT(OUT)   :: HFRAC_SHA   ! number of aspect sections
!                                  
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER                           :: ILUOUT    ! output listing logical unit
INTEGER                           :: ILUNAM    ! namelist file logical unit
LOGICAL                           :: GFOUND    ! flag when namelist is present
!
!*    0.3    Declaration of namelists
!            ------------------------
!
CHARACTER(LEN=28)        :: YZS         ! file name for orography
CHARACTER(LEN=6)         :: YZSFILETYPE ! data file type
REAL                     :: XUNIF_ZS    ! uniform orography
CHARACTER(LEN=3)         :: COROGTYPE   ! orogpraphy type 
!                                       ! 'AVG' : average orography
!                                       ! 'SIL' : silhouette orography
!                                       ! 'ENV' : enveloppe orography
REAL                     :: XENV        ! parameter for enveloppe orography:
!                                       ! zs = avg_zs + XENV * SSO_STEDV
LOGICAL                  :: LIMP_ZS     ! Imposed orography from another PGD file
!orographic shadowing
LOGICAL                  :: LSHA_ZS     ! switch for orographic shadowing
CHARACTER(LEN=6)         :: YSHAFILETYPE  ! data file type
INTEGER                  :: YFRAC_SHA   ! number of aspect sections
CHARACTER(LEN=28)        :: YSLO        ! file name for slope
REAL                     :: XUNIF_SLO   ! uniform slope
CHARACTER(LEN=28)        :: YASP        ! file name for aspect
REAL                     :: XUNIF_ASP   ! uniform aspect
CHARACTER(LEN=28)        :: YSVF        ! file name for svf
REAL                     :: XUNIF_SVF   ! uniform svf
CHARACTER(LEN=28)        :: YLHA        ! file name for local horizont angle
REAL                     :: XUNIF_LHA   ! uniform lha
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
NAMELIST/NAM_ZS/ YZS, YZSFILETYPE, XUNIF_ZS, COROGTYPE, XENV, LIMP_ZS, LSHA_ZS, YSHAFILETYPE, &
                 YFRAC_SHA, YSLO, XUNIF_SLO, YASP, XUNIF_ASP, YSVF, XUNIF_SVF, YLHA, XUNIF_LHA  
!
!-------------------------------------------------------------------------------
!
!*    1.      Initializations of defaults
!             ---------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_NAM_PGD_OROGRAPHY',0,ZHOOK_HANDLE)
XUNIF_ZS       = XUNDEF
YZS            = '                          '
YZSFILETYPE    = '      '
YSHAFILETYPE   = '      '
!
COROGTYPE      = 'ENV'
XENV           = 0.
LIMP_ZS        = .FALSE.
!orographic shadowing
LSHA_ZS        = .FALSE.
YFRAC_SHA      = 8
YSLO           = '                          '
YASP           = '                          '
YSVF           = '                          '
YLHA           = '                          '
XUNIF_SLO      = 0. 
XUNIF_ASP      = 0. 
XUNIF_SVF      = 100. 
XUNIF_LHA      = 0. 
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!-------------------------------------------------------------------------------
!
!*    2.      Reading of namelist
!             -------------------
!
CALL OPEN_NAMELIST(HPROGRAM,ILUNAM)
!
CALL POSNAM(ILUNAM,'NAM_ZS',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_ZS)
!
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
!-------------------------------------------------------------------------------
!
HZS       = YZS       ! file name for orography
HFILETYPE = YZSFILETYPE ! data file type
PUNIF_ZS  = XUNIF_ZS  ! uniform orography
HOROGTYPE = COROGTYPE ! orogpraphy type 
PENV      = XENV      ! parameter for enveloppe orography:
OIMP_ZS   = LIMP_ZS   ! Imposed orography from another PGD file
!orographic shadowing
OSHA_ZS   = LSHA_ZS   ! switch for orographic shadowing
HFRAC_SHA = YFRAC_SHA ! number of direction fractions
HSLO      = YSLO      ! file name for slope
PUNIF_SLO  = XUNIF_SLO  ! uniform slope
HASP      = YASP      ! file name for aspect
PUNIF_ASP  = XUNIF_ASP  ! uniform aspect
HSVF      = YSVF      ! file name for svf
PUNIF_SVF  = XUNIF_SVF  ! uniform svf
HLHA      = YLHA      ! file name for local horizont angle
PUNIF_LHA  = XUNIF_LHA  ! uniform lha
HFILETYPE_SHA = YSHAFILETYPE ! data file type
IF (LHOOK) CALL DR_HOOK('READ_NAM_PGD_OROGRAPHY',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_NAM_PGD_OROGRAPHY
