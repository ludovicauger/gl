!     #########
SUBROUTINE PREP_FLAKE (DTCO, USS, FM, UG, U, &
                       HPROGRAM,HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE)
!     #################################################################################
!
!!****  *PREP_FLAKE* - prepares FLAKE fields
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
!!     S. Malardel
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      S. Riette   06/2009 PREP_FLAKE_SBL has no more argument
!!      E. Kourzeneva 09/2010 (i)  Change the default initialisation,
!!                            (ii) Include the possibility to use 
!!                                 lake climate data
!!------------------------------------------------------------------
!
!
!
USE MODD_SURFEX_n, ONLY : FLAKE_MODEL_t
!
USE MODD_DATA_COVER_n, ONLY : DATA_COVER_t
USE MODD_SURF_ATM_SSO_n, ONLY : SURF_ATM_SSO_t
!
USE MODD_SURF_ATM_GRID_n, ONLY : SURF_ATM_GRID_t
USE MODD_SURF_ATM_n, ONLY : SURF_ATM_t
!
USE MODI_PREP_HOR_FLAKE_FIELD
USE MODI_PREP_VER_FLAKE
USE MODI_PREP_FLAKE_SBL
USE MODI_PREP_OUTPUT_GRID
USE MODI_GET_LUOUT
USE MODI_CLI_LAKE
!
USE MODN_PREP_FLAKE
!
USE MODD_READ_NAMELIST,ONLY : LNAM_READ
USE MODD_SURF_ATM,     ONLY : LVERTSHIFT
USE MODD_PREP,         ONLY : XZS_LS
USE MODD_PREP_FLAKE,   ONLY : LCLIM_LAKE
USE MODD_SURF_PAR,     ONLY : XUNDEF
!
!
USE MODD_FLAKE_GRID_n, ONLY : CGRID, XGRID_PAR, XLAT, XLON
USE modd_flake_parameters, ONLY : &
  tpl_T_f,  & ! Fresh water freezing point [K]
  tpl_T_r,  &! Temperature of maximum density of fresh water [K]
  C_T_min,  &! Minimum value of the shape factor C_T (thermocline)
  C_T_max,  &! Maximum value of the shape factor C_T (thermocline)
  h_ML_min_flk,  &! Minimum mixed-layer depth [m]
  h_Snow_min_flk,  &! Minimum snow thickness [m]
  h_Ice_min_flk,  &! Minimum ice thickness [m]
  H_Ice_max        ! Maximum ice tickness in  

!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
USE MODI_CLEAN_PREP_OUTPUT_GRID
!
USE MODI_ABOR1_SFX
USE MODI_GET_LUOUT
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!
TYPE(DATA_COVER_t), INTENT(INOUT) :: DTCO
TYPE(SURF_ATM_SSO_t), INTENT(INOUT) :: USS
!
TYPE(FLAKE_MODEL_t), INTENT(INOUT) :: FM
TYPE(SURF_ATM_GRID_t), INTENT(INOUT) :: UG
TYPE(SURF_ATM_t), INTENT(INOUT) :: U
!
 CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
 CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
 CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
 CHARACTER(LEN=28),  INTENT(IN)  :: HPGDFILE    ! name of the Atmospheric file
 CHARACTER(LEN=6),   INTENT(IN)  :: HPGDFILETYPE! type of the Atmospheric file
!
!*      0.2    declarations of local variables
!
INTEGER :: ILUOUT
CHARACTER(LEN=6)              :: YFILETYPE ! type of input file
CHARACTER(LEN=28)             :: YFILE     ! name of file
CHARACTER(LEN=6)              :: YFILEPGDTYPE ! type of input file
CHARACTER(LEN=28)             :: YFILEPGD     ! name of file
LOGICAL, DIMENSION(10)  :: GUNIF  ! if all lake fields except TS and T_MNW are given as unified
LOGICAL, DIMENSION(11) :: GFIELD ! if all lake fields except TS are given from the file
LOGICAL :: GUNIF_TS   ! if TS field is given as unified
LOGICAL :: GFIELD_TS  !  if TS field is given from the file
LOGICAL :: GFILE      ! if file name exists in the namelist
LOGICAL :: GSAME_GRID ! if flake grid is the same as the grid in the file to read 
LOGICAL :: GUNIF_G    ! if in general we use unified fields
LOGICAL :: GPROFILE   ! if there is possible to give a temperature profile for a stratified lake (.TRUE.) 
                      ! or just mixed lakes are possible 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------------
!
!*      1.     Default of configuration
!
!
IF (LHOOK) CALL DR_HOOK('PREP_FLAKE',0,ZHOOK_HANDLE)
 CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
 CALL PREP_OUTPUT_GRID(UG, U, &
                       ILUOUT,FM%FG%CGRID,FM%FG%XGRID_PAR,FM%FG%XLAT,FM%FG%XLON)
!
!-------------------------------------------------------------------------------------
!
!
!*      2.     Reading and horizontal interpolations
!
!
IF (.NOT.LCLIM_LAKE) THEN

!              First reading the configuration and defining the setup

  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'TS     ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF_TS)
  GFILE = YFILETYPE/='      '
  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'T_SNOW ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF(1))
  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'T_ICE  ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF(2))
  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'T_WML  ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF(3))
  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'T_BOT  ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF(4))
  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'T_B1   ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF(5))
  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'CT     ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF(6))
  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'H_SNOW ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF(7))
  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'H_ICE  ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF(8))
  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'H_ML   ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF(9))
  CALL READ_PREP_FLAKE_CONF(HPROGRAM,'H_B1   ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,&
                          HATMFILE,HATMFILETYPE,HPGDFILE,HPGDFILETYPE,ILUOUT,GUNIF(10))

  IF(ALL(GUNIF)) THEN
    GUNIF_G = .TRUE.
    GPROFILE = .TRUE.
    WRITE(ILUOUT,*) "WARNING! The unified profile for lakes is taken from the namelist."
    WRITE(ILUOUT,*) "WARNING! The profile will be checked for the constrains, some values might be changed!"   
    WRITE(ILUOUT,*) "WARNING! TS will be defined from the profile, might be changed!"    
  ELSE
    IF(GUNIF_TS) THEN
      GUNIF_G = .TRUE.
      GPROFILE = .FALSE.
      WRITE(ILUOUT,*) "WARNING! At least one of lake profile variables was not indicated, so set the mixed profile!"  
    ELSE
      IF(GFILE) THEN
        GUNIF_G = .FALSE.

        WRITE(ILUOUT,*) "WARNING! The routine PREP_CHECK_FLAKE_FIELD is missing. Please add it and enable tests"
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'TS     ',YFILE,YFILETYPE,GFIELD_TS,GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'T_SNOW ',YFILE,YFILETYPE,GFIELD(1),GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'T_ICE  ',YFILE,YFILETYPE,GFIELD(2),GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'T_WML  ',YFILE,YFILETYPE,GFIELD(3),GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'T_MNW  ',YFILE,YFILETYPE,GFIELD(4),GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'T_BOT  ',YFILE,YFILETYPE,GFIELD(5),GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'T_B1   ',YFILE,YFILETYPE,GFIELD(6),GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'CT     ',YFILE,YFILETYPE,GFIELD(7),GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'H_SNOW ',YFILE,YFILETYPE,GFIELD(8),GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'H_ICE  ',YFILE,YFILETYPE,GFIELD(9),GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'H_ML   ',YFILE,YFILETYPE,GFIELD(10),GSAME_GRID)
        !CALL PREP_CHECK_FLAKE_FIELD(HPROGRAM,'H_B1   ',YFILE,YFILETYPE,GFIELD(11),GSAME_GRID)

        IF(ALL(GFIELD)) THEN
          IF(GSAME_GRID) THEN
            GPROFILE = .TRUE.
            WRITE(ILUOUT,*) "WARNING! The profile for lakes is taken from the input file."
            WRITE(ILUOUT,*) "WARNING! The profile will be checked for the constrains, some values might be changed!"  
            WRITE(ILUOUT,*) "WARNING! TS will be defined from the profile, might be changed!"
          ELSE
            IF(GFIELD_TS) THEN
              GPROFILE = .FALSE.
              WRITE(ILUOUT,*) "WARNING! Impossible to interpolate lake profiles in horisontal!"
              WRITE(ILUOUT,*) "So, interoplate only the surface temperature and start from lakes mixed down to the bottom"
            ELSE
              CALL ABOR1_SFX('PREP_FLAKE: IMPOSSIBLE TO INTERPOLATE THE LAKE PROFILES IN HOR, BUT THE TS IS NOT GIVEN!') 
            END IF
          END IF
        ELSE
          IF(GFIELD_TS) THEN
            GPROFILE = .FALSE.
            WRITE(ILUOUT,*) "WARNING! At least one of lake profile variables was not indicated, so set the mixed profile!"  
          ELSE
            CALL ABOR1_SFX('PREP_FLAKE: IN THE FILE, SOME OF LAKE VARIABLES IS MISSING AND TS IS ALSO MISSING!') 
          END IF
        END IF
      ELSE
        CALL ABOR1_SFX('PREP_FLAKE: SOME OF LAKE VARIABLES IS MISSING, TS IS ALSO MISSING, FILE NAME IS NOT GIVEN!')      
      END IF
    END IF
  END IF 

!
!*      2.0    Large scale orography
!
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'ZS     ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
!
!*      2.1    FLake variables
!
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'TS     ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_SNOW ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_ICE  ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_WML  ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_MNW  ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_BOT  ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_B1   ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'CT     ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'H_SNOW ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'H_ICE  ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'H_ML   ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
  CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'H_B1   ',YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,GUNIF_G,GPROFILE)
ELSE
  ! Initialize
  GUNIF_G=.FALSE.
ENDIF

!-------------------------------------------------------------------------------------
!
 CALL CLEAN_PREP_OUTPUT_GRID
!
!*      2.2    Roughness
!
ALLOCATE(FM%F%XZ0(SIZE(FM%F%XTS)))
FM%F%XZ0 = 0.001
!
!*      2.2    Friction velocity
!
ALLOCATE(FM%F%XUSTAR(SIZE(FM%F%XTS)))
FM%F%XUSTAR = 0.
!
!-------------------------------------------------------------------------------------

!
!*      3.     Vertical interpolations of all variables
!
IF (.NOT.LCLIM_LAKE) THEN
  IF (LVERTSHIFT)THEN   
    IF (GPROFILE) THEN
      WRITE(ILUOUT,*) "WARNING: Vertical shift for the lake temperature profile is impossible!"
      IF(GUNIF_G) THEN
        WRITE(ILUOUT,*) "WARNING: So, set the mixed profiles from the shifted surface temperature." 
        IF(.NOT.GUNIF_TS) THEN  
          WHERE(XH_SNOW > 0.0)
            XTS(:) = XT_SNOW(:)
          END WHERE
          WHERE(XH_SNOW == 0.0 .AND. XH_ICE > 0.0)
            XTS(:) = XT_ICE(:)
          END WHERE
          WHERE(XH_SNOW == 0.0 .AND. XH_ICE == 0.0)
            XTS(:) = XT_WML(:)
          ENDWHERE
        END IF
        CALL PREP_VER_FLAKE
        GPROFILE=.FALSE.
        WRITE(ILUOUT,*) "WARNING: If you want to keep stratification in lakes, set LVERTSHIFT = F."  
      ELSE
        WRITE(ILUOUT,*) "WARNING: Vertical shift for lakes will be skipped even with LVERTSHIFT = F."  
      END IF
    ELSE
      CALL PREP_VER_FLAKE
    END IF
  END IF
  DEALLOCATE(XZS_LS)
ENDIF
!
!-------------------------------------------------------------------------------------
!
!*      4.    Compute T_MNW and give the default profile if needed 
!              or read data from climate files 
!
IF (LCLIM_LAKE) THEN

  ALLOCATE(XTS(SIZE(XLAT)))
  ALLOCATE(XT_SNOW(SIZE(XLAT))) 
  ALLOCATE(XT_ICE(SIZE(XLAT)))  
  ALLOCATE(XT_WML(SIZE(XLAT)))
  ALLOCATE(XT_MNW(SIZE(XLAT))) 
  ALLOCATE(XT_BOT(SIZE(XLAT)))  
  ALLOCATE(XT_B1(SIZE(XLAT)))
  ALLOCATE(XCT(SIZE(XLAT)))  
  ALLOCATE(XH_SNOW(SIZE(XLAT)))  
  ALLOCATE(XH_ICE(SIZE(XLAT)))
  ALLOCATE(XH_ML(SIZE(XLAT)))
  ALLOCATE(XH_B1(SIZE(XLAT)))  

 CALL CLI_LAKE

  GPROFILE =.TRUE.
END IF

IF (GPROFILE) THEN
  WHERE(XH_SNOW > 0.0)
    XTS(:) = XT_SNOW(:)
  END WHERE
  WHERE(XH_SNOW == 0.0 .AND. XH_ICE > 0.0)
    XTS(:) = XT_ICE(:)
  END WHERE
  WHERE(XH_SNOW == 0.0 .AND. XH_ICE == 0.0)
    XTS(:) = XT_WML(:)
  ENDWHERE
END IF

! Check constraints for the profiles,
! make corrections according to the constratints
! and calculate the mean water temperature in case of unified profiles
IF(GPROFILE) THEN
  WHERE (XH_ML < 0.0)
    XH_ML = 0.0
  END WHERE 
  WHERE (XH_ML > XWATER_DEPTH)
    XH_ML = XWATER_DEPTH
  END WHERE
  WHERE (XCT < C_T_min)
    XCT = C_T_min
  END WHERE
  WHERE (XCT > C_T_max )
    XCT = C_T_max
  END WHERE
  WHERE (XT_BOT < tpl_T_f )
    XT_BOT = tpl_T_f
  END WHERE
  IF (GUNIF_G) THEN 
! in case of unified profiles, calculate the mean water temperature
    WHERE (XT_WML < tpl_T_f)
      XT_WML = tpl_T_f
    END WHERE
    WHERE(XH_ML >= XWATER_DEPTH-h_ML_min_flk)
      XT_MNW = XT_WML
    ELSEWHERE
      XT_MNW = XT_WML-(XT_WML-XT_BOT)*(1.-XH_ML/XWATER_DEPTH)*XCT
    END WHERE
  ELSE
! in case of the input file, calculate the mixed layer temperature
    WHERE (XT_MNW < tpl_T_f)
      XT_MNW = tpl_T_f
    END WHERE
    WHERE(XH_ML >= XWATER_DEPTH-h_ML_min_flk)
      XT_WML = XT_MNW
    ELSEWHERE
      XT_WML = (XT_MNW-(1.-XH_ML/XWATER_DEPTH)*XCT*XT_BOT)/ &
               (1.-(1.-XH_ML/XWATER_DEPTH)*XCT)
      WHERE (XT_WML < tpl_T_f)
        XT_WML = tpl_T_f
        XT_MNW=XT_WML-(XT_WML-XT_BOT)*(1.-XH_ML/XWATER_DEPTH)*XCT
      END WHERE   
    END WHERE    
  END IF
  WHERE (XH_SNOW < h_Snow_min_flk)
  XH_SNOW=0.0   
    XT_SNOW = tpl_T_f
  END WHERE
  WHERE (XT_SNOW > tpl_T_f)
    XT_SNOW = tpl_T_f
  END WHERE
  WHERE (XH_ICE < h_Ice_min_flk)
    XH_SNOW = 0.0
    XT_SNOW = tpl_T_f
    XH_ICE = 0.0
    XT_ICE = tpl_T_f
  END WHERE
  WHERE(XH_ICE > H_Ice_max)
    XH_ICE = H_Ice_max
  END WHERE
  WHERE (XT_ICE > tpl_T_f)
    XT_ICE = tpl_T_f
  END WHERE
  WHERE (XH_ICE > h_Ice_min_flk)
    XT_WML = tpl_T_f
    WHERE (XT_WML == XT_BOT)
      XH_ML = 0.0
      XCT = C_T_min
      XT_MNW = XT_WML 
    END WHERE
    WHERE (XH_ML >= XWATER_DEPTH-h_ML_min_flk)
      XH_ML = 0.0
      XCT = C_T_min
      XT_MNW = XT_WML 
      XT_BOT = XT_WML      
    END WHERE
! was from Dmitrii's code, but then corrected
 !   WHERE (XT_MNW > tpl_T_r)
 !     XT_MNW = tpl_T_r 
 !   END WHERE
    WHERE (XT_BOT > tpl_T_r .OR. XT_MNW > tpl_T_r)
      XT_BOT = tpl_T_r
      XT_MNW=XT_WML-(XT_WML-XT_BOT)*(1.-XH_ML/XWATER_DEPTH)*XCT 
    END WHERE
  ELSEWHERE
! Ensure mixing
    WHERE (XH_ML >= XWATER_DEPTH-h_ML_min_flk)
      XH_ML = XWATER_DEPTH
      XCT = C_T_min
      XT_WML = XT_MNW
      XT_BOT = XT_MNW
    END WHERE
! Avoid temperature of maximum density crossover
    WHERE ((XT_WML <= tpl_T_r .AND. XT_BOT > tpl_T_r).OR. &
           (XT_WML >= tpl_T_r .AND. XT_BOT < tpl_T_r))
      XT_BOT = tpl_T_r
      XT_MNW=XT_WML-(XT_WML-XT_BOT)*(1.-XH_ML/XWATER_DEPTH)*XCT 
    END WHERE
! Avoid inversion
    WHERE ((XT_WML <= tpl_T_r .AND. XT_BOT < XT_WML).OR. &
           (XT_WML >= tpl_T_r .AND. XT_BOT > XT_WML))
      XH_ML = XWATER_DEPTH
      XCT = C_T_min
      XT_WML = XT_MNW
      XT_BOT = XT_MNW
    END WHERE
  END WHERE
END IF

IF(.NOT.GPROFILE) THEN
  XT_WML=MAX(XTS(:),tpl_T_f) 
  XT_SNOW=MIN(XTS(:),tpl_T_f)
  XT_ICE=MIN(XTS(:),tpl_T_f)
  XH_B1=5.0 
  XCT=C_T_min
  XH_SNOW=0.0   
  WHERE (XTS <= tpl_T_f)
   XT_BOT= tpl_T_r
   XT_B1= tpl_T_r - 0.1
   XH_ICE=0.01
   XH_ML=XWATER_DEPTH/2.
   XT_MNW=XT_WML-(XT_WML-XT_BOT)*(1.-XH_ML/XWATER_DEPTH)*XCT
  ELSEWHERE
   FM%F%XT_BOT=FM%F%XTS
   FM%F%XT_B1=FM%F%XTS-0.1
   FM%F%XH_ICE=0.0
   FM%F%XH_ML=FM%F%XWATER_DEPTH
   FM%F%XT_MNW=FM%F%XTS 
  END WHERE
END IF
!
!-------------------------------------------------------------------------------------
!
!*      6.     Preparation of SBL air variables
!
FM%F%LSBL = LWAT_SBL
IF (FM%F%LSBL) CALL PREP_FLAKE_SBL(FM%FG, FM%FSB)
IF (LHOOK) CALL DR_HOOK('PREP_FLAKE',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE PREP_FLAKE
