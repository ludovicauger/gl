MODULE E3L_SNOW
  USE ABSTRACT_SNOW,  ONLY: TABSTRACT_SNOW
  
  USE YOMHOOK,        ONLY: LHOOK, DR_HOOK
  USE PARKIND1,       ONLY: JPRB 
  IMPLICIT NONE
  PRIVATE
  
      INTEGER, PARAMETER :: NUM_LAYERS = 3 !< Number of layers in ISBA 3-L snow scheme fixed
      
      TYPE, PUBLIC, EXTENDS( TABSTRACT_SNOW ) :: TE3L_SNOW
            REAL, POINTER, DIMENSION( :    ) :: &
                ALBEDO,     & !< Snow albedo
                
                THRUFAL,    & !< Rate that liquid water leaves snow pack:
                GRND_FLUX,  & !< Soil/snow interface heat flux
                EVAP_COR      !< Evaporation/sublimation correction term
            REAL, POINTER, DIMENSION( :, : ) :: &
                HEAT,       & !< Snow layers heat content
                RHO,        & !< Snow layers averaged density
                SWE,        & !< Snow layers liquid Water Equivalent
                
                LIQ_WATER,  & !< Snow layes liquid water content
                T,          & !< Snow layers temperature
                DZ            !< Snow layers thickness
             
             REAL, POINTER, DIMENSION( : ) :: &
                SOIL_HEAT_COND, &
                SOIL_DZ 
        CONTAINS
            PROCEDURE :: CONSTRUCT           => INIT_E3L
            PROCEDURE :: RUN                 => RUN_E3L
            !PROCEDURE :: REM                 => REM_E3L
            PROCEDURE :: SURF_TEMPERATURE    => SURF_TEMPERATURE_E3L
            PROCEDURE :: EXISTS              => EXISTS_E3L
            PROCEDURE :: HEAT_FLUX_FROM_SNOW => HEAT_FLUX_FROM_SNOW_E3L
            
            PROCEDURE :: PREP                => PREP_E3L
            
            PROCEDURE :: SURF_ALBEDO
            
            PROCEDURE, PRIVATE, PASS :: INTERNAL_RUN
            PROCEDURE :: GET_MODEL_FIELDS
      END TYPE TE3L_SNOW
      
      PUBLIC :: LIFT
  CONTAINS



    FUNCTION LIFT( M ) RESULT( R )
      IMPLICIT NONE
        CLASS( TABSTRACT_SNOW ), POINTER :: M
        TYPE( TE3L_SNOW ),       POINTER :: R
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:LIFT', 0, ZHOOK_HANDLE )
        
        SELECT TYPE( M )
          TYPE IS( TE3L_SNOW )
            R => M
        END SELECT
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:LIFT', 1, ZHOOK_HANDLE )
    END FUNCTION LIFT

    !===========================================================================
    ! Snow PREP taken from ISBA PREP procedure
    !===========================================================================
    SUBROUTINE PREP_E3L( M, HPROGRAM, HATMFILE, HATMFILETYPE, HPGDFILE, HPGDFILETYPE )
      USE MODD_TYPE_SNOW
      USE MODD_PREP_ISBA, ONLY : &
        LSNOW_IDEAL, &
        XWSNOW, XTSNOW, XRSNOW, XASNOW, &
        XSG1SNOW, XSG2SNOW, XHISTSNOW, XAGESNOW
      USE MODD_SNOW_PAR, ONLY : XEMISSN
      USE MODD_SEAFLUX_N, ONLY: XSST, TTIME
      USE MODD_PREP, ONLY: LINTERP

      USE MODI_READ_PREP_ISBA_SNOW
      USE MODI_PREP_HOR_SNOW_FIELDS
      USE MODI_INIT_SNOW_LW
      USE MODI_ABOR1_SFX
      USE MODI_GET_LUOUT

      USE MODN_SIMPL_ICE, ONLY: LINIT_3L_SNOW_ISBA_UNIF
      IMPLICIT NONE
        CLASS( TE3L_SNOW )                 :: M           
        CHARACTER( LEN = * ), INTENT( IN ) :: HPROGRAM    
        CHARACTER( LEN = * ), INTENT( IN ) :: HATMFILE    
        CHARACTER( LEN = * ), INTENT( IN ) :: HATMFILETYPE
        CHARACTER( LEN = * ), INTENT( IN ) :: HPGDFILE    
        CHARACTER( LEN = * ), INTENT( IN ) :: HPGDFILETYPE

        CHARACTER(LEN=6) :: Y_FILETYPE ! type of input file
        CHARACTER(LEN=28) :: Y_FILE     ! name of file
        CHARACTER(LEN=3) :: DUMMY_SNOW
        INTEGER :: DUMMY_LAYERS
        TYPE(SURF_SNOW) :: TSNOW
        REAL, DIMENSION(:), POINTER :: &
            Z_WSNOW, Z_RSNOW, Z_TSNOW, Z_SG1SNOW, &
            Z_SG2SNOW, Z_HISTSNOW, Z_AGESNOW
        REAL :: Z_ASNOW
        INTEGER :: ILUOUT, NPATCH, NUM_POINTS
        LOGICAL :: GUNIF

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:PREP', 0, ZHOOK_HANDLE )

        IF(.NOT.LINIT_3L_SNOW_ISBA_UNIF) THEN
            IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:PREP', 1, ZHOOK_HANDLE )
            RETURN
        END IF

        NPATCH = 1
        NUM_POINTS = SIZE(XSST)

        TSNOW%SCHEME = '3-L'
        TSNOW%NLAYER = 3

        Y_FILE = ''
        Y_FILETYPE = ''

        NULLIFY(Z_WSNOW, Z_RSNOW, Z_TSNOW, Z_SG1SNOW, &
                Z_SG2SNOW, Z_HISTSNOW, Z_AGESNOW)
        ALLOCATE(LINTERP(NUM_POINTS))

        CALL INJECT_SNOW_VARIABLES()

        CALL GET_LUOUT(HPROGRAM, ILUOUT) 

        GUNIF = .TRUE.

        CALL READ_PREP_ISBA_SNOW(HPROGRAM,DUMMY_SNOW,DUMMY_LAYERS,Y_FILE,Y_FILETYPE)
        IF (LEN_TRIM(Y_FILE)>0 .AND. LEN_TRIM(Y_FILETYPE)>0) GUNIF = .FALSE.

        Z_WSNOW      => XWSNOW   
        Z_RSNOW      => XRSNOW   
        Z_TSNOW      => XTSNOW   
        Z_SG1SNOW    => XSG1SNOW 
        Z_SG2SNOW    => XSG2SNOW 
        Z_HISTSNOW   => XHISTSNOW
        Z_AGESNOW    => XAGESNOW

        Z_ASNOW      = XASNOW

        PRINT*, Z_WSNOW   ,Z_RSNOW   ,Z_TSNOW   ,Z_SG1SNOW ,&
        Z_SG2SNOW ,Z_HISTSNOW,Z_AGESNOW 

        IF(.NOT.GUNIF) CALL ABOR1_SFX('Snow-on-ice INJECTION-PREP through external datasets is not supported')

        CALL PREP_HOR_SNOW_FIELDS(HPROGRAM, 'SN_VEG ',                 &
                                  Y_FILE, Y_FILETYPE,                  &
                                  HPGDFILE, HPGDFILETYPE,              &
                                  ILUOUT, GUNIF, NPATCH,               &
                                  NUM_POINTS, TSNOW, TTIME,            &
                                  Z_WSNOW, Z_RSNOW, Z_TSNOW, Z_ASNOW,  &
                                  LSNOW_IDEAL, Z_SG1SNOW,              &
                                  Z_SG2SNOW, Z_HISTSNOW, Z_AGESNOW     )
        CALL INIT_SNOW_LW(XEMISSN,TSNOW)

        DEALLOCATE(Z_WSNOW, Z_RSNOW, Z_TSNOW, Z_SG1SNOW, &
                   Z_SG2SNOW, Z_HISTSNOW, Z_AGESNOW)

        CALL INJECT_SNOW_VARIABLES(O_RESTORE=.TRUE.)
        DEALLOCATE(LINTERP)

        IF(.NOT. ASSOCIATED(M%T)) CALL M%CONSTRUCT(NUM_POINTS)

        M%ALBEDO   (:)   = TSNOW%ALB(:,1)
        M%THRUFAL  (:)   = 0.
        M%GRND_FLUX(:)   = 0.
        M%EVAP_COR (:)   = 0.
        !PRINT*, TSNOW%ALB, Z_ASNOW
        !PRINT*, SIZE(TSNOW%HEAT),SIZE(TSNOW%RHO),SIZE(TSNOW%WSNOW),SIZE(TSNOW%TEMP)

        M%HEAT     (:,:) = TSNOW%HEAT(:,:,1)
        M%RHO      (:,:) = TSNOW%RHO(:,:,1)
        M%SWE      (:,:) = TSNOW%WSNOW(:,:,1)
        M%LIQ_WATER(:,:) = 0.
        M%T        (:,:) = TSNOW%TEMP(:,:,1)
        M%DZ(:,:) = M%SWE(:,:)/M%RHO(:,:)

        DEALLOCATE(TSNOW%WSNOW, TSNOW%HEAT, TSNOW%T, TSNOW%TEMP, TSNOW%RHO, &
            TSNOW%ALB, TSNOW%EMIS, TSNOW%TS, TSNOW%GRAN1, TSNOW%GRAN2, &
            TSNOW%HIST, TSNOW%AGE)

        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:PREP', 1, ZHOOK_HANDLE )
      CONTAINS
        SUBROUTINE INJECT_SNOW_VARIABLES(O_RESTORE)
          USE MODD_PREP_ISBA, ONLY : &
            CFILE_SNOW, CTYPE_SNOW, LSNOW_IDEAL, &
            XWSNOW, XTSNOW, &
            XRSNOW, XASNOW, &
            XSG1SNOW, XSG2SNOW, &
            XHISTSNOW, XAGESNOW
          USE MODD_PREP_SNOW, ONLY : LSNOW_FRAC_TOT
          IMPLICIT NONE
            LOGICAL, OPTIONAL, INTENT(IN) :: O_RESTORE
            
            REAL, DIMENSION(:), POINTER, SAVE :: &
                ZS_WSNOW, ZS_RSNOW, ZS_TSNOW, ZS_SG1SNOW, &
                ZS_SG2SNOW, ZS_HISTSNOW, ZS_AGESNOW
            REAL, SAVE :: Z_ASNOW
            CHARACTER(LEN=28), SAVE :: Y_FILE_SNOW
            CHARACTER(LEN=6), SAVE :: Y_TYPE_SNOW
            LOGICAL, SAVE :: G_SNOW_IDEAL, G_SNOW_FRAC_TOT

            REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
            IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:PREP:INJECT_SNOW_VARIABLES', 0, ZHOOK_HANDLE )
            
            IF(.NOT.PRESENT(O_RESTORE)) THEN
                NULLIFY(ZS_WSNOW, ZS_RSNOW, ZS_TSNOW, ZS_SG1SNOW, &
                        ZS_SG2SNOW, ZS_HISTSNOW, ZS_AGESNOW)
                ALLOCATE(ZS_WSNOW   (SIZE(XWSNOW   )), &
                         ZS_RSNOW   (SIZE(XRSNOW   )), &
                         ZS_TSNOW   (SIZE(XTSNOW   )), &
                         ZS_SG1SNOW (SIZE(XSG1SNOW )), &
                         ZS_SG2SNOW (SIZE(XSG2SNOW )), &
                         ZS_HISTSNOW(SIZE(XHISTSNOW)), &
                         ZS_AGESNOW (SIZE(XAGESNOW ))  )
                ZS_WSNOW    = XWSNOW   
                ZS_RSNOW    = XRSNOW   
                ZS_TSNOW    = XTSNOW   
                ZS_SG1SNOW  = XSG1SNOW 
                ZS_SG2SNOW  = XSG2SNOW 
                ZS_HISTSNOW = XHISTSNOW
                ZS_AGESNOW  = XAGESNOW

                !CALL MOVE_ALLOC( FROM = XWSNOW   , TO = ZS_WSNOW   ) 
                !CALL MOVE_ALLOC( FROM = XRSNOW   , TO = ZS_RSNOW   ) 
                !CALL MOVE_ALLOC( FROM = XTSNOW   , TO = ZS_TSNOW   ) 
                !CALL MOVE_ALLOC( FROM = XSG1SNOW , TO = ZS_SG1SNOW ) 
                !CALL MOVE_ALLOC( FROM = XSG2SNOW , TO = ZS_SG2SNOW ) 
                !CALL MOVE_ALLOC( FROM = XHISTSNOW, TO = ZS_HISTSNOW)
                !CALL MOVE_ALLOC( FROM = XAGESNOW , TO = ZS_AGESNOW )

                Z_ASNOW    =  XASNOW

                Y_FILE_SNOW = CFILE_SNOW
                Y_TYPE_SNOW = CTYPE_SNOW
                G_SNOW_IDEAL= LSNOW_IDEAL

                G_SNOW_FRAC_TOT = LSNOW_FRAC_TOT
            ELSE
                ALLOCATE(XWSNOW   (SIZE(ZS_WSNOW   )), &
                         XRSNOW   (SIZE(ZS_RSNOW   )), &
                         XTSNOW   (SIZE(ZS_TSNOW   )), &
                         XSG1SNOW (SIZE(ZS_SG1SNOW )), &
                         XSG2SNOW (SIZE(ZS_SG2SNOW )), &
                         XHISTSNOW(SIZE(ZS_HISTSNOW)), &
                         XAGESNOW (SIZE(ZS_AGESNOW ))  )
                XWSNOW    = ZS_WSNOW   
                XRSNOW    = ZS_RSNOW   
                XTSNOW    = ZS_TSNOW   
                XSG1SNOW  = ZS_SG1SNOW 
                XSG2SNOW  = ZS_SG2SNOW 
                XHISTSNOW = ZS_HISTSNOW
                XAGESNOW  = ZS_AGESNOW

                DEALLOCATE(ZS_WSNOW,ZS_RSNOW,ZS_TSNOW,ZS_SG1SNOW, &
                           ZS_SG2SNOW,ZS_HISTSNOW,ZS_AGESNOW)

                !CALL MOVE_ALLOC( TO = XWSNOW   , FROM = ZS_WSNOW   ) 
                !CALL MOVE_ALLOC( TO = XRSNOW   , FROM = ZS_RSNOW   ) 
                !CALL MOVE_ALLOC( TO = XTSNOW   , FROM = ZS_TSNOW   ) 
                !CALL MOVE_ALLOC( TO = XSG1SNOW , FROM = ZS_SG1SNOW ) 
                !CALL MOVE_ALLOC( TO = XSG2SNOW , FROM = ZS_SG2SNOW ) 
                !CALL MOVE_ALLOC( TO = XHISTSNOW, FROM = ZS_HISTSNOW)
                !CALL MOVE_ALLOC( TO = XAGESNOW , FROM = ZS_AGESNOW )

                XASNOW    =  Z_ASNOW

                CFILE_SNOW = Y_FILE_SNOW
                CTYPE_SNOW = Y_TYPE_SNOW
                LSNOW_IDEAL= G_SNOW_IDEAL

                LSNOW_FRAC_TOT = G_SNOW_FRAC_TOT
            END IF

            IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:PREP:INJECT_SNOW_VARIABLES', 1, ZHOOK_HANDLE )
        END SUBROUTINE INJECT_SNOW_VARIABLES
    END SUBROUTINE PREP_E3L

    !===========================================================================
    ! Allocate snow variables and set them to no-snow state.
    !===========================================================================
    SUBROUTINE INIT_E3L( THIS, NUM_POINTS )
      USE MODD_SURF_PAR,  ONLY: XUNDEF
      USE MODD_SNOW_PAR,  ONLY: XRHOSMIN_ES
      IMPLICIT NONE
        CLASS( TE3L_SNOW )     :: THIS
        INTEGER, INTENT( IN )  :: NUM_POINTS
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:INIT', 0, ZHOOK_HANDLE )
        
        THIS%NUM_POINTS = NUM_POINTS
        THIS%LOCKED = .FALSE.
        
        ALLOCATE(   &
            THIS%ALBEDO     ( NUM_POINTS ),&
            THIS%THRUFAL    ( NUM_POINTS ),&
            THIS%GRND_FLUX  ( NUM_POINTS ),&
            THIS%EVAP_COR   ( NUM_POINTS ),&
            THIS%HEAT       ( NUM_POINTS, NUM_LAYERS ),&
            THIS%RHO        ( NUM_POINTS, NUM_LAYERS ),&
            THIS%SWE        ( NUM_POINTS, NUM_LAYERS ),&
            THIS%LIQ_WATER  ( NUM_POINTS, NUM_LAYERS ),&
            THIS%T          ( NUM_POINTS, NUM_LAYERS ),&
            THIS%DZ         ( NUM_POINTS, NUM_LAYERS ) &
            )
        
        THIS%ALBEDO    = XUNDEF
        THIS%HEAT      = 0.0
        THIS%RHO       = XRHOSMIN_ES
        THIS%SWE       = 0.0 
        
        THIS%LIQ_WATER = 0.

        THIS%GRND_FLUX = 0.
        THIS%THRUFAL   = 0.
        THIS%EVAP_COR  = 0.

        THIS%T         = XUNDEF
        THIS%DZ        = 0.
        
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:INIT', 1, ZHOOK_HANDLE )
    END SUBROUTINE INIT_E3L
    
    !===========================================================================
    !> Run, wrapper for calling explicit snow scheme.
    !===========================================================================
    SUBROUTINE RUN_E3L( SNOW, T_ICE, FORC, DIAG )
      USE ABSTRACT_MODEL,      ONLY: TFORCING, TICE_DIAG
      
      USE MODD_CSTS,           ONLY: XTT, XLMTT
      USE MODD_SNOW_PAR,       ONLY: XRHOSMAX_ES, XSNOWDMIN, XRHOSMIN_ES
      USE MODD_SURF_PAR,       ONLY: XUNDEF
      
      USE MODI_SNOW3L
      IMPLICIT NONE
        CLASS( TE3L_SNOW )                       :: SNOW!< MODEL
        REAL,                   INTENT( IN     ) :: T_ICE( : )
        TYPE ( TFORCING      ), INTENT( IN     ) :: FORC
        TYPE ( TICE_DIAG     ), INTENT( IN OUT ) :: DIAG
        
        REAL, DIMENSION( SIZE(FORC%TA) ) :: &

            Z_SNOW,        & ! Total snow depth
            Z_SNOW_SWE,    & ! Totoal SWE of snowpack
            Z_SNOWFALL,    & ! Maximum possible snowfall depth
            
            Z_ABLAT_DELTA, &
            Z_MELTFLUX
        INTEGER :: IPOINT
        REAL    :: ABL_FACTOR
        
        INTEGER ::                      &
            NUM_SNOW_POINTS,            &
            SNOW_MASK( SIZE(FORC%TA) )
        INTEGER :: M
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:RUN', 0, ZHOOK_HANDLE )
        
        M = SIZE(FORC%TA)
        
        !-----------------------------------------------------------------------
        ! Calculate points with snow
        
        Z_SNOW    (:) = 0.
        Z_SNOW_SWE(:) = 0.
        
        Z_SNOWFALL    = FORC%PRATE_S*FORC%TSTEP/XRHOSMAX_ES ! maximum possible snowfall depth

        ! Calculate preliminary snow depth (m)
        DO IPOINT = 1, M
            Z_SNOW    ( IPOINT ) = SUM( SNOW%SWE(IPOINT,:)/SNOW%RHO(IPOINT,:) )
            Z_SNOW_SWE( IPOINT ) = SUM( SNOW%SWE(IPOINT,:)                    )
        END DO

        ! Packing: Only call snow model when there is snow on the surface
        !          exceeding a minimum threshold OR if the equivalent
        !          snow depth falling during the current time step exceeds 
        !          this limit.
        !
        ! counts the number of points where the computations will be made

        NUM_SNOW_POINTS = 0
        SNOW_MASK(:)    = 0

        DO IPOINT = 1, M
            IF ( Z_SNOW(IPOINT) >= XSNOWDMIN .OR. Z_SNOWFALL(IPOINT) >= XSNOWDMIN ) THEN
                NUM_SNOW_POINTS = NUM_SNOW_POINTS + 1
                SNOW_MASK( NUM_SNOW_POINTS ) = IPOINT
            END IF
        END DO
        
        IF( NUM_SNOW_POINTS > 0 .AND..NOT. SNOW%LOCKED ) CALL SNOW%INTERNAL_RUN( T_ICE, FORC, DIAG, SNOW_MASK, NUM_SNOW_POINTS )
        
        !---------------------------------------------------------------------------
        ! Remove trace amounts of snow and reinitialize snow prognostic variables
        ! if snow cover is ablated:
        Z_ABLAT_DELTA(:) = 0.
        Z_SNOW       (:) = 0.
        DO IPOINT = 1, M
            Z_SNOW    ( IPOINT ) = SUM( SNOW%SWE(IPOINT,:)/SNOW%RHO(IPOINT,:) )
        END DO
        
        WHERE( Z_SNOW(:) < XSNOWDMIN*1.1 )
            !PTHRUFAL(:)         = ZSNOWSWE_1D(:)/PTSTEP + PSR(:) ! kg m-2 s-1   Conserve mass
            !PSMELTFLUX(:)       = -PTHRUFAL(:)*XLMTT             ! W m-2        Conserve Energy
            !PLEL3L(:)           = 0.0
            !PLES3L(:)           = 0.0
            !PEVAP(:)            = 0.0
            !ZRRSNOW(:)          = 0.0
            Z_ABLAT_DELTA (:) = 1.0
            SNOW%ALBEDO   (:) = XUNDEF

            ! additional heat flux form vanished thin snow
            SNOW%GRND_FLUX(:M) = SNOW%GRND_FLUX(:M) - (Z_SNOW_SWE(:M)/FORC%TSTEP + FORC%PRATE_S)*XLMTT
        END WHERE

        DO IPOINT = 1, M
            ABL_FACTOR = 1.0 - Z_ABLAT_DELTA(IPOINT)
            SNOW%SWE      (IPOINT,:) = ABL_FACTOR * SNOW%SWE      (IPOINT,:)
            SNOW%HEAT     (IPOINT,:) = ABL_FACTOR * SNOW%HEAT     (IPOINT,:)
            SNOW%RHO      (IPOINT,:) = ABL_FACTOR * SNOW%RHO      (IPOINT,:) + ( 1. - ABL_FACTOR ) * XRHOSMIN_ES  
            SNOW%T        (IPOINT,:) = ABL_FACTOR * SNOW%T        (IPOINT,:) + ( 1. - ABL_FACTOR ) * XUNDEF !XTT  
            SNOW%LIQ_WATER(IPOINT,:) = ABL_FACTOR * SNOW%LIQ_WATER(IPOINT,:) + ( 1. - ABL_FACTOR ) * 0. !XUNDEF
            SNOW%DZ       (IPOINT,:) = ABL_FACTOR * SNOW%DZ       (IPOINT,:) + ( 1. - ABL_FACTOR ) * 0. !XUNDEF
        END DO 
        !-----------------------------------------------------------------------
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:RUN', 1, ZHOOK_HANDLE )
    END SUBROUTINE RUN_E3L
    
    !===========================================================================
    !> Actual scheme call
    !===========================================================================
    SUBROUTINE INTERNAL_RUN( SNOW, T_ICE, FORC, DIAG, SNOW_MASK, NUM_SNOW_POINTS )
      USE ABSTRACT_MODEL,      ONLY: TFORCING,      &
                                     TICE_DIAG      
      USE MODD_CSTS,           ONLY: XTT
      USE MODD_SNOW_PAR,       ONLY: XRHOSMAX_ES,   &
                                     XSNOWDMIN,     &
                                     XRHOSMIN_ES,   &
                                     XZ0SN_ICE,     &
                                     XZ0HSN_ICE
      USE MODD_SURF_ATM,       ONLY: XRIMAX
      USE MODD_SURF_PAR,       ONLY: XUNDEF
      USE MODD_TYPE_DATE_SURF, ONLY: DATE_TIME
      
      USE MODE_THERMOS,        ONLY: QSATI
      
      !USE MODI_SNOW3L
      USE MODI_SURFACE_AERO_COND
      USE MODI_SURFACE_CD
      USE MODI_SURFACE_RI
      USE MODI_WIND_THRESHOLD

      USE MODN_SIMPL_ICE,      ONLY: XICE_THICKNESS,&
                                     XICE_DENSITY

      USE SNOW_73
      IMPLICIT NONE
        CLASS( TE3L_SNOW )                       :: SNOW
        REAL,                   INTENT( IN     ) :: T_ICE( : )
        TYPE ( TFORCING      ), INTENT( IN     ) :: FORC
        TYPE ( TICE_DIAG     ), INTENT( IN OUT ) :: DIAG
        INTEGER,                INTENT( IN     ) :: SNOW_MASK( : )
        INTEGER,                INTENT( IN     ) :: NUM_SNOW_POINTS
        
        TYPE( DATE_TIME )                        :: TPTIME    ! Replacement for unused TPTIME dummy argument of SNOW3L() routine
        
        REAL, DIMENSION( NUM_SNOW_POINTS, NUM_LAYERS ) :: &
            ZP_SNOWSWE,     & ! Masked snow water equavalent
            ZP_SNOWDZ,      & ! Masked snow layer thickness
            ZP_SNOWRHO,     & ! Masked snow density
            ZP_SNOWHEAT,    & ! Masked snow heat
            ZP_SNOWTEMP,    & ! Masked snow temperature
            ZP_SNOWLIQ,     & ! Masked snow liquid water
            ZP_SNOWGRAN1,   & ! UNUSED in 3L scheme, passed to snow routine for API compatibility between 3L and CROCUS
            ZP_SNOWGRAN2,   & ! UNUSED in 3L scheme, passed to snow routine for API compatibility between 3L and CROCUS
            ZP_SNOWHIST,    & ! UNUSED in 3L scheme, passed to snow routine for API compatibility between 3L and CROCUS
            ZP_SNOWAGE        ! UNUSED in 3L scheme, passed to snow routine for API compatibility between 3L and CROCUS
        REAL, DIMENSION( NUM_SNOW_POINTS )             ::  &
            ZP_SNOWALB,     &
            ZP_PS,          & ! Surface pressure
            ZP_SRSNOW,      &
            ZP_RRSNOW,      &
            ZP_PSN3L,       &
            ZP_TA,          & ! Air temperature
            ZP_TG,          & ! Grouind temperature (ice surface temperature)
            ZP_SW_RAD,      & ! Short wave radiation flux
            ZP_QA,          & ! Air humidity
            ZP_VMOD,        & ! Wind speed
            ZP_LW_RAD,      & ! Thermal radiation flux
            ZP_RHOA,        & ! Air density
            ZP_UREF,        & ! Reference height for the wind speed
            ZP_EXNS,        & ! Exner function at the surface
            ZP_EXNA,        & ! Exner function at the lowest model level
            ZP_DIRCOSZW,    &
            ZP_ZREF,        & ! Reference height for temperature and humidity
            ZP_Z0NAT,       &
            ZP_Z0HNAT,      &
            ZP_Z0EFF,       &
            ZP_ALB,         & ! Ground albedo
            ZP_SOILCOND,    & ! Ground thermal conductivity
            ZP_D_G,         & ! Thickness of the topmost ground layer
            ZP_THRUFAL,     &
            ZP_GRNDFLUX,    &
            ZP_EVAPCOR,     &
            ZP_RNSNOW,      &
            ZP_HSNOW,       &
            ZP_GFLUXSNOW,   &
            ZP_HPSNOW,      &
            ZP_LES3L,       &
            ZP_LEL3L,       &
            ZP_EVAP,        &
            ZP_EMISNOW,     &
            ZP_CDSNOW,      &
            ZP_USTARSNOW,   &
            ZP_CHSNOW,      &
            ZP_SNOWHMASS,   &
            ZP_VEGTYPE,     & ! Vegetation type, set to indicate no permanent snow
            ZP_PEW_A_COEF,  & ! Implicit coupling coefficient for wind
            ZP_PEW_B_COEF,  & ! Implicit coupling coefficient for wind
            ZP_PET_A_COEF,  & ! Implicit coupling coefficient for temperature
            ZP_PET_B_COEF,  & ! Implicit coupling coefficient for temperature
            ZP_PEQ_A_COEF,  & ! Implicit coupling coefficient for humidity
            ZP_PEQ_B_COEF,  & ! Implicit coupling coefficient for humidity
            ZP_ZENITH,      & ! UNUSED in 3L snow
            ZP_LAT,ZP_LON,  & ! UNUSED in 3L snow
            
            ZP_QSAT, ZP_RI, ZP_CD, ZP_CDN, ZP_RESA, ZP_CH, ZP_AC

        LOGICAL :: OGLACIER
        INTEGER :: JWRK, JJ, JI
        
        INTEGER,SAVE :: I = 0
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:INTERNAL_RUN', 0, ZHOOK_HANDLE )
        
        OGLACIER = .FALSE.
        !-----------------------------------------------------------------------
        ! pack the variables
        DO JJ = 1, NUM_SNOW_POINTS
            JI = SNOW_MASK(JJ)
            ZP_SNOWSWE (JJ,:) = SNOW%SWE           (JI,:)
            ZP_SNOWRHO (JJ,:) = SNOW%RHO           (JI,:)
            ZP_SNOWHEAT(JJ,:) = SNOW%HEAT          (JI,:)
            ZP_SNOWTEMP(JJ,:) = SNOW%T             (JI,:)
            ZP_SNOWLIQ (JJ,:) = SNOW%LIQ_WATER     (JI,:)
            ZP_SNOWDZ  (JJ,:) = SNOW%DZ            (JI,:)

            ZP_SNOWALB (JJ)   = SNOW%ALBEDO        (JI)    
            ZP_PS      (JJ)   = FORC%PSURF         (JI)
            ZP_SRSNOW  (JJ)   = FORC%PRATE_S       (JI)
            ZP_RRSNOW  (JJ)   = FORC%PRATE_R       (JI)
            ZP_PSN3L   (JJ)   = 1.
            ZP_TA      (JJ)   = FORC%TA            (JI)
            ZP_TG      (JJ)   = T_ICE              (JI)
            ZP_SW_RAD  (JJ)   = FORC%SW            (JI)
            ZP_QA      (JJ)   = FORC%QA            (JI)
            ZP_VMOD    (JJ)   = FORC%V             (JI)
            ZP_LW_RAD  (JJ)   = FORC%LW            (JI)
            ZP_RHOA    (JJ)   = FORC%RHOA          (JI)
            ZP_UREF    (JJ)   = FORC%UREF          (JI)
            ZP_EXNS    (JJ)   = FORC%EXNS          (JI)
            ZP_EXNA    (JJ)   = FORC%EXNA          (JI)
            ZP_DIRCOSZW(JJ)   = 1.
            ZP_ZREF    (JJ)   = FORC%ZREF          (JI)
            ZP_Z0NAT   (JJ)   = XZ0SN_ICE
            ZP_Z0HNAT  (JJ)   = XZ0HSN_ICE
            ZP_Z0EFF   (JJ)   = XZ0SN_ICE
            ZP_ALB     (JJ)   = 0.5
            ZP_SOILCOND(JJ)   = SNOW%SOIL_HEAT_COND(JI)
            ZP_D_G     (JJ)   = SNOW%SOIL_DZ       (JI)
            
            ZP_PEW_A_COEF(JJ) = FORC%PPEW_A_COEF   (JI)
            ZP_PET_A_COEF(JJ) = FORC%PPET_A_COEF   (JI)
            ZP_PEQ_A_COEF(JJ) = FORC%PPEQ_A_COEF   (JI)

            ZP_PEW_B_COEF(JJ) = FORC%PPEW_B_COEF   (JI)
            ZP_PET_B_COEF(JJ) = FORC%PPET_B_COEF   (JI)
            ZP_PEQ_B_COEF(JJ) = FORC%PPEQ_B_COEF   (JI)
        END DO
        !-----------------------------------------------------------------------
        ! Replacement for unused arguments
        ZP_LAT       = XUNDEF
        ZP_LON       = XUNDEF
        ZP_ZENITH    = XUNDEF
        
        ZP_SNOWGRAN1 = XUNDEF
        ZP_SNOWGRAN2 = XUNDEF
        ZP_SNOWHIST  = XUNDEF
        ZP_SNOWAGE   = XUNDEF
        !-----------------------------------------------------------------------
        
        ZP_VEGTYPE = 0. ! No permanent snow

        WHERE( SUM( ZP_SNOWRHO(:,:)*ZP_SNOWDZ(:,:), DIM=2 ) >= XICE_THICKNESS*(1024.458 - XICE_DENSITY) )
        !    ZP_SRSNOW = 0.
        END WHERE
        !print*, sum( ZP_SNOWDZ(:,:), DIM=2 )

        WHERE (                                                        &
            ZP_SNOWALB == XUNDEF .OR.                                  &
            (ZP_SNOWALB < .75 .AND. SUM(ZP_SNOWDZ(:,:), DIM=2) > 0.1 .AND. ZP_TA < 270.) &
        ) ZP_SNOWALB = .75

        !ZP_SNOWALB = .85
        !if( any( ZP_SNOWALB == XUNDEF ) ) print*,'----', ZP_SNOWDZ
        !-----------------------------------------------------------------------
        ! conversion of snow heat from J/m3 into J/m2
        WHERE(ZP_SNOWSWE(:,:)>0.) &
            ZP_SNOWHEAT(:,:) = ZP_SNOWHEAT(:,:) / ZP_SNOWRHO (:,:) * ZP_SNOWSWE (:,:)  

        !-----------------------------------------------------------------------
        CALL SNOW3L('RIL', TPTIME, OGLACIER, 'OLD', ZP_PEW_A_COEF, ZP_PEW_B_COEF,   &
                 ZP_PET_A_COEF, ZP_PEQ_A_COEF,ZP_PET_B_COEF, ZP_PEQ_B_COEF,   &
                 ZP_SNOWSWE, ZP_SNOWRHO, ZP_SNOWHEAT, ZP_SNOWALB,             &
                 ZP_SNOWGRAN1, ZP_SNOWGRAN2, ZP_SNOWHIST, ZP_SNOWAGE, FORC%TSTEP, &
                 ZP_PS, ZP_SRSNOW, ZP_RRSNOW, ZP_PSN3L, ZP_TA,ZP_TG,          &
                 ZP_SW_RAD, ZP_QA, ZP_VMOD, ZP_LW_RAD, ZP_RHOA, ZP_UREF,      &
                 ZP_EXNS, ZP_EXNA, ZP_DIRCOSZW, ZP_ZREF, ZP_Z0NAT, ZP_Z0EFF,  &
                 ZP_Z0HNAT, ZP_ALB, ZP_SOILCOND, ZP_D_G, ZP_SNOWLIQ,          &
                 ZP_SNOWTEMP, ZP_SNOWDZ, ZP_THRUFAL, ZP_GRNDFLUX ,ZP_EVAPCOR, &
                 ZP_RNSNOW, ZP_HSNOW, ZP_GFLUXSNOW, ZP_HPSNOW, ZP_LES3L,      &
                 ZP_LEL3L, ZP_EVAP, ZP_RI, ZP_EMISNOW, ZP_CDSNOW, ZP_USTARSNOW,      &
                 ZP_CHSNOW, ZP_SNOWHMASS, ZP_VEGTYPE, ZP_ZENITH, ZP_LAT, ZP_LON)  

        !-----------------------------------------------------------------------
        ! conversion of snow heat from J/m2 into J/m3
        WHERE(ZP_SNOWSWE(:,:)>0.) &
            ZP_SNOWHEAT(:,:) = ZP_SNOWHEAT(:,:)* ZP_SNOWRHO (:,:)  / ZP_SNOWSWE (:,:)  
        !-----------------------------------------------------------------------

        !-----------------------------------------------------------------------
        ! Saturated specified humidity near the ice surface
        ZP_QSAT  = QSATI ( ZP_SNOWTEMP(:,1), ZP_PS )
        !-----------------------------------------------------------------------

        !-----------------------------------------------------------------------
        ! Calculate the drag coefficient for momentum (PCD)

        !   Richardson number
        !CALL SURFACE_RI( ZP_SNOWTEMP(:,1), ZP_QSAT, ZP_EXNS, ZP_EXNA, ZP_TA, ZP_QA, ZP_ZREF, ZP_UREF, ZP_DIRCOSZW, ZP_VMOD, ZP_RI)  
        !ZP_RI(:) = MIN( ZP_RI(:), XRIMAX )

        !   Drag coefficient
        ZP_VMOD = WIND_THRESHOLD( ZP_VMOD, ZP_UREF )
        CALL SURFACE_CD( ZP_RI, ZP_ZREF, ZP_UREF, ZP_Z0NAT, ZP_Z0HNAT , ZP_CD, ZP_CDN)

        !   Drag coefficient for heat and aerodynamical resistance
        CALL SURFACE_AERO_COND( ZP_RI, ZP_ZREF, ZP_UREF, ZP_VMOD, ZP_Z0NAT, ZP_Z0HNAT , ZP_AC, ZP_RESA, ZP_CH )
        !-----------------------------------------------------------------------
        
        !-----------------------------------------------------------------------
        ! unpack variables

        IF( .NOT. SNOW%LOCKED ) THEN
            DO JJ = 1, NUM_SNOW_POINTS
                JI = SNOW_MASK(JJ)
                SNOW%SWE      (JI,:) = ZP_SNOWSWE  (JJ,:)
                SNOW%RHO      (JI,:) = ZP_SNOWRHO  (JJ,:)
                SNOW%HEAT     (JI,:) = ZP_SNOWHEAT (JJ,:)
                SNOW%T        (JI,:) = ZP_SNOWTEMP (JJ,:)
                SNOW%LIQ_WATER(JI,:) = ZP_SNOWLIQ  (JJ,:)
                SNOW%DZ       (JI,:) = ZP_SNOWDZ   (JJ,:)
            END DO

            DO JJ = 1, NUM_SNOW_POINTS
                JI = SNOW_MASK(JJ)
                SNOW%ALBEDO    (JI)   = ZP_SNOWALB  (JJ)            
                SNOW%THRUFAL   (JI)   = ZP_THRUFAL  (JJ)
                SNOW%GRND_FLUX (JI)   = ZP_GRNDFLUX (JJ)
                SNOW%EVAP_COR  (JI)   = ZP_EVAPCOR  (JJ)            
                
                DIAG%PSFTH     (JI)   = ZP_HSNOW    (JJ) ! Sensible heat flux
                DIAG%PSFTQ     (JI)   = ZP_EVAP     (JJ) ! Water vapour flux
                
                DIAG%PUSTAR    (JI)   = ZP_USTARSNOW(JJ)
                DIAG%PCD       (JI)   = ZP_CDSNOW   (JJ)
                DIAG%PCH       (JI)   = ZP_CHSNOW   (JJ)
                
                DIAG%PCDN      (JI)   = ZP_CDN      (JJ)
                DIAG%PQSAT     (JI)   = ZP_QSAT     (JJ)
                DIAG%PRESA     (JI)   = ZP_RESA     (JJ)
                DIAG%PRI       (JI)   = ZP_RI       (JJ)
                
                !------
                !SNOW%GRND_FLUX (JI)   = ZP_GFLUXSNOW(JJ)
                !------
                !PRNSNOW   (JI)   = ZP_RNSNOW   (JJ) ! Net radiatiove flux from snow
                !PHPSNOW   (JI)   = ZP_HPSNOW   (JJ) ! Heat release from rainfall            
                !PEMISNOW  (JI)   = ZP_EMISNOW  (JJ) ! Snow emissivity            
                !PSNOWHMASS(JI)   = ZP_SNOWHMASS(JJ) ! Heat due mass redistribution
            END DO

            I = I + 1

        ELSE

            SNOW%GRND_FLUX (SNOW_MASK(:))  = ZP_GRNDFLUX(:)

        END IF
        
        DIAG%PZ0ICE  = XZ0SN_ICE
        DIAG%PZ0HICE = XZ0HSN_ICE
        !-----------------------------------------------------------------------
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:INTERNAL_RUN', 1, ZHOOK_HANDLE )
    END SUBROUTINE INTERNAL_RUN
    
    !===========================================================================
    !
    !===========================================================================
    SUBROUTINE SURF_TEMPERATURE_E3L( SNOW, TEMP )
      IMPLICIT NONE
        CLASS( TE3L_SNOW )      :: SNOW
        REAL, INTENT( OUT )     :: TEMP( : )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:SURF_TEMPERATURE', 0, ZHOOK_HANDLE )
        
        TEMP = SNOW%T( :, 1 )
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:SURF_TEMPERATURE', 1, ZHOOK_HANDLE )
    END SUBROUTINE SURF_TEMPERATURE_E3L
    
    !===========================================================================
    !
    !===========================================================================
    SUBROUTINE SURF_ALBEDO( SNOW, ALB )
      IMPLICIT NONE
        CLASS( TE3L_SNOW )      :: SNOW
        REAL, INTENT( OUT )     :: ALB( : )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:ALB', 0, ZHOOK_HANDLE )
        
        ALB = SNOW%ALBEDO
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:ALB', 1, ZHOOK_HANDLE )
    END SUBROUTINE SURF_ALBEDO
    
    !===========================================================================
    !
    !===========================================================================
    FUNCTION EXISTS_E3L( SNOW ) RESULT( RES )
      IMPLICIT NONE
        CLASS( TE3L_SNOW )      :: SNOW
        LOGICAL                 :: RES( SNOW%NUM_POINTS )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:EXISTS', 0, ZHOOK_HANDLE )
        
        RES = ANY( SNOW%SWE(:,:) > 0., 2 )
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:EXISTS', 1, ZHOOK_HANDLE )
    END FUNCTION EXISTS_E3L
    
    !===========================================================================
    !
    !===========================================================================
    SUBROUTINE HEAT_FLUX_FROM_SNOW_E3L( SNOW, FLUX )
      IMPLICIT NONE
        CLASS( TE3L_SNOW )      :: SNOW
        REAL,     INTENT( OUT ) :: FLUX( : )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:HEAT_FLUX_FROM_SNOW', 0, ZHOOK_HANDLE )
        
        FLUX = SNOW%GRND_FLUX(:SIZE(FLUX))
        
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:HEAT_FLUX_FROM_SNOW', 1, ZHOOK_HANDLE )
    END SUBROUTINE HEAT_FLUX_FROM_SNOW_E3L
        
    SUBROUTINE GET_MODEL_FIELDS( M, MF )
        USE ABSTRACT_MODEL, ONLY: MODEL_FIELD
        USE MODD_SNOW_PAR,  ONLY: XRHOSMIN_ES
        IMPLICIT NONE
        CLASS( TE3L_SNOW ),               INTENT( IN  ) :: M
        TYPE( MODEL_FIELD ), ALLOCATABLE, INTENT( OUT ) :: MF(:)
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:GET_MODEL_FIELDS', 0, ZHOOK_HANDLE )
        
        ALLOCATE( MF(10) )
        
        MF    = [MODEL_FIELD(                      &
                   'WSNOW_ICE',                    &
                   'Snow water equivalent',        &
                   'Kg/m2',                        &
                   [M%NUM_POINTS, NUM_LAYERS, 0],  &
                   P2 = M%SWE,                     &
                   X_DEFAULT = 0.                  &
                            ),                     &
                 MODEL_FIELD(                      &
                   'RSNOW_ICE',                    &
                   'Snow density',                 &
                   'Kg/m3',                        &
                   [M%NUM_POINTS, NUM_LAYERS, 0],  &
                   P2 = M%RHO,                     &
                   X_DEFAULT = XRHOSMIN_ES         &
                            ),                     &
                 MODEL_FIELD(                      &
                   'HSNOW_ICE',                    &
                   'Snow heat content',            &
                   'Kg/m3',                        &
                   [M%NUM_POINTS, NUM_LAYERS, 0],  &
                   P2 = M%HEAT,                    &
                   X_DEFAULT = 0.                  &
                            ),                     &
                 MODEL_FIELD(                      &
                   'ASNOW_ICE',                    &
                   'Snow albedo',                  &
                   'dimensionless',                &
                   [M%NUM_POINTS, 0, 0],           &
                   P1 = M%ALBEDO                   &
                            ),                     &
                 MODEL_FIELD(                      &
                   'TSNOW_ICE',                    &
                   'Snow temperature',             &
                   'K',                            &
                   [M%NUM_POINTS, NUM_LAYERS, 0],  &
                   .TRUE.,                         &
                   P2 = M%T                        &
                            ),                     &
                 MODEL_FIELD(                      &
                   'DSNOW_ICE',                    &
                   'Snow thickness',               &
                   'm',                            &
                   [M%NUM_POINTS, NUM_LAYERS, 0],  &
                   .TRUE.,                         &
                   P2 = M%DZ,                      &
                   X_DEFAULT = 0.                  &
                            ),                     &
                 MODEL_FIELD(                      &
                   'LWSNOW_ICE',                   &
                   'Snow liquid water',            &
                   'm',                            &
                   [M%NUM_POINTS, NUM_LAYERS, 0],  &
                   .TRUE.,                         &
                   P2 = M%LIQ_WATER,               &
                   X_DEFAULT = 0.                  &
                            ),                     &
                                       
                 MODEL_FIELD( N_CONFIG=[0,0,0], P1 = M%THRUFAL,   L_INTERNAL = .TRUE., X_DEFAULT = 0. ), &
                 MODEL_FIELD( N_CONFIG=[0,0,0], P1 = M%GRND_FLUX, L_INTERNAL = .TRUE., X_DEFAULT = 0. ), &
                 MODEL_FIELD( N_CONFIG=[0,0,0], P1 = M%EVAP_COR,  L_INTERNAL = .TRUE., X_DEFAULT = 0. )  &
                 
                ]
        IF( LHOOK ) CALL DR_HOOK( 'E3L_SNOW:GET_MODEL_FIELDS', 1, ZHOOK_HANDLE )
    END SUBROUTINE GET_MODEL_FIELDS
END MODULE E3L_SNOW
