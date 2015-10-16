MODULE SIMPLE_ICE
! This module implements simple ice scheme, according to interface defined in 
! abstract_ice module. This simple scheme based on assumption of constant ice
! thickness and properties. Prognostic variable --- ice temperature.
!
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original  04/2014
  USE ABSTRACT_ICE, ONLY: TABSTRACT_ICE
  
  USE YOMHOOK,    ONLY: LHOOK, DR_HOOK
  USE PARKIND1,   ONLY: JPRB  
  IMPLICIT NONE
  
  PRIVATE
  
    TYPE, PUBLIC, EXTENDS( TABSTRACT_ICE ) :: TSIMPLE_ICE      
        INTEGER ::       &
            NUM_LAYERS 
        REAL, DIMENSION( :, : ), POINTER :: &
            Z,     &               !< Depth of lower boundary for each vertical layer.
            DZ,    &               !< Thickness of each layer.
            Z_DIFF,&               !< Distance between two layers.
            T => NULL ()           !< Mean temperature of ice layers.
         REAL, PRIVATE, POINTER          :: &
            HEAT_COND(:) => NULL() !< Pointer for providing information about ice heat 
                                   !! conductivity to snow model. (In the case of using '3-L' snow scheme.)
      CONTAINS
        PROCEDURE :: CONSTRUCT        => CONSTRUCT_ICE !< Allocate model variables, initialize model grid.
        PROCEDURE :: RUN              => RUN_ICE
        PROCEDURE :: SURF_TEMPERATURE => SURF_ICE
        
        PROCEDURE :: PREP             => ICE_PREP
        
        PROCEDURE :: SURF_ALB
        
        PROCEDURE, PASS :: RELEASE
        PROCEDURE, PASS :: GET_MODEL_FIELDS
    END TYPE TSIMPLE_ICE
    
  CONTAINS
    !===========================================================================
    ! Calculate initial fields for SIMPLE_ICE scheme. Currently only uniform
    ! prescribed profile supported.
    !===========================================================================
    SUBROUTINE ICE_PREP( M, HPROGRAM, HATMFILE, HATMFILETYPE, HPGDFILE, HPGDFILETYPE )


      USE MODD_TYPE_DATE_SURF
      USE MODD_CSTS,           ONLY: XTTSI, XTTS, XTT, XPI
      USE MODD_SURF_PAR,       ONLY: XUNDEF
      USE MODD_SEAFLUX_N,      ONLY: XSST, XSIC, LHANDLE_SIC, LSIC_FROM_FILE, &
                                     LMISSING_ICE_VARIABLES

      USE MODD_PREP,           ONLY: CINGRID_TYPE, CINTERP_TYPE

      USE MODD_GRID_GAUSS,     ONLY: NINLA, NINLO
      USE MODD_GRID_AROME,     ONLY: NX,    NY

      USE MODD_SEAFLUX_GRID_N, ONLY: CGRID_SEA      => CGRID, &
                                     XGRID_PAR_SEA  => XGRID_PAR, &
                                     XLAT_SEA       => XLAT, &
                                     XLON_SEA       => XLON
      USE MODN_PREP_SEAFLUX,   ONLY: CFILE_SIC, CTYPE_SIC
    
      USE MODE_POS_SURF
      
      USE MODI_ABOR1_SFX

      USE MODI_GET_LUOUT
      USE MODI_OPEN_NAMELIST
      USE MODI_CLOSE_NAMELIST
      USE MODI_LIN_SPACE
      USE MODI_PREP_GRIB_GRID
      USE MODI_HOR_INTERPOL
      USE MODI_PREP_OUTPUT_GRID
      USE MODI_CLEAN_PREP_OUTPUT_GRID
      
      USE MODI_SIGNED_DISTANCE_FIELD

      USE NN_EXTRAPOLATE
      IMPLICIT NONE
        CLASS( TSIMPLE_ICE )               :: M           
        CHARACTER( LEN = * ), INTENT( IN ) :: HPROGRAM    
        CHARACTER( LEN = * ), INTENT( IN ) :: HATMFILE    
        CHARACTER( LEN = * ), INTENT( IN ) :: HATMFILETYPE
        CHARACTER( LEN = * ), INTENT( IN ) :: HPGDFILE    
        CHARACTER( LEN = * ), INTENT( IN ) :: HPGDFILETYPE
         
        INTEGER :: INAM, ILUOUT
        LOGICAL :: GFOUND
        
        REAL, ALLOCATABLE   :: TMP(:)
        INTEGER             :: NUM_VALS, N
        
        INTEGER             :: I, IBEG, IEND
        
        REAL, ALLOCATABLE   :: XICE_TUNIF( : ),           &
                               XSIC_DRIVEN_MIN_SIC,       &
                               XSIC_DRIVEN_MAX_SIC,       &
                               XSIC_DRIVEN_MIN_THICKNESS
        LOGICAL             :: LINIT_FROM_SST,            &
                               LFAKE_PREP,                &
                               LPREP_ONLY_NEW_ICE,        &
                               LEXTRAPOLATE_FROM_FORECAST,&
                               LSIC_DRIVEN_THICKNESS

        CHARACTER(LEN = 255):: CFORECAST_GRIB
        
        REAL                :: Z_THRESHOLD,               &
                               Z_SURF_TEMP

        CHARACTER( LEN = 6 ):: YINMODEL ! model from which GRIB file originates
        TYPE( DATE_TIME )   :: TZTIME_GRIB    ! current date and time

        REAL, POINTER       :: Z_FC_SIC_RAW (:),          &
                               Z_FC_TICE_RAW(:),          &
                               Z_LONS_RAW   (:),          &
                               Z_LATS_RAW   (:),          &
                               Z_SIC_RAW    (:)

        REAL, POINTER       :: Z_FC_SIC     (:,:),        &
                               Z_FC_TICE    (:,:),        &
                               Z_LONS       (:,:),        &  
                               Z_LATS       (:,:),        &

                               Z_UN         (:,:),        &
                               Z_UNX        (:,:),        &
                               Z_UNY        (:,:),        &
                               Z_DX         (:,:),        &
                               Z_DY         (:,:)

                               
        REAL, ALLOCATABLE   :: Z_SDF              (:,:),  &
                               Z_INTERPOLATED_TICE(:,:),  &
                               Z_INTERPOLATED_SIC (:,:),  &
                               Z_INTERPOLATED_SDF (:,:),  &
                               Z_INTERPOLATED_LONS(:,:),  &
                               Z_INTERPOLATED_LATS(:,:)

        REAL                :: Z_MEAN

        INTEGER :: IL, JL

        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        NAMELIST /NAM_PREP_SIMPLE_ICE/  &
            XICE_TUNIF,                 &
            LINIT_FROM_SST,             &
            LFAKE_PREP,                 &
            LPREP_ONLY_NEW_ICE,         &
            LEXTRAPOLATE_FROM_FORECAST, &
            CFORECAST_GRIB
        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:PREP', 0, ZHOOK_HANDLE )
        N = 0

        NULLIFY(Z_FC_SIC_RAW , &
                Z_FC_TICE_RAW, &
                Z_LONS_RAW   , &
                Z_LATS_RAW   , &
                Z_SIC_RAW    , &
                Z_FC_SIC     , &
                Z_FC_TICE    , &
                Z_LONS       , &
                Z_LATS       , &
                Z_UN         , &
                Z_UNX        , &
                Z_UNY        , &
                Z_DX         , &
                Z_DY           )

        !-----------------------------------------------------------------------
        ! Namelist standard values
        LINIT_FROM_SST             = .FALSE.
        LFAKE_PREP                 = .FALSE.
        LPREP_ONLY_NEW_ICE         = .FALSE.
        LEXTRAPOLATE_FROM_FORECAST = .FALSE.
        !-----------------------------------------------------------------------

        !-----------------------------------------------------------------------
        ! Read namelist with prep options for SIMPLE_ICE scheme
        CALL OPEN_NAMELIST( HPROGRAM, INAM  )
        CALL GET_LUOUT    ( HPROGRAM, ILUOUT)
        
        CALL POSNAM( INAM, 'NAM_PREP_SIMPLE_ICE', GFOUND, ILUOUT )
        IF( GFOUND ) READ( UNIT = INAM, NML = NAM_PREP_SIMPLE_ICE )
        CALL CLOSE_NAMELIST( HPROGRAM, INAM )
        !-----------------------------------------------------------------------

        IF( LHANDLE_SIC ) THEN
            IF(.NOT. LSIC_FROM_FILE) THEN
                !During PREP step XSIC not allocated yet.
                !In ASSIM step XSIC already allocated.
                IF(.NOT. ASSOCIATED(XSIC)) ALLOCATE( XSIC(SIZE(XSST)) )
                WHERE( XSST(:) > XTT - 1 )
                    XSIC = 0.
                ELSEWHERE
                    XSIC = (XTT - 1.0 - XSST)/0.6
                END WHERE
                WHERE( XSIC > 1. ) XSIC = 1.
            END IF
        END IF
        
        !-----------------------------------------------------------------------
        ! Prepare ice and snow models without setting it's state
        IF( .NOT. ASSOCIATED(M%T) ) THEN
            CALL M%CONSTRUCT( SIZE( XSST ) )
            CALL M%GET_MODEL_FIELDS( M%MF )
        END IF
        !-----------------------------------------------------------------------
        ALLOCATE( XICE_TUNIF( M%NUM_LAYERS ), TMP( M%NUM_LAYERS + 2 ) )
        
        WRITE(*,'(A)') REPEAT('-', LEN(HPROGRAM)     + &
                                   LEN(HATMFILE)     + &
                                   LEN(HATMFILETYPE) + &
                                   LEN(HPGDFILE)     + &
                                   LEN(HPGDFILETYPE) + 5 )
        WRITE(*,'(5(A,"|"))')  HPROGRAM, HATMFILE, HATMFILETYPE, HPGDFILE, HPGDFILETYPE
        
        XICE_TUNIF = XUNDEF
        
        IF( LFAKE_PREP ) THEN
            WRITE(*,*) 'FAKE PREP: do nothing...'
            IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:PREP', 1, ZHOOK_HANDLE )
            RETURN
        END IF

        IF( LINIT_FROM_SST .AND. LEXTRAPOLATE_FROM_FORECAST ) THEN
            WRITE(*,*) 'Incompatible options: LINIT_FROM_SST and LEXTRAPOLATE_FROM_FORECAST...'
            WRITE(*,*) 'Switching to LEXTRAPOLATE_FROM_FORECAST...'
            LEXTRAPOLATE_FROM_FORECAST = .TRUE.
            LINIT_FROM_SST             = .FALSE.
            WRITE(*,*) 'Done'
        END IF

        IF( LEXTRAPOLATE_FROM_FORECAST.AND.(.NOT.LHANDLE_SIC.OR..NOT.LSIC_FROM_FILE) ) THEN
            CALL ABOR1_SFX( 'For use of LEXTRAPOLATE_FROM_FORECAST, option LSIC_FROM_FILE should be enabled' )
        END IF
        
        !-----------------------------------------------------------------------
        ! Perfrom ice fileds preparations
        FILL_BY_UNIFORM: IF( .NOT. ALL( XICE_TUNIF == XUNDEF) ) THEN
            WRITE( *, * ) 'Filling ice by the uniform prescribed profile...'
            NUM_VALS = COUNT( XICE_TUNIF /= XUNDEF )
            
            IF( NUM_VALS == 1 ) THEN
                !No ice profile, only mean temperature.
                M%T = XICE_TUNIF(1) 
            ELSE
                CALL LIN_SPACE( 1., REAL(NUM_VALS), [( REAL(N), N = 1, M%NUM_LAYERS )], M%Z( 1, : ) )
                ! Linear interpolation from given profile to model grid.
                DO I = 1, NUM_VALS - 1
                    IBEG = COUNT( M%Z( 1, : ) < I     )
                    IEND = COUNT( M%Z( 1, : ) < I + 1 )
                    
                    IF( IEND == M%NUM_LAYERS - 1 ) IEND = M%NUM_LAYERS
                    
                    CALL LIN_SPACE( XICE_TUNIF(I), XICE_TUNIF(I+1), [REAL(I),M%Z(1,IBEG+1:IEND),I+1.], TMP(:2 + IEND - IBEG) )
                    DO N = 1, M%NUM_POINTS
                        M%T(N, IBEG+1:IEND) = TMP(2:1 + IEND - IBEG)
                    END DO 
                END DO
            END IF
            WRITE(*,*) 'Done'

            N = M%NUM_POINTS
        ELSE FILL_BY_UNIFORM
            !Try other possiblities to prepare ice initial conditions.
            INIT_FROM_SST: IF( LINIT_FROM_SST ) THEN
                WRITE( *, * ) 'Clearing melted ice...'                
                IF( LHANDLE_SIC ) THEN

                    CALL M%REM( XSIC == 0. )
                    Z_SURF_TEMP = REAL( COUNT( XSST < XTTSI ) )
                    IF( Z_SURF_TEMP > 0. ) THEN
                        Z_SURF_TEMP = SUM( XSST, MASK = XSST < XTTSI )/Z_SURF_TEMP
                        WRITE(*,*) 'Mean ice surface temperature: ', Z_SURF_TEMP
                    ELSE
                        Z_SURF_TEMP = XTTSI
                        WRITE(*,*) 'Grid cells fully covered by ice not found.'
                    END IF
                ELSE
                    CALL M%REM(XSST > XTTS)
                END IF
                WRITE( *, * ) 'Filling ice by the SST data...'
                N = 0
                DO I = 1, M%NUM_POINTS
                    IF( .NOT. LHANDLE_SIC ) THEN
                        Z_THRESHOLD = XTTS
                        Z_SURF_TEMP = XSST(I)
                    END IF
                    IF ( LHANDLE_SIC ) THEN
                        IF( XSIC(I) > 0. .AND. ( .NOT. LPREP_ONLY_NEW_ICE .OR. M%T(I,1) == XUNDEF ) ) THEN
                            CALL LIN_SPACE(                                     &
                                XSST(I),                                        &
                                XTTSI,                                          &
                                [M%Z(I,:) - .5*M%DZ(I,:), M%Z(I,M%NUM_LAYERS)], &
                                TMP(:M%NUM_LAYERS + 1)                          )
                            M%T(I,:) = TMP(:M%NUM_LAYERS)
                            N = N + 1
                        END IF
                    ELSE
                        IF( XSST(I) < Z_THRESHOLD .AND. ( .NOT. LPREP_ONLY_NEW_ICE .OR. M%T(I,1) == XUNDEF ) ) THEN
                            CALL LIN_SPACE(                                     &
                                Z_SURF_TEMP,                                    &
                                XTTSI,                                          &
                                [M%Z(I,:) - .5*M%DZ(I,:), M%Z(I,M%NUM_LAYERS)], &
                                TMP(:M%NUM_LAYERS + 1)                          )
                            M%T(I,:) = TMP(:M%NUM_LAYERS)
                            N = N + 1
                        END IF
                    END IF
                END DO
            END IF INIT_FROM_SST

            EXTRAPOLATE_FROM_FORECAST: IF( LEXTRAPOLATE_FROM_FORECAST .AND. .NOT. LMISSING_ICE_VARIABLES) THEN
                !READ ICE TEMPERATURE AND SIC FROM PREVIOUS FORECAST
                WRITE(*,*) 'Extrapolating ice temperatures from old ice border to new ice...'
                CALL PREP_GRIB_GRID( CFORECAST_GRIB, ILUOUT, YINMODEL,CINGRID_TYPE,TZTIME_GRIB)
                WRITE(*,*) 'Reading SIC from ' //TRIM( CFORECAST_GRIB )//'...'
                cALL READ_FROM_GRIB( CFORECAST_GRIB, ILUOUT, YINMODEL, 720, Z_FC_SIC_RAW, Z_LATS_RAW, Z_LONS_RAW )
                WRITE(*,*) 'Reading TICE from '//TRIM( CFORECAST_GRIB )//'...'
                CALL READ_FROM_GRIB( CFORECAST_GRIB, ILUOUT, YINMODEL, 731, Z_FC_TICE_RAW )

                WHERE( Z_FC_SIC_RAW > 1 .OR. Z_FC_SIC_RAW < 0. ) Z_FC_SIC_RAW = 0.

                PRINT*,NX,NY, COUNT(Z_FC_SIC_RAW > 0.) 

                HAVE_FORECASTED_ICE: IF( COUNT(Z_FC_SIC_RAW > 0.) == 0 ) THEN

                    WRITE(*,*) 'Previous forecast has no sea ice...'
                    WRITE(*,*) 'Setting temperature of new ice to freezing point...'

                    N = 0
                    DO I = 1, M%NUM_POINTS
                        IF( XSIC(I) > 0. .AND. ( .NOT. LPREP_ONLY_NEW_ICE .OR. M%T(I,1) == XUNDEF ) ) THEN

                            M%T(I,:) = XTTSI
                            N = N + 1
                        END IF
                    END DO
                ELSE HAVE_FORECASTED_ICE
                    Z_FC_SIC ( 1:NX, 1:NY ) => Z_FC_SIC_RAW (:)
                    Z_FC_TICE( 1:NX, 1:NY ) => Z_FC_TICE_RAW(:)
                    Z_LATS   ( 1:NX, 1:NY ) => Z_LATS_RAW   (:)
                    Z_LONS   ( 1:NX, 1:NY ) => Z_LONS_RAW   (:)



                    ALLOCATE( Z_SDF( NX, NY ) )

                    CALL SIGNED_DISTANCE_FIELD( Z_FC_SIC > 0, Z_SDF )
                    
                    DO N = 1, 5
                        DO JL = 2, NY - 1
                            DO IL = 2, NX - 1
                                Z_SDF(IL,JL) =(Z_SDF(IL  ,JL  ) + &
                                               Z_SDF(IL+1,JL  ) + &
                                               Z_SDF(IL-1,JL  ) + &
                                               Z_SDF(IL  ,JL+1) + &
                                               Z_SDF(IL  ,JL-1) + &
                                               Z_SDF(IL+1,JL+1) + &
                                               Z_SDF(IL-1,JL-1) + &
                                               Z_SDF(IL+1,JL-1) + &
                                               Z_SDF(IL-1,JL+1) )/9.
                            END DO
                        END DO
                    END DO
        
                    WHERE( Z_FC_TICE > 300 .OR. Z_FC_TICE < 150 ) Z_FC_TICE = XTTSI
                    CALL NEAREST_NEIGHBOUR_EXTRAPOLATE( Z_FC_TICE_RAW, Z_LONS_RAW, Z_LATS_RAW, O_MASK = Z_FC_SIC_RAW > 0  )
                    !---------------------------------------------------------------
                    ! Interpolate to current model domain (or subdomain for parallel run)
                    ALLOCATE( Z_INTERPOLATED_TICE(M%NUM_POINTS,1), &
                              Z_INTERPOLATED_SIC (M%NUM_POINTS,1), &
                              Z_INTERPOLATED_SDF (M%NUM_POINTS,1) )

                    CALL PREP_OUTPUT_GRID(ILUOUT,CGRID_SEA,XGRID_PAR_SEA,XLAT_SEA,XLON_SEA)

                    Z_FC_TICE( 1:NX*NY, 1:1 ) => Z_FC_TICE_RAW(:)
                    Z_FC_SIC ( 1:NX*NY, 1:1 ) => Z_FC_SIC_RAW (:)
                    

                    CALL HOR_INTERPOL( ILUOUT, Z_FC_TICE, Z_INTERPOLATED_TICE )
                    CALL HOR_INTERPOL( ILUOUT, Z_FC_SIC,  Z_INTERPOLATED_SIC  )

                    CALL HOR_INTERPOL( ILUOUT, RESHAPE( Z_SDF, [NX*NY,1] ),  Z_INTERPOLATED_SDF  )
                    WHERE( .NOT. Z_INTERPOLATED_SIC(:,1) > 0 ) &
                        Z_INTERPOLATED_TICE(:,1) = Z_INTERPOLATED_TICE(:,1)*EXP(.1*(XSIC - 1.)*ABS(Z_INTERPOLATED_SDF(:,1))) + &
                                                   XTTSI*(1. -              EXP(.1*(XSIC - 1.)*ABS(Z_INTERPOLATED_SDF(:,1))))

                    CALL CLEAN_PREP_OUTPUT_GRID
                    !---------------------------------------------------------------

                    !---------------------------------------------------------------
                    ! Calculate temperature of new ice 
                    N = 0
                    DO I = 1, M%NUM_POINTS
                        IF( XSIC(I) > 0. .AND. ( .NOT. LPREP_ONLY_NEW_ICE .OR. M%T(I,1) == XUNDEF ) ) THEN
                            CALL LIN_SPACE(                                     &
                                Z_INTERPOLATED_TICE(I,1),                       &
                                XTTSI,                                          &
                                [M%Z(I,:) - .5*M%DZ(I,:), M%Z(I,M%NUM_LAYERS)], &
                                TMP(:M%NUM_LAYERS + 1)                          )
                            M%T(I,:) = TMP(:M%NUM_LAYERS)
                            N = N + 1
                        END IF
                    END DO
                    !---------------------------------------------------------------

                    DEALLOCATE( Z_SDF, Z_INTERPOLATED_TICE, &
                                       Z_INTERPOLATED_SIC,  &
                                       Z_INTERPOLATED_SDF   )

                END IF HAVE_FORECASTED_ICE
            END IF EXTRAPOLATE_FROM_FORECAST

            WRITE(*,*) 'Done for', N, 'point(s) of', M%NUM_POINTS
        END IF FILL_BY_UNIFORM
        !-----------------------------------------------------------------------
        
        DEALLOCATE( XICE_TUNIF, TMP )
        
        IF ( ASSOCIATED(M%SNOW) ) THEN
            ALLOCATE( M%SNOW%MF( SIZE(M%MF) ) )
            M%SNOW%MF = M%MF
            
            CALL M%SNOW%PREP( HPROGRAM, HATMFILE, HATMFILETYPE, HPGDFILE, HPGDFILETYPE )
        END IF
        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:PREP', 1, ZHOOK_HANDLE )
      CONTAINS
        SUBROUTINE READ_FROM_GRIB( HGRIB, KLUOUT, HINMODEL, NLEV, PFLD, PLATS, PLONS )
          USE MODD_SURF_PAR,   ONLY: XUNDEF
          USE MODD_PREP,       ONLY: CINGRID_TYPE
          USE MODI_ABOR1_SFX

          USE GRIB_API,        ONLY: KINDOFINT

          USE MODE_READ_GRIB,  ONLY: READ_GRIB

          IMPLICIT NONE
!
            CHARACTER( LEN = * ), INTENT(IN)  :: HGRIB     ! Grib file name
            INTEGER,              INTENT(IN)  :: KLUOUT    ! logical unit of output listing
            CHARACTER( LEN = 6 ), INTENT(IN)  :: HINMODEL  ! Grib originating model
            INTEGER,              INTENT(IN)  :: NLEV
            REAL, DIMENSION(:),   POINTER     :: PFLD
            REAL, DIMENSION(:),   POINTER, OPTIONAL :: PLATS,     &
                                                       PLONS      ! 

            INTEGER                           :: IL, JL, NUNDEF
            INTEGER(KIND=KINDOFINT)           :: IRET

            INTEGER :: ILTYPE, ILEV1

            CHARACTER( LEN = 4 ) :: CLEV
            
            REAL(KIND=JPRB) :: ZHOOK_HANDLE

            !-------------------------------------------------------------------
            IF (LHOOK) CALL DR_HOOK('SIMPLE_ICE:PREP:READ_FROM_GRIB',0,ZHOOK_HANDLE)
            WRITE(CLEV,'(I3)') NLEV

            IF (HINMODEL=='ALADIN') THEN
                ILTYPE = 105
                ILEV1  = NLEV
                IF(PRESENT( PLATS ).AND.PRESENT( PLONS )) THEN
                    CALL READ_GRIB(HGRIB,KLUOUT,11,IRET,PFLD, KLTYPE = ILTYPE, KLEV1=ILEV1, PLATS = PLATS, PLONS = PLONS)
                ELSE
                    CALL READ_GRIB(HGRIB,KLUOUT,11,IRET,PFLD, KLTYPE = ILTYPE, KLEV1=ILEV1                              )
                END IF
                IF (IRET /= 0) CALL ABOR1_SFX('SIMPLE_ICE:PREP:READ_FROM_GRIB: ' // CLEV //'FIELD MISSING ')
            ELSE
              CALL ABOR1_SFX('SIMPLE_ICE:PREP:READ_FROM_GRIB:OPTION NOT SUPPORTED '//HINMODEL)
            END IF
            !
            IF (LHOOK) CALL DR_HOOK('SIMPLE_ICE:PREP:READ_FROM_GRIB',1,ZHOOK_HANDLE)
        END SUBROUTINE READ_FROM_GRIB
    END SUBROUTINE ICE_PREP
    
    !===========================================================================
    ! Allocate model variables, setup model grid.
    !===========================================================================
    SUBROUTINE CONSTRUCT_ICE( THIS, NUM_POINTS )
      USE E3L_SNOW, ONLY: TE3L_SNOW, &
                          LIFT
      USE THEORETIC_SNOW , ONLY: TTHEORETIC_SNOW
    
      USE MODD_SURF_PAR,  ONLY: XUNDEF 
      USE MODN_SEAFLUX_N, ONLY: NICE_LAYER
      USE MODN_SIMPL_ICE, ONLY: XICE_THICKNESS, &
                                LICE_HAS_SNOW,  &
                                CICE_SNOW      
      USE MODI_ABOR1_SFX
      USE MODI_SET_GRID
      USE MODI_LIN_SPACE
      USE MODI_READ_SURF
      IMPLICIT NONE
        CLASS( TSIMPLE_ICE )               :: THIS       !< Ice model
        INTEGER, INTENT( IN )              :: NUM_POINTS !< Number of grid cells
        
        INTEGER               :: N, I
        REAL                  :: Z_SKIN

        REAL                  :: Z_ICE_THICKNESS( NUM_POINTS )
        
        TYPE( TE3L_SNOW ), POINTER :: S
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:CONSTRUCT', 0, ZHOOK_HANDLE )
        
        !CALL THIS%RELEASE()

        THIS%NUM_POINTS = NUM_POINTS
        THIS%NUM_LAYERS = NICE_LAYER

        ALLOCATE( THIS%Z     ( NUM_POINTS, NICE_LAYER ),  &
                  THIS%DZ    ( NUM_POINTS, NICE_LAYER ),  &
                  THIS%Z_DIFF( NUM_POINTS, NICE_LAYER ),  &
                  THIS%T     ( NUM_POINTS, NICE_LAYER )   )

        !-----------------------------------------------------------------------
        ! Snow scheme initialization
        NULLIFY( THIS%SNOW )
        IF( LICE_HAS_SNOW ) THEN
            SELECT CASE( CICE_SNOW )
              CASE ('3-L') ! Coupling with ISBA explicit snow scheme
                ALLOCATE( TE3L_SNOW :: THIS%SNOW )
                ALLOCATE( THIS%HEAT_COND(THIS%NUM_POINTS) )
                
                S => LIFT( THIS%SNOW ) ! Lift snow from generic to specific level
                
                S%SOIL_DZ        => THIS%Z(:,1)            
                S%SOIL_HEAT_COND => THIS%HEAT_COND
                
                !call this%snow%construct( this%num_points )
              CASE ('S-D') ! Default snow
                !call this%bind_snow()
                aLLOCATE( TTHEORETIC_SNOW :: THIS%SNOW ) 
              CASE DEFAULT
                CALL ABOR1_SFX( 'Not implemented: ' // CICE_SNOW )
            END SELECT 
            CALL THIS%SNOW%CONSTRUCT( NUM_POINTS )  
        END IF     
        !-----------------------------------------------------------------------

        IF( NUM_POINTS == 0 ) THEN
            THIS%IS_EMPTY = .TRUE.
            IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:CONSTRUCT', 1, ZHOOK_HANDLE )
            RETURN            
        END IF
                  
        THIS%T = XUNDEF
      
        !-----------------------------------------------------------------------
        !   Specification of ice layer depths
        IF ( NICE_LAYER < 3 ) THEN
            WRITE(*,*)      'NICE_LAYER < 3'
            CALL ABOR1_SFX( 'NICE_LAYER < 3' )
        END IF

        CALL REGRID( THIS )

        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:CONSTRUCT', 1, ZHOOK_HANDLE )
    END SUBROUTINE CONSTRUCT_ICE

    !===========================================================================
    ! Change ice thicknesses and reconstruct ice thermal profile.
    ! Ice thickness was changed by adjusting the lowest thick layer of the icepack.
    !===========================================================================
    SUBROUTINE REGRID( ICE )
      USE MODN_SIMPL_ICE, ONLY: &
        XICE_THICKNESS,         &
        LSIC_DRIVEN_THICKNESS,  &
        XSIC_DRIVEN_MIN_SIC,    &
        XSIC_DRIVEN_MAX_SIC,    &
        XSIC_DRIVEN_MAX_THICKNESS
      USE MODD_SEAFLUX_N, ONLY: &
        XSIC,                   &
        LHANDLE_SIC
      USE MODI_LIN_SPACE
      USE MODI_SET_GRID
      IMPLICIT NONE
        CLASS( TSIMPLE_ICE ) :: ICE           !< Ice model.

        REAL    :: Z_NEW_THK( ICE%NUM_POINTS )
        INTEGER :: JI, JN, I_NUM_ICE_LAYERS
        REAL    :: Z_SKIN

        REAL, DIMENSION( ICE%NUM_POINTS, ICE%NUM_LAYERS ) :: &
            Z_NEW_Z,        &
            Z_NEW_DZ,       &
            Z_NEW_DIFF

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:REGRID', 0, ZHOOK_HANDLE )

        Z_NEW_THK = XICE_THICKNESS

        IF (.NOT. LHANDLE_SIC) THEN
            LSIC_DRIVEN_THICKNESS = .FALSE.
                WRITE(*,*) 'LHANDLE_SIC SHOULD BE SET TO .TRUE. FOR USING LSIC_DRIVEN_THICKNESS'
                WRITE(*,*) 'LSIC_DRIVEN_THICKNESS SWITCHED OFF'
        END IF

        IF ( LSIC_DRIVEN_THICKNESS ) THEN
            WHERE    ( XSIC(:) > XSIC_DRIVEN_MAX_SIC )
                Z_NEW_THK = XSIC_DRIVEN_MAX_THICKNESS
            ELSEWHERE( XSIC(:) < XSIC_DRIVEN_MIN_SIC )
                Z_NEW_THK = XICE_THICKNESS
            ELSEWHERE
                Z_NEW_THK = XICE_THICKNESS + (XSIC_DRIVEN_MAX_THICKNESS - XICE_THICKNESS)/ &
                    (XSIC_DRIVEN_MAX_SIC - XSIC_DRIVEN_MIN_SIC)*(XSIC - XSIC_DRIVEN_MIN_SIC)
            END WHERE
        END IF

        I_NUM_ICE_LAYERS = ICE%NUM_LAYERS
        DO JI = 1, ICE%NUM_POINTS
            IF( Z_NEW_THK(JI) > 0.2 ) THEN
                Z_SKIN = 0.05
            ELSE
                Z_SKIN = Z_NEW_THK(JI)*0.05/0.2
            END IF
            Z_SKIN = MIN( Z_SKIN, (Z_NEW_THK(JI) - Z_SKIN)/( I_NUM_ICE_LAYERS - 1.0 ) )
            ! Linear distribution of N-1 first layer thicknesses
            CALL LIN_SPACE( Z_SKIN, XICE_THICKNESS,                  &
                            [( REAL(JN), JN = 1, I_NUM_ICE_LAYERS )],&
                            Z_NEW_Z( JI, : )                         &
                          )
            ! Adjusting thick bottom layer
            Z_NEW_Z(JI, I_NUM_ICE_LAYERS) = Z_NEW_THK(JI)
        END DO

        CALL SET_GRID( Z_SKIN, XICE_THICKNESS, Z_NEW_Z(:,:), Z_NEW_DZ(:,:), Z_NEW_DIFF(:,:) )

        ICE%Z     (:,:) = Z_NEW_Z   (:,:)
        ICE%DZ    (:,:) = Z_NEW_DZ  (:,:)
        ICE%Z_DIFF(:,:) = Z_NEW_DIFF(:,:)

        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:REGRID', 1, ZHOOK_HANDLE )
    END SUBROUTINE REGRID

    !===========================================================================
    ! Perform model run.
    !===========================================================================
    SUBROUTINE RUN_ICE( ICE, FORC, DIAG )
      USE MODD_CSTS,     ONLY: XTTSI,   &
                               XCPD,    &
                               XSTEFAN, &
                               XLSTT,   &
                               XOMEGA, XPI, XDAY
                               
      USE MODD_SURF_PAR, ONLY: XUNDEF
      
      USE MODD_SURF_ATM, ONLY: LDRAG_COEF_ARP,  &
                               LRRGUST_ARP,     &
                               XRRSCALE,        &
                               XRRGAMMA,        &
                               XUTILGUST,       &
                               XRIMAX  
      
      USE MODD_SNOW_PAR, ONLY: XZ0SN,   &
                               XZ0HSN
      
      USE MODE_THERMOS,  ONLY: QSATI,    &
                               DQSATI
      USE MODE_ICE_ALBEDO
      
      USE MODI_LIN_SPACE
      USE MODI_SOIL_HEATDIF
      USE MODI_SURFACE_RI
      USE MODI_SURFACE_CDCH_1DARP
      USE MODI_SURFACE_AERO_COND
      USE MODI_SURFACE_CD
      USE MODI_WIND_THRESHOLD
      
      USE MODN_SIMPL_ICE 
      
      USE ABSTRACT_MODEL, ONLY: TFORCING, TICE_DIAG
      IMPLICIT NONE
        CLASS( TSIMPLE_ICE )                   :: ICE
        TYPE ( TFORCING    ), INTENT( IN     ) :: FORC
        TYPE ( TICE_DIAG   ), INTENT( IN OUT ) :: DIAG
        
        REAL, DIMENSION( SIZE( FORC%TA ) ) :: &
            ZDIRCOSZW,  &
            Z_RI,        &
            Z_CH,        &
            Z_CD,        &
            Z_CDN,       &
            Z_SFTH,      &
            Z_SFTQ,      &
            Z_USTAR,     &
            Z_RESA,      &
            
            Z_QSAT,      &
            Z_DQSAT,     &
            
            Z_Z0HICE,    &
            Z_Z0ICE,     &
            
            Z_VMOD,      &
            ZAC,        &
            ZRA,        &
            ZUSTAR2,    &
            
            ZCT,        &
            ZTTSI,      &
            ZICE_ALBEDO,&
            ZICE_EMISS, &
            ZTERM2,     &
            ZTERM1,     &
            
            ZBALANCE,   &
            ZLINTERM,   &
            
            ZSNOW_FLUX, &
            ZSNOW_FLUX_P,&
            ZSNOW_FLUX_M,&
            
            ZRRCOR,     &
            ZFP,        &
            
            Z_ALPHA, Z_BETA, Z_GAMMA_T, Z_GAMMA_Q,  &
            Z_PET_A_SFC, Z_PET_B_SFC,                 &
            Z_PEQ_A_SFC, Z_PEQ_B_SFC,                 &
            
            Z_TMP, Z_TMP2
        REAL, DIMENSION( SIZE( FORC%TA ), ICE%NUM_LAYERS ) :: &
            ZICECOND,   &
            ZICEHCAP,   &
            Z_DQ_DZ,     &
            Z_Q_Z
        REAL, DIMENSION( ICE%NUM_LAYERS ) :: &
            Z_EXT, Z_I0
        
        INTEGER :: ZINITMASK( SIZE( FORC%TA ) )
        TYPE( TFORCING ) :: INITFORC
   
        REAL    :: MAXERR
        
        INTEGER :: I, N, M, NUMINITPOINTS
        LOGICAL :: NEEDINIT, HAS_SNOW, HAS_SNOW_POINTS( ICE%NUM_POINTS )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE

        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:RUN', 0, ZHOOK_HANDLE )
        
        HAS_SNOW = ASSOCIATED( ICE%SNOW )
        !IF( HAS_SNOW ) HAS_SNOW = ICE%SNOW%EXISTS()
        
        M = SIZE( FORC%TA )
        NUMINITPOINTS = 0

        ZDIRCOSZW = 1.
        !
        Z_RI   (:) = XUNDEF
        Z_CH   (:) = XUNDEF
        Z_CD   (:) = XUNDEF
        Z_CDN  (:) = XUNDEF
        !
        Z_SFTH (:) = XUNDEF
        Z_SFTQ (:) = XUNDEF
        Z_USTAR(:) = XUNDEF
        Z_RESA (:) = XUNDEF
        
        !IF( ASSOCIATED( ICE%HEAT_COND ) ) ICE%HEAT_COND = XICE_HEAT_CONDUCTIVITY

        !-----------------------------------------------------------------------
        ! Initialization of sea ice temperature in points with new ice
        IF(ANY( ICE%T( :M, 1 ) == XUNDEF )) CALL REGRID( ICE )
        DO I = 1, M
            IF( ICE%T( I, 1 ) == XUNDEF ) THEN
                CALL LIN_SPACE( MIN(XTTSI, FORC%TA(I)), XTTSI, ICE%Z( I, : ), ICE%T( I, : ) )
                
                NUMINITPOINTS = NUMINITPOINTS + 1
            END IF
        END DO
        !-----------------------------------------------------------------------

        !-----------------------------------------------------------------------
        ! Saturated specified humidity near the ice surface
        Z_QSAT  = QSATI ( ICE%T(:M,1), FORC%PSURF        )
        Z_DQSAT = DQSATI( ICE%T(:M,1), FORC%PSURF, Z_QSAT )
        !-----------------------------------------------------------------------

        !-----------------------------------------------------------------------
        ! Calculate the drag coefficient for momentum (z_CD)

        !   Richardson number
        CALL SURFACE_RI( ICE%T(:M,1), Z_QSAT, FORC%EXNS, FORC%EXNA, FORC%TA, FORC%QA, FORC%ZREF, FORC%UREF, ZDIRCOSZW, FORC%V, Z_RI)  
        Z_RI(:) = MIN(Z_RI(:),XRIMAX)

        !   Z0 for  sea ice
        Z_Z0HICE(:) = XZ0HSN
        Z_Z0ICE (:) = XZ0SN

        !   Drag coefficient
        Z_VMOD = WIND_THRESHOLD( FORC%V, FORC%UREF )
        IF ( LDRAG_COEF_ARP ) THEN
            CALL SURFACE_CDCH_1DARP(FORC%ZREF, Z_Z0ICE, Z_Z0HICE , Z_VMOD, FORC%TA, ICE%T(:M,1), &
                                    FORC%QA, Z_QSAT, Z_CD, Z_CDN, Z_CH                 )  
            ZRA(:) = 1. / ( Z_CH(:) * Z_VMOD(:) )
        ELSE
            CALL SURFACE_CD( Z_RI, FORC%ZREF, FORC%UREF, Z_Z0ICE, Z_Z0HICE , Z_CD, Z_CDN)

            !   Drag coefficient for heat and aerodynamical resistance
            CALL SURFACE_AERO_COND( Z_RI, FORC%ZREF, FORC%UREF, Z_VMOD, Z_Z0ICE, Z_Z0HICE , ZAC, ZRA, Z_CH )
        END IF
        
        ZUSTAR2 = Z_CD*Z_VMOD**2
        Z_RESA(:) = ZRA(:)
        
        IF ( LRRGUST_ARP ) THEN
            ZFP(:)=MAX(0.0,FORC%PRATE_R(:)+FORC%PRATE_S(:))
            ZRRCOR(:)=SQRT(1.0+((((ZFP(:)/(ZFP(:)+XRRSCALE))**XRRGAMMA)*XUTILGUST)**2) &
              /(Z_CD(:)*Z_VMOD(:)**2))  

            Z_CD  = Z_CD *ZRRCOR
            Z_CH  = Z_CH *ZRRCOR
            Z_CDN = Z_CDN*ZRRCOR
        ENDIF

        !-----------------------------------------------------------------------

        !-----------------------------------------------------------------------
        ! Ice temperature evolution
        !Parametrization
        CALL THERMAL_PROPERTIES( ICE%T(:M,:), 3., ZICEHCAP(:,:), ZICECOND(:,:) )

        !Predefined values
        !   Sea ice thermal conductivity [W/(K m)]
        IF( ABS(XICE_HEAT_CAPACITY     - XUNDEF) > 1.E-6 ) ZICEHCAP(:,:) = XICE_HEAT_CAPACITY
        !   Sea ice volumetric heat capacity [J/(m3 K)]
        IF( ABS(XICE_HEAT_CONDUCTIVITY - XUNDEF) > 1.E-6 ) ZICECOND(:,:) = XICE_HEAT_CONDUCTIVITY


        IF( ASSOCIATED( ICE%HEAT_COND ) ) ICE%HEAT_COND(:M) = ZICECOND(:,1)


        !   Thermal inertia of sea ice
        IF( ABS(XICE_THERMAL_RESISTANCE - XUNDEF) < 1.E-6 ) THEN
            !zct = 1./sqrt( zIceHcap( :, 1 )*zIceCond( :, 1 )/xOmega*0.5 )
            ZCT = 1./(ZICEHCAP( :, 1 )*ICE%Z(:M,1))
        ELSE
            ZCT = XICE_THERMAL_RESISTANCE
        END IF

        !   Deep temperature for lower boundary condition
        ZTTSI(:) = XTTSI
          
        !   Parametrization of ice albedo -- one of hightsi's albedo
        !   parametrization pack.
        ZICE_ALBEDO = ICE_ALBEDO( ICE%T(:M,1), NICE_ALBEDO )

        !   Ice emissivity of longwave radiation  
        ZICE_EMISS  = .99

        DO I = 1, M
            WHERE( ICE%Z(I,:) <= 0.1 )
                Z_EXT = 17.0
                Z_I0  = 1.0
            ELSEWHERE
                Z_EXT = 1.5
                Z_I0  = 0.18
            END WHERE
            Z_Q_Z  (I,:) = ( 1. - ZICE_ALBEDO(I) )*FORC%SW(I)*Z_I0(:)*EXP(-Z_EXT(:)*ICE%Z(I,:))
            Z_DQ_DZ(I,:) = Z_Q_Z  (I,:)*Z_EXT(:)
        END DO
        
        IF( HAS_SNOW ) THEN

            HAS_SNOW_POINTS = ICE%SNOW%EXISTS()

            CALL ICE%SNOW%RUN( ICE%T(:M,1), FORC, DIAG    )
            CALL ICE%SNOW%HEAT_FLUX_FROM_SNOW( ZSNOW_FLUX )
        ELSE
            HAS_SNOW_POINTS = .FALSE.
        END IF
        !coefficients for implicit coupling
        Z_TMP = (1. - FORC%PPET_A_COEF*FORC%RHOA*Z_CH*Z_VMOD)
        
        Z_PET_A_SFC = -FORC%PPET_A_COEF*FORC%RHOA*Z_CH*Z_VMOD*(FORC%EXNA/FORC%EXNS)/Z_TMP
        Z_PET_B_SFC = FORC%PPET_B_COEF*FORC%EXNA/Z_TMP
        
        Z_TMP = 1. - FORC%PPEQ_A_COEF*FORC%RHOA*Z_CH*Z_VMOD
        
        Z_PEQ_A_SFC = - FORC%PPEQ_A_COEF*FORC%RHOA*Z_CH*Z_VMOD*Z_DQSAT/Z_TMP
        Z_PEQ_B_SFC = (FORC%PPEQ_B_COEF - FORC%PPEQ_A_COEF*FORC%RHOA*Z_CH*Z_VMOD*( Z_QSAT - Z_DQSAT*ICE%T(:M,1) ) )/Z_TMP
            
        WHERE( HAS_SNOW_POINTS(:M) )           

            ZTERM2 = ICE%Z_DIFF( :M, 2 )/( ZCT*ZICECOND(:,1)*FORC%TSTEP )

            ZTERM1 = ( ICE%T(:M,1) + FORC%TSTEP*ZCT*ZSNOW_FLUX )/( 1. + 1./ZTERM2 )
            ZTERM2 = 1./( 1. + ZTERM2 )
        
        ELSEWHERE
            !surface energy balance
            Z_ALPHA =                                                           &
                        1./(FORC%TSTEP*ZCT)                                     &
                      + 4.*ZICE_EMISS*XSTEFAN*ICE%T(:M,1)**3                    &
                      + FORC%RHOA*XCPD*Z_CH*Z_VMOD/FORC%EXNS                    &
                      + XLSTT*FORC%RHOA*Z_CH*Z_VMOD*Z_DQSAT                     &
                      + ZICECOND(:,1)/ICE%Z_DIFF(:M,1)
            
            Z_BETA  =                                                           &
                        1./(FORC%TSTEP*ZCT)*ICE%T(:M,1)                         &
                      + ( 1. - ZICE_ALBEDO )*(FORC%SW - Z_Q_Z(:,1))             &
                      + FORC%LW                                                 &
                      + 3.*ZICE_EMISS*XSTEFAN*ICE%T(:M,1)**4                    &
                      - XLSTT*FORC%RHOA*Z_CH*Z_VMOD*( Z_QSAT - Z_DQSAT*ICE%T(:M,1) )
                      
            Z_GAMMA_T = FORC%RHOA*XCPD*Z_CH*Z_VMOD/FORC%EXNA
            Z_GAMMA_Q = FORC%RHOA*XLSTT*Z_CH*Z_VMOD
            
            Z_TMP = Z_ALPHA - Z_GAMMA_T*Z_PET_A_SFC - Z_GAMMA_Q*Z_PEQ_A_SFC
            
            ZTERM1 = (Z_BETA + Z_GAMMA_T*Z_PET_B_SFC + Z_GAMMA_Q*Z_PEQ_B_SFC)/Z_TMP
            ZTERM2 = ZICECOND(:,1)/ICE%Z_DIFF(:M,1)/Z_TMP
                
        END WHERE
        
        Z_TMP = 0.
        Z_TMP2 = 0.
        IF( HAS_SNOW ) THEN
            CALL SOIL_HEATDIF(FORC%TSTEP,ICE%DZ(:M,:),ICE%Z_DIFF(:M,:),ZICECOND,      &
                                 ZICEHCAP,ZCT,ZTERM1,ZTERM2,Z_TMP,ZTTSI,ICE%T(:M,:), Z_TMP2 )
        ELSE
            CALL SOIL_HEATDIF(FORC%TSTEP,ICE%DZ(:M,:),ICE%Z_DIFF(:M,:),ZICECOND,      &
                                 ZICEHCAP,ZCT,ZTERM1,ZTERM2,Z_TMP,ZTTSI,ICE%T(:M,:), Z_TMP2, PF = Z_DQ_DZ )
        END IF

        WHERE(ICE%T(:M,:) > XTTSI)
            ICE%T(:M,:) = XTTSI
        END WHERE
        !-----------------------------------------------------------------------

        !-----------------------------------------------------------------------
        ! The fluxes
        Z_SFTH (:) = XCPD * FORC%RHOA(:) * Z_CH(:) * Z_VMOD(:) * ( (1. -       Z_PET_A_SFC)*ICE%T(:M,1) - Z_PET_B_SFC ) 
        Z_SFTQ (:) =        FORC%RHOA(:) * Z_CH(:) * Z_VMOD(:) * ( Z_QSAT(:) - Z_PEQ_A_SFC *ICE%T(:M,1) - Z_PEQ_B_SFC )
        Z_USTAR(:) = SQRT(ZUSTAR2(:))
        !-----------------------------------------------------------------------
        
        !-----------------------------------------------------------------------
        ! Diagnostics
        WHERE( .NOT. HAS_SNOW_POINTS(:M) )
            DIAG%PZ0ICE (:M) = Z_Z0ICE
            DIAG%PZ0HICE(:M) = Z_Z0HICE
            DIAG%PSFTH  (:M) = Z_SFTH
            DIAG%PSFTQ  (:M) = Z_SFTQ                      
            DIAG%PUSTAR (:M) = Z_USTAR                       

            DIAG%PQSAT  (:M) = Z_QSAT
            DIAG%PCD    (:M) = Z_CD
            DIAG%PCDN   (:M) = Z_CDN
            DIAG%PCH    (:M) = Z_CH
            DIAG%PRI    (:M) = Z_RI
            DIAG%PRESA  (:M) = Z_RESA
        END WHERE
        !-----------------------------------------------------------------------
        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:RUN', 1, ZHOOK_HANDLE ) 

      CONTAINS
        ELEMENTAL SUBROUTINE THERMAL_PROPERTIES( P_T, P_S, P_C, P_K )
          USE MODD_CSTS, ONLY: XTT
          IMPLICIT NONE
            REAL, INTENT( IN  ) :: P_T, P_S ! Ice temperature [K] and salinity [ppt]
            REAL, INTENT( OUT ) :: P_C, P_K ! Ice heat capacity [J/(m3 K)] and heat thermal conductivity [W/(K m)]

            REAL, PARAMETER ::      &
                PP_CI = 1.883E6,    & ! Volumetric heat capacity of pure ice
                PP_L  = 3.014E8,    & ! Volumetric heat of fusion of pure ice

                PP_KA = 0.03,       & ! Air heat conductivity
                PP_VA = 0.025         ! Fractional value of air in sea ice 

            REAL ::      &
                Z_THETA, &  ! p_t in degC
                Z_TFS,   &  ! Freezing temperature of sea ice with bulk salinity p_s

                Z_KI,    &  ! Pure ice heat condictivity
                Z_KB,    &  ! Brine heat conductivity
                Z_KBI       ! Heat conductivity of bubbly ice


            Z_THETA = P_T - XTT
            Z_TFS   = -5.33E-7*P_S**3 - 9.37E-6*P_S**2 - 0.0592*P_S + 273.15


            P_C     = PP_CI - (Z_TFS - XTT)/Z_THETA**2*PP_L


            Z_KB    = 0.4184*( 1.25 + 0.030  *Z_THETA + 0.00014*Z_THETA**2 )
            Z_KI    = 1.16  *( 1.91 - 8.66E-3*Z_THETA + 2.97E-5*Z_THETA**2 )

            Z_KBI   = ( 2.0*Z_KI + PP_KA - 2.0*PP_VA*(Z_KI-PP_KA) )/   &
                      ( 2.0*Z_KI + PP_KA + 2.0*PP_VA*(Z_KI-PP_KA) )*Z_KI

            P_K     = Z_KBI - (Z_KBI - Z_KB)*(Z_TFS - XTT)/Z_THETA

            IF (P_K < 1.73) P_K = 1.73 !hightsi-like guard

        END SUBROUTINE THERMAL_PROPERTIES 
    END SUBROUTINE RUN_ICE
  
    !===========================================================================
    ! Extract ice surface temperature
    !===========================================================================
    SUBROUTINE SURF_ICE( ICE, TEMP )
      IMPLICIT NONE
        CLASS( TSIMPLE_ICE ) :: ICE
        REAL, INTENT( OUT )  :: TEMP( : )
        
        LOGICAL              :: HAS_SNOW, SNOW_POINTS( ICE%NUM_POINTS )
        REAL                 :: SNOW_TEMP( ICE%NUM_POINTS )
        
        REAL( KIND = JPRB )  :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:SURF_T', 0, ZHOOK_HANDLE )
        
        HAS_SNOW = ASSOCIATED( ICE%SNOW )
        IF( HAS_SNOW ) THEN
            SNOW_POINTS = ICE%SNOW%EXISTS()        
            CALL ICE%SNOW%SURF_TEMPERATURE( SNOW_TEMP )
        ELSE
            SNOW_POINTS = .FALSE.
        END IF
        
        WHERE( SNOW_POINTS )
            TEMP = SNOW_TEMP
        ELSEWHERE
            TEMP = ICE%T( :, 1 )
        END WHERE
        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:SURF_T', 1, ZHOOK_HANDLE )
    END SUBROUTINE SURF_ICE

    !===========================================================================
    ! Deallocate model variables. 
    !===========================================================================
    SUBROUTINE RELEASE( M )
      IMPLICIT NONE
        CLASS( TSIMPLE_ICE ) :: M

        REAL( KIND = JPRB )  :: ZHOOK_HANDLE

        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:RELEASE', 0, ZHOOK_HANDLE )
        
        IF(ASSOCIATED( M%Z       )) DEALLOCATE( M%Z       )
        IF(ASSOCIATED( M%DZ      )) DEALLOCATE( M%DZ      )
        IF(ASSOCIATED( M%Z_DIFF  )) DEALLOCATE( M%Z_DIFF  )
        IF(ASSOCIATED( M%T       )) DEALLOCATE( M%T       )
        
        IF(ASSOCIATED( M%SNOW    )) DEALLOCATE( M%SNOW    )
        
        NULLIFY    ( M%HEAT_COND )

        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:RELEASE', 1, ZHOOK_HANDLE )
    END SUBROUTINE RELEASE
    
    !===========================================================================
    ! Extarct surface albedo. If snow layer exists upon the ice return snow
    ! labedo, otherwise -- return ice albedo.
    !===========================================================================
    SUBROUTINE SURF_ALB( ICE, ALB )
      USE MODE_ICE_ALBEDO
      USE MODD_SURF_PAR,  ONLY: XUNDEF 
      USE MODN_SIMPL_ICE, ONLY: NICE_ALBEDO
      IMPLICIT NONE
        CLASS( TSIMPLE_ICE ) :: ICE
        REAL, INTENT( OUT )  :: ALB( : )
        
        LOGICAL              :: HAS_SNOW, SNOW_POINTS( ICE%NUM_POINTS )
        REAL                 :: SNOW_ALB( ICE%NUM_POINTS )
        
        REAL( KIND = JPRB )  :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:SURF_ALB', 0, ZHOOK_HANDLE )
        
        HAS_SNOW = ASSOCIATED( ICE%SNOW )
        IF( HAS_SNOW ) THEN
            SNOW_POINTS = ICE%SNOW%EXISTS()        
            CALL ICE%SNOW%SURF_ALBEDO( SNOW_ALB )
        ELSE
            SNOW_POINTS = .FALSE.
        END IF
        
        ALB = XUNDEF
        WHERE( SNOW_POINTS )
            ALB = SNOW_ALB
        ELSEWHERE
            ALB = ICE_ALBEDO( ICE%T(:,1), NICE_ALBEDO )
            WHERE( ICE%T(:,1) > 300 ) ALB = 0.
        END WHERE

        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:SURF_ALB', 1, ZHOOK_HANDLE )
    END SUBROUTINE SURF_ALB
    
    !===========================================================================
    ! Attach model fields to self-describing records for performing operations,
    ! affecting all fileds at once (such as IO or masking)
    !===========================================================================
    SUBROUTINE GET_MODEL_FIELDS( M, MF )
        USE ABSTRACT_MODEL, ONLY: MODEL_FIELD
        IMPLICIT NONE
        CLASS( TSIMPLE_ICE ),             INTENT( IN  ) :: M
        TYPE( MODEL_FIELD ), ALLOCATABLE, INTENT( OUT ) :: MF(:)
        
        TYPE( MODEL_FIELD ), ALLOCATABLE :: SNOW_FIELDS(:)
        REAL( KIND = JPRB )  :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:GET_MODEL_FIELDS', 0, ZHOOK_HANDLE )

        IF(ASSOCIATED( M%SNOW )) THEN
            CALL M%SNOW%GET_MODEL_FIELDS( SNOW_FIELDS )
        ELSE
            ALLOCATE( SNOW_FIELDS(0) )
        END IF
        ALLOCATE( MF(4 + SIZE(SNOW_FIELDS)) )

        MF(:) = [MODEL_FIELD(                      &
                   'TICE',                         &
                   'Ice temperature',              &
                   'K',                            &
                   [M%NUM_POINTS, M%NUM_LAYERS, 0],&
                   P2 = M%T                        &
                            ),                     &
                   MODEL_FIELD( N_CONFIG=[0,0,0], P2 = M%Z,      L_INTERNAL = .TRUE. ), &
                   MODEL_FIELD( N_CONFIG=[0,0,0], P2 = M%DZ,     L_INTERNAL = .TRUE. ), &
                   MODEL_FIELD( N_CONFIG=[0,0,0], P2 = M%Z_DIFF, L_INTERNAL = .TRUE. ), &
                   SNOW_FIELDS]

        DEALLOCATE( SNOW_FIELDS )
        IF( LHOOK ) CALL DR_HOOK( 'SIMPLE_ICE:GET_MODEL_FIELDS', 1, ZHOOK_HANDLE )
    END SUBROUTINE GET_MODEL_FIELDS
END MODULE SIMPLE_ICE
