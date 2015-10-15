MODULE ABSTRACT_MODEL
! Module ABSTRACT_MODEL contains definitions of types, used for performing model
! runs. Also, this module contains abstract type, which defines base interface to 
! some surface prognostic or diagnostic scheme.
!
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original  04/2014
  USE MODD_SURF_PAR, ONLY: XUNDEF 
  USE YOMHOOK,       ONLY: LHOOK, DR_HOOK
  USE PARKIND1,      ONLY: JPRB
  IMPLICIT NONE
    PRIVATE
    
    INTEGER, PARAMETER :: MF_GRID = 1,  &
                          MF_LAYER= 2
    
    !< Model field descriptor, stores meta information about model variable and 
    !! pointer to that variable. Descriptors are used for operations which involves
    !! all fields of some model. These operations are IO and masking. Current
    !! version of the model_descriptor can store single and multilayer fields.
    TYPE, PUBLIC :: MODEL_FIELD
        CHARACTER( LEN = 64 ) :: C_NAME        = ''             !< Name of model field for IO operations.
        CHARACTER( LEN = 64 ) :: C_COMMENT     = ''             !< Comment for model field record.
        CHARACTER( LEN = 16 ) :: C_UNITS       = ''             !< Model field untis description.
        
        INTEGER               :: N_CONFIG( 3 ) =  [0,0,0]       !< Model grid configuration.
        LOGICAL               :: L_DIAG        =  .FALSE.       !< Diagnostic fields may be written in separate files.
        LOGICAL               :: L_INTERNAL    =  .FALSE.       !< Internal model fields not used in IO operations.
        
        REAL, POINTER         :: P1(:)         => NULL(),   &   !< Pointer to model grid.
                                 P2(:,:)       => NULL()        !< Pointer to multilayer model grid.
        REAL                  :: X_DEFAULT     =  XUNDEF        !< Defaul dummy value for described model variable.
    END TYPE MODEL_FIELD
  
    TYPE, PUBLIC :: TFORCING
        REAL :: TSTEP               !< Forcing time step
        REAL, POINTER, DIMENSION( : ) :: &
                ZREF,           &   !< Reference height for temperature and humidity.
                UREF,           &   !< Reference height for wind speed.
                
                TA,             &   !< Air temperature.
                QA,             &   !< Air specific humidity.
                RHOA,           &   !< Air density.
                PSURF,          &   !< Surface pressure.
                V,              &   !< Wind speed.
                
                SW,             &   !< Shortwave radiation flux at the surface.
                LW,             &   !< Longwave radiation flux at the surface.
                
                PRATE_R,        &   !< Rainfall rate.
                PRATE_S,        &   !< Snowfall rate.
                
                EXNS,           &   !< Exner function at the surface.
                EXNA,           &   !< Exner function at the atmospheric forcing level.
                PPEW_A_COEF,    &   !< Implicit coupling A-coefficient for wind.
                PPEW_B_COEF,    &   !< Implicit coupling B-coefficient for wind.
                PPET_A_COEF,    &   !< Implicit coupling A-coefficient for temperature.
                PPEQ_A_COEF,    &   !< Implicit coupling A-coefficient for humidity.
                PPET_B_COEF,    &   !< Implicit coupling B-coefficient for temparature.
                PPEQ_B_COEF         !< Implicit coupling B-coefficient for humidity.
    END TYPE TFORCING
      
    TYPE, PUBLIC :: TICE_DIAG
        REAL, POINTER, DIMENSION( : ) :: &
            PZ0ICE,     &   !< Roughness length over the surface, [m]    
                                               
            !  surface fluxes : latent heat, sensible heat, friction fluxes
            PSFTH,      &   !< Sensible heat flux  (W/m2)
            PSFTQ,      &   !< Water flux (kg/m2/s)
            PUSTAR,     &   !< Friction velocity (m/s)

            PQSAT,      &   !< Humidity at saturation
            PCD,        &   !< Momentum drag coefficient
            PCDN,       &   !< Neutral momentum drag coefficient
            PCH,        &   !< Heat drag coefficient
            PRI,        &   !< Richardson number
            PRESA,      &   !< Aerodynamical resistance
            PZ0HICE         !< Roughness length for heat fluxes over the surface
    END TYPE TICE_DIAG
        
    TYPE, PUBLIC, ABSTRACT :: TABSTRACT_MODEL
        INTEGER :: NUM_POINTS                       !< Total number of model cells.
        TYPE( MODEL_FIELD ), ALLOCATABLE :: MF(:)   !< Array of model fields descriptors.
        LOGICAL :: IS_EMPTY = .FALSE. !< Indicates case of the empty grid. When is_empty is set to .TRUE.
                                      !! all operations with mf vector should be skipped
      CONTAINS
        PROCEDURE(IFACE_PREP),      DEFERRED, PASS( M ) :: PREP !< Perform PREP procedure
        
        PROCEDURE(IFACE_CONSTRUCT), DEFERRED, PASS      :: CONSTRUCT        !< Prepare model for work, WITHOUT setting it's initial state.

        PROCEDURE,                            PASS( M ) :: MASK => AMASK    !< Configure model for working only with specified gridcells.
        PROCEDURE,                            PASS( M ) :: UNMASK           !< Return from specific gridcells to whole grid.
        
        PROCEDURE,                            PASS( M ) :: GET_MODEL_FIELDS !< Return array of model field descriptors.
        
        PROCEDURE,                            PASS      :: REM              !< Switch model fields to default values.
        
        PROCEDURE, NOPASS :: INIT_IO !< Prepare NetCDF files for writing model output, used in OFFLINE mode.
        PROCEDURE, NOPASS :: IO      !< Perform IO operation over model fields.
    END TYPE TABSTRACT_MODEL
    
    ABSTRACT INTERFACE
        SUBROUTINE IFACE_CONSTRUCT( THIS, NUM_POINTS )
          IMPORT :: TABSTRACT_MODEL
            CLASS( TABSTRACT_MODEL ) :: THIS !< Model
            INTEGER, INTENT( IN )    :: NUM_POINTS !< Number of cells in the model grid
        END SUBROUTINE IFACE_CONSTRUCT
        
        SUBROUTINE IFACE_PREP( M, HPROGRAM, HATMFILE, HATMFILETYPE, HPGDFILE, HPGDFILETYPE )
          IMPORT :: TABSTRACT_MODEL
          IMPLICIT NONE
            CLASS( TABSTRACT_MODEL )           :: M             !< Model.
            CHARACTER( LEN = * ), INTENT( IN ) :: hPROGRAM      !< Program calling surf. schemes.
            CHARACTER( LEN = * ), INTENT( IN ) :: HATMFILE      !< Name of the Atmospheric file.
            CHARACTER( LEN = * ), INTENT( IN ) :: HATMFILETYPE  !< Type of the Atmospheric file.
            CHARACTER( LEN = * ), INTENT( IN ) :: HPGDFILE      !< Name of the Atmospheric file.
            CHARACTER( LEN = * ), INTENT( IN ) :: hPGDFILETYPE  !< Type of the Atmospheric file.
        END SUBROUTINE IFACE_PREP
    END INTERFACE
    
  CONTAINS
    !< Register model fields in output NetCDF file. 
    SUBROUTINE INIT_IO( MF, FILE_ID, DIMENS, IS_DIAG )
      USE MODI_DEF_VAR_NETCDF
      IMPLICIT NONE
        TYPE( MODEL_FIELD ),      INTENT( IN ) :: MF(:)     !< Model fields.
        INTEGER,                  INTENT( IN ) :: FILE_ID   !< Output NetCDF file descriptor.
        INTEGER,                  INTENT( IN ) :: DIMENS(:) !< Dimension vector.
        LOGICAL, OPTIONAL,        INTENT( IN ) :: IS_DIAG   !< When passed .TRUE. only diagnistic field will be processed.
        
        CHARACTER(LEN=100), DIMENSION( 1 ) :: YATT_TITLE, YATT
        CHARACTER(LEN=3)                   :: YPAS, YLVL
        
        INTEGER :: I, J_LAYER, NUM_FIELDS, NUM_LAYERS
        LOGICAL :: G_DIAG

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:INIT_IO', 0, ZHOOK_HANDLE )
        
        G_DIAG = .FALSE.
        IF( PRESENT( IS_DIAG ) ) G_DIAG = IS_DIAG 
        
        NUM_FIELDS = SIZE( MF )
        
        DO I = 1, NUM_FIELDS
            IF( (G_DIAG .NEQV. MF(I)%L_DIAG) .OR. MF(I)%L_INTERNAL ) CYCLE
            YATT_TITLE(1) = 'units'
            YATT      (1) = MF(I)%C_UNITS
            
            IF( MF(I)%N_CONFIG( MF_LAYER ) > 0 ) THEN
                NUM_LAYERS = MF(I)%N_CONFIG( MF_LAYER )
                DO J_LAYER = 1, NUM_LAYERS
                    WRITE( YPAS,'("_",I2.2)' ) J_LAYER ; YLVL = ADJUSTL(YPAS(:LEN_TRIM(YPAS)))
                    CALL DEF_VAR_NETCDF(            &
                        FILE_ID,                    &
                        TRIM(MF(I)%C_NAME)   //YLVL,&
                        TRIM(MF(I)%C_COMMENT)//YLVL,&
                        DIMENS,                     &
                        YATT_TITLE,                 &
                        YATT )
                END DO
            ELSE
                CALL DEF_VAR_NETCDF(        &
                    FILE_ID,                &
                    TRIM(MF(I)%C_NAME),     &
                    TRIM(MF(I)%C_COMMENT),  &
                    DIMENS,                 &
                    YATT_TITLE,             &
                    YATT )
            END IF
            
            WRITE( *, * ) 'Registered: ' // TRIM(MF(I)%C_NAME)
        END DO
        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:INIT_IO', 1, ZHOOK_HANDLE )
    END SUBROUTINE INIT_IO
    
    ! Perform input/output operation over model fields
    SUBROUTINE IO( MF, HPROGRAM, IS_DIAG, IS_READ )
      USE MODI_WRITE_SURF
      USE MODI_READ_SURF
      IMPLICIT NONE
        TYPE( MODEL_FIELD ),  INTENT( IN OUT ) :: MF(:)
        CHARACTER( LEN = 6 ), INTENT( IN ) :: HPROGRAM
        LOGICAL, OPTIONAL,    INTENT( IN ) :: IS_DIAG, IS_READ
        
        INTEGER                :: JLAYER
        INTEGER                :: IRESP          ! IRESP  : return-code if a problem appears
        CHARACTER( LEN = 16  ) :: YRECFM         ! Name of the article to be read
        CHARACTER( LEN = 4   ) :: YLVL
        CHARACTER( LEN = 100 ) :: YCOMMENT       ! Comment string
        CHARACTER( LEN = 25  ) :: YFORM          ! Writing format
        
        INTEGER :: I, J_LAYER, NUM_FIELDS, NUM_LAYERS
        LOGICAL :: G_DIAG, G_READ
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:IO', 0, ZHOOK_HANDLE )

        
        G_DIAG = .FALSE. ! Default case -- process prognostic variables
        G_READ = .FALSE. ! Default action -- write
        IF( PRESENT( IS_DIAG ) ) G_DIAG = IS_DIAG
        IF( PRESENT( IS_READ ) ) G_READ = IS_READ 
        
        NUM_FIELDS = SIZE(MF)
        
        DO I = 1, NUM_FIELDS
            ! Select corresponding to the value of g_diag set of model fields. For
            ! diagnostic IO will be selected only diagnostic fields, for prognostic
            ! IO -- diagnostic fields will be skipped. Also skip internal fileds,
            ! they should be not presented in the output.
            IF( (G_DIAG .NEQV. MF(I)%L_DIAG) .OR. MF(I)%L_INTERNAL ) CYCLE
            IF( G_READ .AND. MF(I)%L_DIAG ) CYCLE ! if action is set to read, skip diagnostic fields
            
            IF( MF(I)%N_CONFIG( MF_LAYER ) > 0 ) THEN ! multilayer field 
                YFORM  = '(A,I1.1," (",A,")")' ! comment for written field, in form $FIELD_$LAYER ($UNITS)
                NUM_LAYERS = MF(I)%N_CONFIG( MF_LAYER )
                DO J_LAYER = 1, NUM_LAYERS
                    WRITE( YLVL, '("_",I2.2)' ) J_LAYER     
                    YRECFM = TRIM(MF(I)%C_NAME) // ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
                    IF (J_LAYER >= 10) &
                        YFORM = '(A,I2.2," (",A,")")'
                    WRITE(YCOMMENT,YFORM) 'X_Y_' // TRIM(MF(I)%C_NAME), J_LAYER, TRIM(MF(I)%C_UNITS)
                    IF( G_READ ) THEN
                        CALL READ_SURF ( HPROGRAM, YRECFM, MF(I)%P2(:,J_LAYER), IRESP )
                    ELSE
                        CALL WRITE_SURF( HPROGRAM, YRECFM, MF(I)%P2(:,J_LAYER), IRESP, HCOMMENT = YCOMMENT )
                    END IF 
                    YCOMMENT = ''
                END DO
            ELSE ! single layer field
                YRECFM = TRIM(MF(I)%C_NAME)
                YFORM  = '(A," (",A,")")' ! for single layer field comment will be written as $FIELD ($UNITS)
                WRITE(YCOMMENT,YFORM) 'X_Y_' // TRIM(MF(I)%C_NAME), TRIM(MF(I)%C_UNITS)
                IF( G_READ ) THEN
                    CALL READ_SURF ( HPROGRAM, YRECFM, MF(I)%P1(:), IRESP )
                ELSE
                    CALL WRITE_SURF( HPROGRAM, YRECFM, MF(I)%P1(:), IRESP, HCOMMENT = YCOMMENT )
                END IF
            END IF
        END DO

        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:IO', 1, ZHOOK_HANDLE )
    END SUBROUTINE IO
    
    ! Default model field vector, contains no fields.
    SUBROUTINE GET_MODEL_FIELDS( M, MF )
        IMPLICIT NONE
        CLASS( TABSTRACT_MODEL ), INTENT( IN )          :: M
        TYPE( MODEL_FIELD ), ALLOCATABLE, INTENT( OUT ) :: MF(:)

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:GET_MODEL_FIELDS', 0, ZHOOK_HANDLE )
        
        ALLOCATE( MF(0) )

        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:GET_MODEL_FIELDS', 1, ZHOOK_HANDLE )
    END SUBROUTINE GET_MODEL_FIELDS

    ! Inplace masking. After this procedure model field will be stored in 
    ! contiguous sequence in the begin of the data array. For example:
    !                         12345678901
    ! Inital state of field: [ABCDEFGHIJK]
    ! Mask: [1,3,5]
    !
    ! Masked field: [ACEdefghijk]
    !
    ! Masking operation is destructive, values which are not present in the
    ! mask array may be overriden during compaction procedure. Exception
    ! is the one-point masking procedure, when mask array contains only one
    ! value. In that case masking is safe and invertible.
    SUBROUTINE AMASK( M, MASK )
      IMPLICIT NONE
        CLASS( TABSTRACT_MODEL ) :: M         !< MODEL.
        INTEGER, INTENT( IN )    :: MASK( : ) !< MASK FOR SELECTING WORKING POINTS.
        
        INTEGER :: I
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE

        IF(M%IS_EMPTY) RETURN
        
        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:MASK', 0, ZHOOK_HANDLE )

        DO I = 1, SIZE( M%MF )
            IF( SIZE(MASK) == 1 ) THEN ! One-point masking case
                IF( MASK(1) == 1 ) CYCLE ! If mask points to first element of the masked array, masking is not needed
                ! If masking is needed we swap masked value with value of the first element of the array
                IF(ASSOCIATED(M%MF(I)%P1)) M%MF(I)%P1( [1,MASK(1)]    ) = M%MF(I)%P1( [MASK(1),1]    )
                IF(ASSOCIATED(M%MF(I)%P2)) M%MF(I)%P2( [1,MASK(1)], : ) = M%MF(I)%P2( [MASK(1),1], : )
            ELSE
                ! Values, which should be masked are selected through the vector subscript 
                IF(ASSOCIATED(M%MF(I)%P1)) M%MF(I)%P1( :SIZE(MASK)    ) = M%MF(I)%P1( MASK    ) 
                IF(ASSOCIATED(M%MF(I)%P2)) M%MF(I)%P2( :SIZE(MASK), : ) = M%MF(I)%P2( MASK, : ) 
            END IF
        END DO
        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:MASK', 1, ZHOOK_HANDLE )
    END SUBROUTINE AMASK
    
    ! Inplace unmasking and cleaning. This procedure takes masked model field
    ! and places masked variables to their initial positions according to the
    ! values provided by the mask array. For example
    !                 12345678901
    ! Masked field : [ACEdefghijk]
    ! Mask: [1,3,5]
    !
    ! Unamsked field: [A_C_E______]
    ! Members of the masked array, which are not presented in the mask are filled
    ! by their default values. One-point masking is the exception and it done by
    ! swap procedure without cleaning step.
    SUBROUTINE UNMASK( M, MASK )
      IMPLICIT NONE
        CLASS( TABSTRACT_MODEL ) :: M         !< Model.
        INTEGER, INTENT( IN )    :: MASK( : ) !< Mask for selecting working points.

        LOGICAL, ALLOCATABLE :: G_CLEANUP_MASK(:)
        INTEGER :: N_CLEANUP_SIZE
        
        INTEGER :: I,J,K
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE

        IF(M%IS_EMPTY) RETURN
        
        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:UNMASK', 0, ZHOOK_HANDLE )

        DO I = 1, SIZE( M%MF )
            IF( SIZE(MASK) == 1 ) THEN ! One-point unmasking
                IF( MASK(1) == 1 ) CYCLE
                ! Just swap first element of the array with specified by the mask one.
                IF(ASSOCIATED(M%MF(I)%P1)) M%MF(I)%P1( [1,MASK(1)]    ) = M%MF(I)%P1( [MASK(1),1]    )
                IF(ASSOCIATED(M%MF(I)%P2)) M%MF(I)%P2( [1,MASK(1)], : ) = M%MF(I)%P2( [MASK(1),1], : )
            ELSE ! Multi-point unmasking with cleaning
                IF(ASSOCIATED(M%MF(I)%P1)) THEN
                    M%MF(I)%P1( MASK    ) = M%MF(I)%P1( :SIZE(MASK)    ) ! Place packed array elements on their initial positions
                    WHERE([( .NOT.ANY( MASK == J ), J = 1, SIZE( M%MF(I)%P1 ) )]) M%MF(I)%P1 = M%MF(I)%X_DEFAULT
                END IF
                IF(ASSOCIATED(M%MF(I)%P2)) THEN
                    M%MF(I)%P2( MASK, : ) = M%MF(I)%P2( :SIZE(MASK), : )
                    ! Invert mask and clear unmasked values
                    N_CLEANUP_SIZE = SIZE( M%MF(I)%P2, 1 )
                    IF(.NOT. ALLOCATED(G_CLEANUP_MASK)) THEN
                        ALLOCATE(G_CLEANUP_MASK(N_CLEANUP_SIZE))
                    ELSE
                        ! Hypothetical case of non-uniform shapes of the
                        ! model field vector members.
                        IF(N_CLEANUP_SIZE /= SIZE(G_CLEANUP_MASK)) THEN
                            DEALLOCATE(G_CLEANUP_MASK)
                            ALLOCATE(G_CLEANUP_MASK(N_CLEANUP_SIZE))
                        END IF
                    END IF
                    ! Fill the cleanup mask. This mask is filled by .TRUE. values
                    ! except elements at positions set by the mask array. Those
                    ! elements are set to .FALSE.
                    G_CLEANUP_MASK(:) = [( .NOT.ANY( MASK == J ), J = 1, SIZE( M%MF(I)%P2, 1 ) )]
                    DO K = 1, SIZE( M%MF(I)%P2, 2 )
                        WHERE(G_CLEANUP_MASK) M%MF(I)%P2(:,K) = M%MF(I)%X_DEFAULT
                    END DO
                    ! For these, who hate explicit do-loops:
                    !where( reshape([((.NOT.any(mask == j),j=1,size(m%mf(i)%p2,1)),i=1,size(m%mf(i)%p2,2))],shape(m%mf(i)%p2)) ) m%mf(i)%p2 = m%mf(i)%x_default
                    ! or
                    !where( reshape(spread([(.NOT.any(mask == j),j=1,size(m%mf(i)%p2,1))],1,size(m%mf(i)%p2,2)),shape(m%mf(i)%p2)) ) m%mf(i)%p2 = m%mf(i)%x_default
                END IF
            END IF
        END DO

        IF(ALLOCATED(G_CLEANUP_MASK)) DEALLOCATE(G_CLEANUP_MASK)
        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:UNMASK', 1, ZHOOK_HANDLE )
    END SUBROUTINE UNMASK
    
    ! Fill model fields by their default values, according to provided mask.
    SUBROUTINE REM( M, MASK )
      IMPLICIT NONE
        CLASS( TABSTRACT_MODEL ) :: M
        LOGICAL, INTENT( IN )    :: MASK( : )
        
        INTEGER :: I,K
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE

        IF(M%IS_EMPTY) RETURN
        
        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:REM', 0, ZHOOK_HANDLE )

        DO I = 1, SIZE( M%MF )
            IF(ASSOCIATED(M%MF(I)%P1)) WHERE(MASK) M%MF(I)%P1 = M%MF(I)%X_DEFAULT
            IF(ASSOCIATED(M%MF(I)%P2)) THEN
                DO K = 1, SIZE( M%MF(I)%P2, 2 )
                    WHERE(MASK) M%MF(I)%P2(:,K) = M%MF(I)%X_DEFAULT
                END DO
            END IF
        END DO
        IF( LHOOK ) CALL DR_HOOK( 'ABSTRACT_MODEL:REM', 1, ZHOOK_HANDLE )
    END SUBROUTINE REM
END MODULE ABSTRACT_MODEL
