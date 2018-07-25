MODULE DEFAULT_ICE
!Wrapper for default SURFEX iceflux scheme
!
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original 04/2014
  USE ABSTRACT_ICE
  
  USE YOMHOOK,    ONLY: LHOOK, DR_HOOK
  USE PARKIND1,   ONLY: JPRB
  IMPLICIT NONE
  
    TYPE, PUBLIC, EXTENDS( TABSTRACT_ICE ) :: TDEFAULT_ICE      
        REAL, POINTER     :: SST(:) !< Pointer to sea surface temperature from seaflux.
        REAL, ALLOCATABLE :: T  (:) !< Masked SST for fluxes calculations.
      CONTAINS
        PROCEDURE :: CONSTRUCT        => DEFAULT_CONSTRUCT
        PROCEDURE :: RUN              => DEFAULT_RUN        
        PROCEDURE :: SURF_TEMPERATURE => DEFAULT_SURF
        PROCEDURE :: SURF_ALB         => DEFAULT_ALB
        PROCEDURE :: MASK             => DEFAULT_MASK

        !Nothing to prepare
        PROCEDURE :: PREP             => DUMMY_PREP       
        PROCEDURE :: ASSIM            => DUMMY_ASSIM
    END TYPE TDEFAULT_ICE
  CONTAINS
    ! Setup wrapper over default SURFEX seaflux scheme.
    SUBROUTINE DEFAULT_CONSTRUCT(  THIS, NUM_POINTS )
      USE MODD_SEAFLUX_N, ONLY: XSST, XTICE
      IMPLICIT NONE
        CLASS( TDEFAULT_ICE )              :: THIS
        INTEGER, INTENT( IN )              :: NUM_POINTS
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
        IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:INIT', 0, ZHOOK_HANDLE )
        
        IF( NUM_POINTS /= SIZE( XSST ) ) THEN
            IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:INIT', 1, ZHOOK_HANDLE )
            STOP "Something strange... Let's crash."
        END IF

        IF(NUM_POINTS == 0) THIS%IS_EMPTY = .TRUE.

        THIS%SST => XSST
        THIS%NUM_POINTS = NUM_POINTS
        
        ALLOCATE( THIS%T( NUM_POINTS ) )
        NULLIFY ( THIS%SNOW )
        
        IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:INIT', 1, ZHOOK_HANDLE )
    END SUBROUTINE DEFAULT_CONSTRUCT
    
    ! Wrapper over the default SURFEX ICEFLUX scheme.
    SUBROUTINE DEFAULT_RUN( ICE, FORC, DIAG )
      USE ABSTRACT_MODEL,   ONLY: TFORCING, TICE_DIAG      
      USE MODI_ICE_SEA_FLUX
      IMPLICIT NONE
        CLASS( TDEFAULT_ICE )                   :: ICE
        TYPE ( TFORCING     ), INTENT( IN     ) :: FORC
        TYPE ( TICE_DIAG    ), INTENT( IN OUT ) :: DIAG
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
        IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:RUN', 0, ZHOOK_HANDLE )
        
        CALL ICE_SEA_FLUX(                  &
            DIAG%PZ0ICE ( :             ),  &
            FORC%TA     ( :             ),  &
            FORC%EXNA   ( :             ),  &
            FORC%RHOA   ( :             ),  &
            ICE%T       ( :SIZE(FORC%TA)),  &
            FORC%EXNS   ( :             ),  &
            FORC%QA     ( :             ),  &
            FORC%PRATE_R( :             ),  &
            FORC%PRATE_S( :             ),  &
            FORC%V      ( :             ),  &
            FORC%ZREF   ( :             ),  &
            FORC%UREF   ( :             ),  &
            FORC%PSURF  ( :             ),  &
            DIAG%PQSAT  ( :             ),  &
            DIAG%PSFTH  ( :             ),  &
            DIAG%PSFTQ  ( :             ),  &
            DIAG%PUSTAR ( :             ),  &
            DIAG%PCD    ( :             ),  &
            DIAG%PCDN   ( :             ),  &
            DIAG%PCH    ( :             ),  &
            DIAG%PRI    ( :             ),  &
            DIAG%PRESA  ( :             ),  &
            DIAG%PZ0HICE( :             )   )
            
        IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:RUN', 1, ZHOOK_HANDLE )
    END SUBROUTINE DEFAULT_RUN
    
    ! In default SURFEX ICEFLUX scheme ice surface temperature is defined
    ! by the values in SST field.
    SUBROUTINE DEFAULT_SURF( ICE, TEMP )
      USE MODD_SURF_PAR, ONLY: XUNDEF
      USE MODD_CSTS, ONLY: XTTS
      USE MODD_SEAFLUX_N, ONLY: LHANDLE_SIC, XSIC
      IMPLICIT NONE
        CLASS( TDEFAULT_ICE ) :: ICE
        REAL, INTENT( OUT )   :: TEMP( : )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
        IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:SURF_T', 0, ZHOOK_HANDLE )
        
        ! Extract SIST values from the SST and leave open sea points undefined.
        TEMP = XUNDEF
        IF( LHANDLE_SIC ) THEN
            WHERE(XSIC > 0.) TEMP = ICE%SST
        ELSE
            WHERE(ICE%SST < XTTS) TEMP = ICE%SST
        END IF
        
        IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:SURF_T', 1, ZHOOK_HANDLE )
    END SUBROUTINE DEFAULT_SURF
    
    SUBROUTINE DEFAULT_ALB( ICE, ALB )
      USE MODD_WATER_PAR, ONLY: XALBWATICE
      IMPLICIT NONE
        CLASS( TDEFAULT_ICE ) :: ICE
        REAL, INTENT( OUT )   :: ALB( : )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
        IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:SURF_ALB', 0, ZHOOK_HANDLE )
        
        ALB = XALBWATICE
        
        IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:SURF_ALB', 1, ZHOOK_HANDLE )
    END SUBROUTINE DEFAULT_ALB
    
    ! Since the default SURFEX scheme for the sea ice contains no internal state,
    ! which should be stored in model_field vector, we must explicitly define
    ! masking procedure to pack selected from SST SIST values and store them in
    ! m%T for future usage as one of arguments for SURFEX's ICE_SEA_FLUX routine.
    SUBROUTINE DEFAULT_MASK( M, MASK )
      IMPLICIT NONE
        CLASS( TDEFAULT_ICE ) :: M
        INTEGER, INTENT( IN ) :: MASK( : )
        
        INTEGER :: I
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
        IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:MASK', 0, ZHOOK_HANDLE )
        
        DO I = 1, SIZE( MASK )
            M%T( I ) = M%SST( MASK(I) )
        END DO
        
        IF( LHOOK ) CALL DR_HOOK( 'DEFAULT_ICE:MASK', 1, ZHOOK_HANDLE )
    END SUBROUTINE DEFAULT_MASK
    
    ! Dummy procedures for Default ice scheme. Nothing to do, since we have no
    ! internal state.
    SUBROUTINE DUMMY_PREP( M, HPROGRAM, HATMFILE, HATMFILETYPE, HPGDFILE, HPGDFILETYPE )
      IMPLICIT NONE
        CLASS( TDEFAULT_ICE )              :: M           
        CHARACTER( LEN = * ), INTENT( IN ) :: HPROGRAM    
        CHARACTER( LEN = * ), INTENT( IN ) :: HATMFILE    
        CHARACTER( LEN = * ), INTENT( IN ) :: HATMFILETYPE
        CHARACTER( LEN = * ), INTENT( IN ) :: HPGDFILE    
        CHARACTER( LEN = * ), INTENT( IN ) :: HPGDFILETYPE
    END SUBROUTINE DUMMY_PREP

    SUBROUTINE DUMMY_ASSIM(ICE, HPROGRAM, PSIC_NEW)
      IMPLICIT NONE
        CLASS(TDEFAULT_ICE) :: ICE
        CHARACTER(LEN=6), INTENT(IN) :: HPROGRAM
        REAL, INTENT(IN) :: PSIC_NEW(:)
    END SUBROUTINE DUMMY_ASSIM
END MODULE DEFAULT_ICE
