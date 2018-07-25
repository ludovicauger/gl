MODULE THEORETIC_SNOW
! Simplest snow model, based on assumption of constancy of snow thickness and 
! properties during modelr run.
!
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original  04/2014

  USE ABSTRACT_SNOW,  ONLY: TABSTRACT_SNOW
  
  USE YOMHOOK,        ONLY: LHOOK, DR_HOOK
  USE PARKIND1,       ONLY: JPRB 
  IMPLICIT NONE
  PRIVATE
  
    INTEGER, SAVE :: NUM_SNOW_LAYERS
    REAL,    SAVE :: SNOW_HEIGHT
  
    TYPE, PUBLIC, EXTENDS( TABSTRACT_SNOW ) :: TTHEORETIC_SNOW      
        INTEGER ::      & 
            NUM_LAYERS
        REAL, DIMENSION( :, : ), POINTER ::    &
            T,          &
            Z,          &
            DZ,         &
            Z_DIFF
        REAL, DIMENSION( : ),   POINTER :: &
            F_BOTTOM,   &   !< Heat flux from the snow to snow-ice interface.
            ALBEDO          !< Snow integral albedo.
      CONTAINS
        PROCEDURE :: CONSTRUCT        => CONSTRUCT_SNOW        
        PROCEDURE :: RUN              => RUN_SNOW
        PROCEDURE :: SURF_TEMPERATURE => SURF_SNOW
        
        PROCEDURE :: EXISTS
        PROCEDURE :: HEAT_FLUX_FROM_SNOW
        
        PROCEDURE :: PREP             => SNOW_PREP
        
        PROCEDURE :: SURF_ALBEDO
        
        PROCEDURE :: GET_MODEL_FIELDS
    END TYPE TTHEORETIC_SNOW
    
  CONTAINS
    !===========================================================================
    !TODO: perform snow PREP
    !===========================================================================
    SUBROUTINE SNOW_PREP( M, HPROGRAM, HATMFILE, HATMFILETYPE, HPGDFILE, HPGDFILETYPE )
      USE MODD_SURF_PAR,  ONLY: XUNDEF
      IMPLICIT NONE
        CLASS( TTHEORETIC_SNOW )           :: M           
        CHARACTER( LEN = * ), INTENT( IN ) :: HPROGRAM    
        CHARACTER( LEN = * ), INTENT( IN ) :: HATMFILE    
        CHARACTER( LEN = * ), INTENT( IN ) :: HATMFILETYPE
        CHARACTER( LEN = * ), INTENT( IN ) :: HPGDFILE    
        CHARACTER( LEN = * ), INTENT( IN ) :: HPGDFILETYPE
        
        INTEGER       :: I
        REAL, POINTER :: Z_ICE_SURF_TEMPERATURE(:)
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:PREP', 0, ZHOOK_HANDLE )
        
        WRITE(*,*) 'Looking for ice temperature...'
        NULLIFY( Z_ICE_SURF_TEMPERATURE )
        DO I = 1, SIZE( M%MF )
            IF( M%MF(I)%C_NAME == 'TICE' ) THEN
                WRITE(*,*) 'Found'
                IF( ASSOCIATED(M%MF(I)%P1) ) Z_ICE_SURF_TEMPERATURE => M%MF(I)%P1
                IF( ASSOCIATED(M%MF(I)%P2) ) Z_ICE_SURF_TEMPERATURE => M%MF(I)%P2(:,1)
            END IF
        END DO
        IF( .NOT. ASSOCIATED( Z_ICE_SURF_TEMPERATURE ) ) STOP 'NOT found.'
        
        !-----------------------------------------------------------------------
        !Fill each snow layer by the ice surface temperature
        DO I = 1, M%NUM_LAYERS
            WHERE(M%T(:,I) == XUNDEF) M%T(:,I) = Z_ICE_SURF_TEMPERATURE
        END DO
        !-----------------------------------------------------------------------
        
        WHERE( Z_ICE_SURF_TEMPERATURE /= XUNDEF ) M%ALBEDO = 0.85
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:PREP', 1, ZHOOK_HANDLE )
    END SUBROUTINE SNOW_PREP

    !===========================================================================
    ! Allocate snow variables and setup model grid.
    !===========================================================================
    SUBROUTINE CONSTRUCT_SNOW( THIS, NUM_POINTS )
      USE MODD_SURF_PAR,  ONLY: XUNDEF
      USE MODN_SIMPL_ICE, ONLY: NICE_SNOW_NLAYERS,  &
                                XICE_SNOW_HEIGHT
      USE MODI_SET_GRID
      USE MODI_ABOR1_SFX
      IMPLICIT NONE
        CLASS( TTHEORETIC_SNOW ) :: THIS
        INTEGER, INTENT( IN )    :: NUM_POINTS
        
        INTEGER :: I, N
        REAL    :: Z_SKIN
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:CONSTRUCT', 0, ZHOOK_HANDLE )
        !
        !   Specification of ice layer depths
        IF ( NICE_SNOW_NLAYERS < 3 ) THEN
            CALL ABOR1_SFX('Less than 3 snow layers.')
        END IF
        
        NUM_SNOW_LAYERS = NICE_SNOW_NLAYERS
        SNOW_HEIGHT     = XICE_SNOW_HEIGHT
        
        THIS%NUM_POINTS = NUM_POINTS
        THIS%NUM_LAYERS = NUM_SNOW_LAYERS
        
        THIS%LOCKED     = .FALSE.
        
        ALLOCATE( &
                  THIS%Z     ( THIS%NUM_POINTS, THIS%NUM_LAYERS ),  &
                  THIS%DZ    ( THIS%NUM_POINTS, THIS%NUM_LAYERS ),  &
                  THIS%Z_DIFF( THIS%NUM_POINTS, THIS%NUM_LAYERS ),  &
                  THIS%T     ( THIS%NUM_POINTS, THIS%NUM_LAYERS )   &
                )
        ALLOCATE(  THIS%F_BOTTOM( NUM_POINTS ),    &
                   THIS%ALBEDO  ( NUM_POINTS ) )
        
        THIS%T         = XUNDEF
        THIS%ALBEDO    = XUNDEF
        THIS%F_BOTTOM  = XUNDEF
        
        THIS%Z         = XUNDEF

        IF( NUM_POINTS > 0 ) THEN        
            IF( SNOW_HEIGHT > 0.2 ) THEN
                Z_SKIN = 0.05
            ELSE
                Z_SKIN = SNOW_HEIGHT*0.05/0.2
            END IF
            CALL SET_GRID( Z_SKIN, SNOW_HEIGHT, THIS%Z, THIS%DZ, THIS%Z_DIFF )
        END IF
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:CONSTRUCT', 1, ZHOOK_HANDLE )
    END SUBROUTINE CONSTRUCT_SNOW
    
    !===========================================================================
    ! Perform model run.
    !===========================================================================
    SUBROUTINE RUN_SNOW( SNOW, T_ICE, FORC, DIAG )
      USE MODD_CSTS,     ONLY: XTTSI,   &
                               XCPD,    &
                               XSTEFAN, &
                               XLSTT,   &
                               XOMEGA,  &
                               XDAY
                               
      USE MODD_SURF_PAR, ONLY: XUNDEF
      
      USE MODD_SURF_ATM, ONLY: LDRAG_COEF_ARP,  &
                               LRRGUST_ARP,     &
                               XRRSCALE,        &
                               XRRGAMMA,        &
                               XUTILGUST,       &
                               XRIMAX 
      
      USE MODD_SNOW_PAR, ONLY: XZ0SN_ICE,   &
                               XZ0HSN_ICE,  &
                               XWCRN
      
      USE MODE_SNOW3L,   ONLY: SNOW3LSCAP
      USE MODE_THERMOS,  ONLY: QSATI,   &
                               QSAT,    & 
                               DQSATI,  &
                               DQSAT
      USE MODE_ICE_ALBEDO
      
      USE MODI_LIN_SPACE
      USE MODI_SOIL_HEATDIF
      USE MODI_SURFACE_RI
      USE MODI_SURFACE_AERO_COND
      USE MODI_SURFACE_CD
      USE MODI_WIND_THRESHOLD
      USE MODI_SURFACE_CDCH_1DARP
 
      USE MODN_SIMPL_ICE
      
      USE ABSTRACT_MODEL, ONLY: TFORCING, TICE_DIAG
      IMPLICIT NONE
        CLASS( TTHEORETIC_SNOW )               :: SNOW
        REAL,                 INTENT( IN     ) :: T_ICE( : )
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
            
            ZVMOD,      &
            ZAC,        &
            ZRA,        &
            ZUSTAR2,    &
            
            ZCT,        &
            ZTTSI,      &
            ZSNOWEMISS, &
            ZTERM2,     &
            ZTERM1,     &
            ZEXT,       &
            ZGRAINSIZE, &
            
            ZBALANCE,   &
            ZLINTERM,   &
            
            Z_ALPHA, Z_BETA, Z_GAMMA_T, Z_GAMMA_Q,  &
            PPET_A_SFC, PPET_B_SFC,                 &
            PPEQ_A_SFC, PPEQ_B_SFC,                 &
            
            Z_TMP,      &
            
            ZRRCOR,     &
            ZFP,        &
            Z_TMP2
        REAL, DIMENSION( SIZE( FORC%TA ), SNOW%NUM_LAYERS ) :: &
            ZSNOWCOND,   &
            ZSNOWHCAP,   &
            Z_DQ_DZ,     &
            Z_Q_Z,       &
            Z_FLUX_COR
            
        
        INTEGER :: I, M
        REAL    :: RHOSNOW
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:RUN', 0, ZHOOK_HANDLE )
        
        M = SIZE( FORC%TA )

        ZDIRCOSZW = 1.
        !
        Z_RI   (:) = XUNDEF
        Z_CH   (:) = XUNDEF
        Z_CD   (:) = XUNDEF
        Z_CDN  (:) = XUNDEF
        !
        Z_SFTH (:)=XUNDEF
        Z_SFTQ (:)=XUNDEF
        Z_USTAR(:)=XUNDEF
        Z_RESA (:)=XUNDEF
        
        !-----------------------------------------------------------------------
        ! Initialization of snow temperature in points with new snow
        DO I = 1, M
            IF( SNOW%T( I, 1 ) == XUNDEF ) THEN
                CALL LIN_SPACE( T_ICE( I ) - 1., T_ICE( I ), SNOW%Z( I, : ), SNOW%T( I, : ) )
                SNOW%ALBEDO = 0.85
            ELSE
            END IF
        END DO
        !-----------------------------------------------------------------------
        
        !-----------------------------------------------------------------------
        ! Snow albedo evolution
        IF( .NOT.SNOW%LOCKED ) THEN
            WHERE( SNOW%T(:M,1) < 273.16 )
                SNOW%ALBEDO(:M) = MAX( .5, SNOW%ALBEDO(:M) - 0.008*FORC%TSTEP/XDAY )
            ELSEWHERE
                ! Some kind of wet snow's albedo degradation
                SNOW%ALBEDO(:M) = (SNOW%ALBEDO(:M) - .5)*EXP( -0.24*FORC%TSTEP/XDAY ) + .5
            END WHERE

            ! correction of snow albedo in case of snowfall
            ZEXT = 1.E2/MAX( 50., 109. + 6.*( FORC%TA - 273.16 ) + 26.*SQRT(FORC%V) )
            ZEXT = MIN(1.,FORC%TSTEP*FORC%PRATE_S*ZEXT)            
            SNOW%ALBEDO(:M) = 0.85*ZEXT + ( 1. - ZEXT )*SNOW%ALBEDO(:M)
            
        END IF
        !-----------------------------------------------------------------------
        
        !-----------------------------------------------------------------------
        ! Saturated specified humidity near the snow surface
        Z_QSAT  = QSATI ( SNOW%T(:M,1), FORC%PSURF        )
        Z_DQSAT = DQSATI( SNOW%T(:M,1), FORC%PSURF, Z_QSAT )
        !-----------------------------------------------------------------------
        
        !-----------------------------------------------------------------------
        ! Calculate the drag coefficient for momentum (z_CD)
        
        ! Richardson number
        CALL SURFACE_RI(SNOW%T(:M,1), Z_QSAT, FORC%EXNS, FORC%EXNA, FORC%TA, FORC%QA, FORC%ZREF, FORC%UREF, ZDIRCOSZW, FORC%V, Z_RI)  
        Z_RI(:) = MIN(Z_RI(:),XRIMAX)
        
        ! Z0 for  snow
        Z_Z0HICE(:) = XZ0HSN_ICE
        Z_Z0ICE (:) = XZ0SN_ICE

        ! Drag coefficient
        ZVMOD = WIND_THRESHOLD( FORC%V, FORC%UREF )
        IF ( LDRAG_COEF_ARP ) THEN
            CALL SURFACE_CDCH_1DARP(FORC%ZREF, Z_Z0ICE, Z_Z0HICE , ZVMOD, FORC%TA, SNOW%T(:M,1), &
                                    FORC%QA, Z_QSAT, Z_CD, Z_CDN, Z_CH                 )  
            ZRA(:) = 1. / ( Z_CH(:) * ZVMOD(:) )
        ELSE
            CALL SURFACE_CD( Z_RI, FORC%ZREF, FORC%UREF, Z_Z0ICE, Z_Z0HICE , Z_CD, Z_CDN)
            ! Drag coefficient for heat and aerodynamical resistance
            CALL SURFACE_AERO_COND( Z_RI, FORC%ZREF, FORC%UREF, ZVMOD, Z_Z0ICE, Z_Z0HICE , ZAC, ZRA, Z_CH )
        END IF
        ZUSTAR2 = Z_CD*ZVMOD**2
        Z_RESA(:) = ZRA(:)
       
        IF ( LRRGUST_ARP ) THEN
            ZFP(:)=MAX(0.0,FORC%PRATE_R(:)+FORC%PRATE_S(:))
            ZRRCOR(:)=SQRT(1.0+((((ZFP(:)/(ZFP(:)+XRRSCALE))**XRRGAMMA)*XUTILGUST)**2) &
              /(Z_CD(:)*ZVMOD(:)**2))  

            Z_CD  = Z_CD *ZRRCOR
            Z_CH  = Z_CH *ZRRCOR
            Z_CDN = Z_CDN*ZRRCOR
        ENDIF
        !----------------------------------------------------------------------- 
        
        !-----------------------------------------------------------------------
        ! Snow temperature evolution
        
        !TODO: rhoSnow should be array 
        RHOSNOW = 300.         
        ! Initializations

        ! Snow thermal conductivity [W/(K m)]
        DO I = 1, M
          ZSNOWCOND( I, : ) = &
            0.02 + 2.5E-6*RHOSNOW**2 +&
            ( -0.06023 - 2.5425/( SNOW%T( I, : ) - 289.99 ) )*(1.E5/FORC%PSURF( I ) )
        END DO

        ! Snow volumetric heat capacity [J/(m3 K)]
        ZSNOWHCAP(:,:) = SNOW3LSCAP( RHOSNOW )

        ! Thermal resistance of snow, McNider et al. 1994        
        ZCT = 1./SQRT( ZSNOWHCAP( :, 1 )*ZSNOWCOND( :, 1 )/XOMEGA*0.5 )
        ZCT = 1./( ZSNOWHCAP( :, 1 )*SNOW%Z(:M,1) )

        ! Deep temperature for lower boundary condition
        ZTTSI(:) = T_ICE

        ! Snow emissivity of longwave radiation  
        ZSNOWEMISS  = .99
        
        
        ZGRAINSIZE = 1.6E-4 + 1.1E-13*RHOSNOW**4
        ! Shortwave radiation extinction coefficient, Bohern and Barkstrom 1974, [1/m]
        ZEXT       = 3.8E-3*RHOSNOW/SQRT( ZGRAINSIZE )

        DO I = 1, M
            Z_Q_Z  (I,:) = ( 1. - SNOW%ALBEDO(I) )*FORC%SW(I)*EXP(-ZEXT(I)*SNOW%Z(I,:))
            Z_DQ_DZ(I,:) = Z_Q_Z  (I,:)*ZEXT(I)
            Z_FLUX_COR(I,:) = Z_DQ_DZ(I,:)*SNOW%DZ(I,:)
        END DO

        !coefficients for implicit coupling
        Z_TMP = (1. - FORC%PPET_A_COEF*FORC%RHOA*Z_CH*ZVMOD)
        
        PPET_A_SFC = -FORC%PPET_A_COEF*FORC%RHOA*Z_CH*ZVMOD*(FORC%EXNA/FORC%EXNS)/Z_TMP
        PPET_B_SFC = FORC%PPET_B_COEF*FORC%EXNA/Z_TMP
        
        Z_TMP = 1. - FORC%PPEQ_A_COEF*FORC%RHOA*Z_CH*ZVMOD
        
        PPEQ_A_SFC = - FORC%PPEQ_A_COEF*FORC%RHOA*Z_CH*ZVMOD*Z_DQSAT/Z_TMP
        PPEQ_B_SFC = (FORC%PPEQ_B_COEF - FORC%PPEQ_A_COEF*FORC%RHOA*Z_CH*ZVMOD*( Z_QSAT - Z_DQSAT*SNOW%T(:M,1) ) )/Z_TMP
        
        !surface energy balance
        
        Z_TMP = 0.
        WHERE( PPET_A_SFC*SNOW%T(:M,1) + PPET_B_SFC > 273.16 ) Z_TMP = 1.
        
        Z_ALPHA = 1./(FORC%TSTEP*ZCT)                                           &
                  + 4.*ZSNOWEMISS*XSTEFAN*SNOW%T(:M,1)**3                       &
                  + FORC%RHOA*XCPD*Z_CH*ZVMOD/FORC%EXNS                         &
                  + XLSTT*FORC%RHOA*Z_CH*ZVMOD*Z_DQSAT                          &
                  + ZSNOWCOND(:,1)/SNOW%Z_DIFF(:M,1)                            &
                  - Z_TMP*FORC%PRATE_R*4187.*PPET_A_SFC
        
        Z_BETA  = 1./(FORC%TSTEP*ZCT)*SNOW%T(:M,1)                              &
                  + ( 1. - SNOW%ALBEDO(:M) )*(FORC%SW - Z_Q_Z(:,1))             &
                  + FORC%LW                                                     &
                  + 3.*ZSNOWEMISS*XSTEFAN*SNOW%T(:M,1)**4                       &
                  - XLSTT*FORC%RHOA*Z_CH*ZVMOD*( Z_QSAT - Z_DQSAT*SNOW%T(:M,1) )&
                  + Z_TMP*FORC%PRATE_R*4187.*(PPET_B_SFC - 273.16)
                
        Z_GAMMA_T = FORC%RHOA*XCPD*Z_CH*ZVMOD/FORC%EXNA
        Z_GAMMA_Q = FORC%RHOA*XLSTT*Z_CH*ZVMOD
        
        Z_TMP = Z_ALPHA - Z_GAMMA_T*PPET_A_SFC - Z_GAMMA_Q*PPEQ_A_SFC
        
        ZTERM1 = (Z_BETA + Z_GAMMA_T*PPET_B_SFC + Z_GAMMA_Q*PPEQ_B_SFC)/Z_TMP
        ZTERM2 = ZSNOWCOND(:,1)/SNOW%Z_DIFF(:M,1)/Z_TMP

        Z_TMP = 0.
        ! Determine the soil temperatures:        
        CALL SOIL_HEATDIF(FORC%TSTEP,SNOW%DZ(:M,:),SNOW%Z_DIFF(:M,:),ZSNOWCOND,      &
                          ZSNOWHCAP,ZCT,ZTERM1,ZTERM2,Z_TMP,ZTTSI,SNOW%T(:M,:), Z_TMP2, PFLUX_COR=Z_FLUX_COR )

        WHERE( SNOW%T(:M,:) > 273.15 )
            SNOW%T(:M,:) = 273.15
        END WHERE
        !-----------------------------------------------------------------------
        
        !-----------------------------------------------------------------------
        ! The fluxes

        Z_SFTH (:) = XCPD * FORC%RHOA(:) * Z_CH(:) * ZVMOD(:) * ( (1. -      PPET_A_SFC)*SNOW%T(:M,1) - PPET_B_SFC ) 
        Z_SFTQ (:) =        FORC%RHOA(:) * Z_CH(:) * ZVMOD(:) * ( Z_QSAT(:) - PPEQ_A_SFC *SNOW%T(:M,1) - PPEQ_B_SFC )
        Z_USTAR(:) = SQRT(ZUSTAR2(:))
        
        DIAG%PZ0ICE (:M) = Z_Z0ICE
        DIAG%PZ0HICE(:M) = Z_Z0HICE
        !  surface fluxes : latent heat, sensible heat, friction fluxes
        DIAG%PSFTH  (:M) = Z_SFTH
        DIAG%PSFTQ  (:M) = Z_SFTQ                      
        DIAG%PUSTAR (:M) = Z_USTAR                       

        DIAG%PQSAT  (:M) = Z_QSAT
        DIAG%PCD    (:M) = Z_CD
        DIAG%PCDN   (:M) = Z_CDN
        DIAG%PCH    (:M) = Z_CH
        DIAG%PRI    (:M) = Z_RI
        DIAG%PRESA  (:M) = Z_RESA
        
        !-----------------------------------------------------------------------
        ! Heat flux from snow to ice.

        ! Ice albedo hard coded to 0.5, but this shouldn't play any significant role.
        SNOW%F_BOTTOM(:M) = &
            ( 1. - SNOW%ALBEDO(:M) )*( 1. - 0.5 )*FORC%SW*EXP( -ZEXT*SNOW_HEIGHT ) &
            - ZSNOWCOND( :, SNOW%NUM_LAYERS ) * (T_ICE - SNOW%T( :M, SNOW%NUM_LAYERS )) / SNOW%Z_DIFF( :M, SNOW%NUM_LAYERS )
        !-----------------------------------------------------------------------

        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:RUN', 1, ZHOOK_HANDLE )
    END SUBROUTINE RUN_SNOW
    
    !===========================================================================
    ! Get snow surface temperature.
    !===========================================================================
    SUBROUTINE SURF_SNOW( SNOW, TEMP )
      IMPLICIT NONE
        CLASS( TTHEORETIC_SNOW ) :: SNOW
        REAL, INTENT( OUT )      :: TEMP( : )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:SURF_T', 0, ZHOOK_HANDLE )
        
        TEMP = SNOW%T( :, 1 )
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:SURF_T', 1, ZHOOK_HANDLE )
    END SUBROUTINE SURF_SNOW
    
    SUBROUTINE SURF_ALBEDO( SNOW, ALB )
      IMPLICIT NONE
        CLASS( TTHEORETIC_SNOW ) :: SNOW
        REAL, INTENT( OUT )      :: ALB( : )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:SURF_ALB', 0, ZHOOK_HANDLE )
        
        ALB = SNOW%ALBEDO
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:SURF_ALB', 1, ZHOOK_HANDLE )
    END SUBROUTINE SURF_ALBEDO
    
    !===========================================================================
    ! Check for snow existence. For this simple model we always have snow.
    !===========================================================================
    FUNCTION EXISTS( SNOW ) RESULT( RES )
      IMPLICIT NONE
        CLASS( TTHEORETIC_SNOW ) :: SNOW
        LOGICAL                  :: RES( SNOW%NUM_POINTS )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:EXISTS', 0, ZHOOK_HANDLE )
        
        RES = .TRUE.
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:EXISTS', 1, ZHOOK_HANDLE )
    END FUNCTION EXISTS
    
    !===========================================================================
    ! Return heat flux from snow to ice.
    !===========================================================================
    SUBROUTINE HEAT_FLUX_FROM_SNOW( SNOW, FLUX )
      IMPLICIT NONE
        CLASS( TTHEORETIC_SNOW ) :: SNOW
        REAL, INTENT( OUT ) :: FLUX( : )
        
        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:HEAT_FLUX_FROM_SNOW', 0, ZHOOK_HANDLE )
        
        FLUX = SNOW%F_BOTTOM(:SIZE(FLUX))
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:HEAT_FLUX_FROM_SNOW', 1, ZHOOK_HANDLE )
    END SUBROUTINE HEAT_FLUX_FROM_SNOW
    
    SUBROUTINE GET_MODEL_FIELDS( M, MF )
        USE ABSTRACT_MODEL, ONLY: MODEL_FIELD
        IMPLICIT NONE
        CLASS( TTHEORETIC_SNOW ),         INTENT( IN  ) :: M
        TYPE( MODEL_FIELD ), ALLOCATABLE, INTENT( OUT ) :: MF(:)

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
        
        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:GET_MODEL_FIELDS', 0, ZHOOK_HANDLE )
        
        ALLOCATE( MF(3) )
        
        MF    = [MODEL_FIELD(                      &
                   'TSNOW_ICE',                    &
                   'Snow temperature',             &
                   'K',                            &
                   [M%NUM_POINTS, M%NUM_LAYERS, 0],&
                   P2 = M%T                        &
                            ),                     &
                 MODEL_FIELD(                      &
                   'ASNOW_ICE',                    &
                   'Snow albedo',                  &
                   'dimensionless',                &
                   [M%NUM_POINTS, 0, 0],           &
                   P1 = M%ALBEDO                   &
                            ),                     &
                 !MODEL_FIELD( P2 = M%Z,        L_INTERNAL = .TRUE. ), &
                 !MODEL_FIELD( P2 = M%DZ,       L_INTERNAL = .TRUE. ), &
                 !MODEL_FIELD( P2 = M%Z_DIFF,   L_INTERNAL = .TRUE. ), &
                 MODEL_FIELD( N_CONFIG=[0,0,0], P1 = M%F_BOTTOM, L_INTERNAL = .TRUE. )  &
                ]

        IF( LHOOK ) CALL DR_HOOK( 'THEORETIC_SNOW:GET_MODEL_FIELDS', 1, ZHOOK_HANDLE )
    END SUBROUTINE GET_MODEL_FIELDS
END MODULE THEORETIC_SNOW
