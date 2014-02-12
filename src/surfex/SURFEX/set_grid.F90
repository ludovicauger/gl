!===============================================================================
!> Subroutine fills arrays, which define vertical grid for SOIL_HEATDIF routine.
!
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original  04/2014
!===============================================================================
SUBROUTINE SET_GRID( ZMIN, ZMAX, Z, DZ, Z_DIFF )
  USE MODD_SURF_PAR, ONLY: XUNDEF

  USE MODI_LIN_SPACE
  
  USE YOMHOOK,    ONLY: LHOOK, DR_HOOK
  USE PARKIND1,   ONLY: JPRB
  IMPLICIT NONE
    REAL, INTENT( IN  )    :: ZMIN,    & !< Skin layer depth, m
                              ZMAX       !< Total depth of vertical grid, m
    REAL, INTENT( IN OUT ) :: Z( :, : )  !< Depth of lower boundary for each vertical layer, m
    REAL, DIMENSION( SIZE(Z,1), SIZE(Z,2) ), INTENT( OUT ) :: &
                              DZ, &      !< Thickness of each layer, m
                              Z_DIFF     !< Distanse between consecutive layer middle points, m
    
    INTEGER :: I, N, NPOINTS, NLAYER
    
    REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
    IF( LHOOK ) CALL DR_HOOK( 'SET_GRID', 0, ZHOOK_HANDLE )
    
    NPOINTS = SIZE( Z, 1 )
    NLAYER  = SIZE( Z, 2 )
    
    IF( ABS(Z( 1, 1 ) - XUNDEF) < 1.E-2 ) THEN
        DO I = 1, NPOINTS
            CALL LIN_SPACE( ZMIN, ZMAX, [( REAL(N), N = 1, NLAYER )], Z( I, : ) )
        END DO
    END IF

    DZ    ( :, 1 ) =     Z( :, 1 ) 
    Z_DIFF( :, 1 ) = 0.5*Z( :, 2 )

    DO I = 2, SIZE( Z, 2 ) - 1
        DZ    ( :, I ) =       Z( :, I     ) - Z( :, I - 1 )
        Z_DIFF( :, I ) = 0.5*( Z( :, I + 1 ) - Z( :, I - 1 ) )
    END DO

    N = NLAYER
    DZ    ( :, N ) =       Z( :, N ) - Z( :, N - 1 )
    Z_DIFF( :, N ) = 0.5*( Z( :, N ) - Z( :, N - 1 ) )
    
    IF( LHOOK ) CALL DR_HOOK( 'SET_GRID', 1, ZHOOK_HANDLE )
END SUBROUTINE SET_GRID
