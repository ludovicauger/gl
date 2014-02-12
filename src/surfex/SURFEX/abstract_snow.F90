MODULE ABSTRACT_SNOW
! Basic intrface for implementation snow scheme
! 
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original 04/2014
  USE ABSTRACT_MODEL, ONLY: TABSTRACT_MODEL, TFORCING, TICE_DIAG
  IMPLICIT NONE
  PRIVATE
  
    TYPE, PUBLIC, ABSTRACT, EXTENDS( TABSTRACT_MODEL ) :: TABSTRACT_SNOW
        LOGICAL :: LOCKED !< Flag for indication of locked state.
      CONTAINS
        PROCEDURE( RUN_MODEL  ), DEFERRED, PASS :: RUN                            !< Preform model run through the snow layer for one time step.
        PROCEDURE( GET_TEMP   ), DEFERRED, PASS :: SURF_TEMPERATURE               !< Return temperature of uppermost layer of snow.
        
        PROCEDURE( IS_SNOW_EXIST ), DEFERRED, PASS( SNOW ) :: EXISTS              !< Checks snow existence. If we have no snow, or
                                                                                  !! snow scheme should be disabled for some reason,
                                                                                  !! this function returns .FALSE.
        PROCEDURE( HEAT_OUT      ), DEFERRED, PASS( SNOW ) :: HEAT_FLUX_FROM_SNOW !< Fill passed array by values of heat flux from the snow to 
                                                                                  !! ice interface. Used for coupling with ice layer.
        PROCEDURE, PASS :: SURF_ALBEDO
    END TYPE TABSTRACT_SNOW
    
    ABSTRACT INTERFACE
        SUBROUTINE RUN_MODEL( SNOW, T_ICE, FORC, DIAG )
          IMPORT :: TABSTRACT_SNOW, TFORCING, TICE_DIAG
          IMPLICIT NONE
            CLASS( TABSTRACT_SNOW )                  :: SNOW
            REAL,                   INTENT( IN     ) :: T_ICE( : )
            TYPE ( TFORCING      ), INTENT( IN     ) :: FORC
            TYPE ( TICE_DIAG     ), INTENT( IN OUT ) :: DIAG
        END SUBROUTINE RUN_MODEL
        
        SUBROUTINE REM_SNOW( SNOW, MSK )
          IMPORT :: TABSTRACT_SNOW
          IMPLICIT NONE
            CLASS( TABSTRACT_SNOW ) :: SNOW
            LOGICAL, INTENT( IN  )  :: MSK( : )
        END SUBROUTINE REM_SNOW
        
        SUBROUTINE GET_TEMP( SNOW, TEMP )
          IMPORT :: TABSTRACT_SNOW
          IMPLICIT NONE
            CLASS( TABSTRACT_SNOW ) :: SNOW
            REAL, INTENT( OUT )     :: TEMP( : )
        END SUBROUTINE GET_TEMP

        FUNCTION IS_SNOW_EXIST( SNOW ) RESULT( RES )
          IMPORT :: TABSTRACT_SNOW
          IMPLICIT NONE
            CLASS( TABSTRACT_SNOW ) :: SNOW
            LOGICAL                 :: RES( SNOW%NUM_POINTS )
        END FUNCTION IS_SNOW_EXIST
        
        SUBROUTINE HEAT_OUT( SNOW, FLUX )
          IMPORT :: TABSTRACT_SNOW
          IMPLICIT NONE
            CLASS( TABSTRACT_SNOW ) :: SNOW
            REAL,     INTENT( OUT ) :: FLUX( : )
        END SUBROUTINE HEAT_OUT
    END INTERFACE
  CONTAINS
  
    SUBROUTINE SURF_ALBEDO( SNOW, ALB )
        IMPLICIT NONE
        CLASS( TABSTRACT_SNOW ) :: SNOW
        REAL, INTENT( OUT )     :: ALB( : )
    END SUBROUTINE SURF_ALBEDO
END MODULE ABSTRACT_SNOW
