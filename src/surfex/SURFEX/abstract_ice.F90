MODULE ABSTRACT_ICE
! This module defines basic interface for implementation ice scheme.
!
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original  04/2014
  !
  USE ABSTRACT_SNOW,  ONLY: TABSTRACT_SNOW 
  USE ABSTRACT_MODEL, ONLY: TABSTRACT_MODEL, TFORCING, TICE_DIAG
  IMPLICIT NONE
  PRIVATE

    TYPE, PUBLIC, ABSTRACT, EXTENDS( TABSTRACT_MODEL ) :: TABSTRACT_ICE
        CLASS( TABSTRACT_SNOW ), POINTER :: SNOW !< Pointer to snow model, which represent snow layer upon the ice.
                                                 !! This model prepared and initialized in bind_snow() routine. But
                                                 !! it is possible to explicitly bind allocated snow model to this pointer
                                                 !! through pointer assignment.
      CONTAINS
        PROCEDURE( RUN_MODEL    ), DEFERRED, PASS :: RUN                !< Perform model run for one time step for whole grid.
        PROCEDURE( GET_TEMP     ), DEFERRED, PASS :: SURF_TEMPERATURE   !< Extract surface temperature from ice model to explicit array.
        PROCEDURE( ASSIM_ICE    ), DEFERRED, PASS :: ASSIM
        
        
        PROCEDURE(ALBEDO),DEFERRED,PASS :: SURF_ALB
    END TYPE TABSTRACT_ICE
    
    ABSTRACT INTERFACE
        SUBROUTINE RUN_MODEL( ICE, FORC, DIAG )
          IMPORT :: TABSTRACT_ICE, TFORCING, TICE_DIAG
          IMPLICIT NONE
            CLASS( TABSTRACT_ICE )                   :: ICE
            TYPE ( TFORCING      ), INTENT( IN     ) :: FORC
            TYPE ( TICE_DIAG     ), INTENT( IN OUT ) :: DIAG 
        END SUBROUTINE RUN_MODEL

        SUBROUTINE ASSIM_ICE( ICE, HPROGRAM, PSIC_NEW )
          IMPORT :: TABSTRACT_ICE
          IMPLICIT NONE
            CLASS(TABSTRACT_ICE) :: ICE
            CHARACTER(LEN=6), INTENT(IN) :: HPROGRAM
            REAL, INTENT(IN) :: PSIC_NEW(:)
        END SUBROUTINE ASSIM_ICE
        
        SUBROUTINE GET_TEMP( ICE, TEMP )
          IMPORT :: TABSTRACT_ICE
          IMPLICIT NONE
            CLASS( TABSTRACT_ICE ) :: ICE
            REAL, INTENT( OUT )    :: TEMP( : )
        END SUBROUTINE GET_TEMP
        
        SUBROUTINE ALBEDO( ICE, ALB )
          IMPORT :: TABSTRACT_ICE
          IMPLICIT NONE
            CLASS( TABSTRACT_ICE ) :: ICE
            REAL, INTENT( OUT )    :: ALB( : )
        END SUBROUTINE ALBEDO
    END INTERFACE

END MODULE ABSTRACT_ICE
