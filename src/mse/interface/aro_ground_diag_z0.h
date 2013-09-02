INTERFACE
SUBROUTINE ARO_GROUND_DIAG_Z0( KBL, KGPCOMP, KLON, KST, KEND, & 
           & KDGUNG, KDGUXG,KDLUNG, KDLUXG,&
           & PINDX, PINDY, OSURFEX_KFROM, &
           & PGZ0, PGZ0H,PCD, KSTEP)

      USE PARKIND1, ONLY : JPRB, JPIM
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!!****  *AC_GROUND_PARAM*  

!!    PURPOSE
!!    -------
!      Get z0; z0h for ALADIN/ALARO with SURFEX
!      Modified ARO_GROUND_DIAG routine to retrieve roughness
!      length at first diagnostic step

!!**  METHOD
!!    ------

!!    EXTERNAL
!!    --------

!!    IMPLICIT ARGUMENTS
!!    ------------------

!!    REFERENCE
!!    ---------

!!    AUTHOR
!!    ------
!!	L. Kraljevic          * Meteo-France *

!!    MODIFICATIONS
!!    -------------
!!      Original    08/2006 
!       M. Mile     06/2012 Modified ARO_GROUND_DIAG to get Roughness Length 
!-------------------------------------------------------------------------------

!*       0.     DECLARATIONS
!               ------------

USE MODD_SURF_PAR,     ONLY : XUNDEF
USE MODD_CSTS,         ONLY : XG
USE MODD_IO_SURF_ARO,  ONLY : LGAUSS

USE MODD_ISBA_n,       ONLY : XZ0, NPATCH
USE MODD_SURF_ATM_n,   ONLY : NR_SEA,    NR_WATER,    NR_TOWN,    NR_NATURE,    &
                              NSIZE_SEA, NSIZE_WATER, NSIZE_TOWN, NSIZE_NATURE 
USE MODI_GOTO_SURFEX

IMPLICIT NONE

!*      0.1    declarations of arguments

 
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KBL       ! NPROMA-packat number
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KGPCOMP
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KLON      ! horizontal dimension
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KST       ! start of physical values
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KEND      ! end of physical values
                                                  ! bottom to top, -1 otherwise
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KDGUNG, KDGUXG,KDLUNG, KDLUXG !dim param
                                                  ! to fill E-Zone
LOGICAL,                 INTENT(IN)  :: OSURFEX_KFROM  ! for communications
REAL(KIND=JPRB), DIMENSION(KLON),   INTENT(IN)  :: PINDX     ! x coordinate on the plane
REAL(KIND=JPRB), DIMENSION(KLON),   INTENT(IN)  :: PINDY     ! y coordinate on the plane
REAL(KIND=JPRB), DIMENSION(KLON),   INTENT(OUT) :: PGZ0      ! rougness lenght for momentum
REAL(KIND=JPRB), DIMENSION(KLON),   INTENT(OUT) :: PGZ0H     ! rouhness length for heat 
REAL(KIND=JPRB), DIMENSION(KLON),   INTENT(OUT) :: PCD       ! Echange coefficient
INTEGER(KIND=JPIM),                 INTENT(IN)  :: KSTEP

END SUBROUTINE ARO_GROUND_DIAG_Z0
END INTERFACE
