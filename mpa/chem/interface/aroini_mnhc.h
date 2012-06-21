INTERFACE
SUBROUTINE AROINI_MNHC(OUSECHEM, OORILAM, ODUST, KDAY,&
                       KMONTH, KYEAR, KLUOUT, KPROC)

!!
!!*** *AROINI_MNHC*
!!
!!    PURPOSE
!!    -------
!        initialize chemical variables
!        initialize chemical core system
!!
!!
!!    AUTHOR
!!    ------
!!    P. Tulet  *CNRM / GMEI* and contributors of MesoNH-C (K. Shure, C. Mari, V. Crassier)
!!
!!    MODIFICATIONS
!!    -------------
!!    Original 02/04/05
!!
!!    EXTERNAL
!!    --------
USE MODI_CH_INIT_SCHEME
USE MODI_CH_INIT_CCS
USE MODI_CH_INIT_JVALUES
USE MODI_CH_AER_INIT_SOA
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
USE MODD_CONF,        ONLY: CCONF
USE MODD_CH_M9
USE MODD_CH_MNHC_n 
USE MODD_CH_SOLVER_n
USE MODD_CH_AEROSOL 
USE MODD_DUST
USE MODE_DUSTOPT
USE PARKIND1  ,ONLY : JPIM

!!
!!
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
LOGICAL, INTENT(IN)  :: OUSECHEM
LOGICAL, INTENT(IN)  :: ODUST
LOGICAL, INTENT(IN)  :: OORILAM
INTEGER(KIND=JPIM), INTENT(IN)  :: KLUOUT   ! output listing channel
INTEGER(KIND=JPIM), INTENT(IN)  :: KYEAR    ! year of initialization
INTEGER(KIND=JPIM), INTENT(IN)  :: KMONTH   ! month of initialization
INTEGER(KIND=JPIM), INTENT(IN)  :: KDAY     ! day of initialization
INTEGER(KIND=JPIM), INTENT(IN)  :: KPROC    ! proc number
!
END SUBROUTINE AROINI_MNHC
END INTERFACE
