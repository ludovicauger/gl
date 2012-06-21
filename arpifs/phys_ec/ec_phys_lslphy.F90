SUBROUTINE EC_PHYS_LSLPHY(&
!---------------------------------------------------------------------
! - INPUT .
 & KST,KEND,LDLFSTEP,PDTPHY, &
!---------------------------------------------------------------------
! - INPUT/OUTPUT .
 & PULP9,PVLP9,PTLP9,PGFLLP9, &
 & PSAVTEND,PGFLSLP, &
!---------------------------------------------------------------------
! - INPUT-TEST .
 &CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NFLSA    ,NFLEN 
USE YOMDYN   , ONLY : TDT
USE YOMPHY2  , ONLY : TSPHY
USE YOMSLPHY , ONLY : NVTEND
USE YOM_YGFL , ONLY : YGFL

#ifdef DOC
!**** *EC_PHYS_LSLPHY* - Grid point calculations: get EC physical tendencies.

!     Purpose.
!     --------
!           Grid point calculations: get EC physical tendencies
!           computed at the previous time step (lagged physics)
!           to simulate a non lagged physics.

!**   Interface.
!     ----------
!        *CALL* *EC_PHYS_LSLPHY(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        KST       : first element of work.
!        KEND      : last element of work.
!        LDLSLPHY  : .T.: split physics activated.
!        LDLFSTEP  : .T.: first time-step?
!        PDTPHY    : timestep used in the physics.

!     INPUT/OUTPUT:
!     -------------
!        PULP9     : quantity in U-wind eqn for split physics to be
!                    interpolated at the origin point 
!        PVLP9     : quantity in V-wind eqn for split physics to be
!                    interpolated at the origin point 
!        PTLP9     : quantity in T eqn for split physics to be
!                    interpolated at the origin point 
!        PGFLLP9   : unified_treatment grid-point fields to be
!                    interpolated at the origin point for split physics
!     INPUT-TEST:
!     -----------
!        CDLOCK    : contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!       K. YESSAD after old version of CPG. 

!     Modifications.
!     --------------
!      Original : 01-08-13
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN)  :: KST
INTEGER_M,INTENT(IN)  :: KEND
LOGICAL,INTENT(IN)    :: LDLFSTEP
REAL_B,INTENT(IN)     :: PDTPHY

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)  :: PULP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PVLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PTLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PGFLLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PSAVTEND(NPROMA,NFLEVG,NVTEND)
REAL_B,INTENT(INOUT)  :: PGFLSLP(NPROMA,NFLEVG,YGFL%NDIMSLP)

! * INPUT-TEST:
CHARACTER*14,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'EC_PHYS_LSLPHY')&
 & CALL ABOR1('EC_PHYS_LSLPHY: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

IF(PDTPHY /= TDT) THEN
  TSPHY = MAX(PDTPHY,_ONE_)
ENDIF

CALL GPADDSLPHY(LDLFSTEP,KST,KEND,TSPHY &
 &,PSAVTEND,PGFLSLP &
 &,PULP9(1,1),PVLP9(1,1),PTLP9(1,1),PGFLLP9(1,1))

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EC_PHYS_LSLPHY
