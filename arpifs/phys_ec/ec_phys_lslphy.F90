SUBROUTINE EC_PHYS_LSLPHY(&
!---------------------------------------------------------------------
! - INPUT .
 & KST,KEND,LDLFSTEP,PDTPHY,PGP, &
!---------------------------------------------------------------------
! - INPUT/OUTPUT .
 & PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9, &
!---------------------------------------------------------------------
! - INPUT-TEST .
 &CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NFLSA    ,NFLEN    ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPL     ,LSPI     ,&
            &LSPA     ,LGPO3    ,LSPO3
USE YOMDYN   , ONLY : TDT
USE YOMPHY2  , ONLY : TSPHY
USE YOMDPHY  , ONLY : NVTEND   ,NGP
USE PTRGPD   , ONLY : MVTEND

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
!        PGP       : surface fields.

!     INPUT/OUTPUT:
!     -------------
!        PULP9     : quantity in U-wind eqn for split physics to be
!                    interpolated at the origin point 
!        PVLP9     : quantity in V-wind eqn for split physics to be
!                    interpolated at the origin point 
!        PTLP9     : quantity in T eqn for split physics to be
!                    interpolated at the origin point 
!        PQLP9     : quantity in q eqn for split physics to be
!                    interpolated at the origin point 
!        PO3LP9    : quantity in ozone eqn for split physics to be
!                    interpolated at the origin point 
!        PLLP9     : quantity in ql eqn for split physics to be
!                    interpolated at the origin point 
!        PILP9     : quantity in qi eqn for split physics to be
!                    interpolated at the origin point 
!        PALP9     : quantity in qa eqn for split physics to be
!                    interpolated at the origin point 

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
REAL_B,INTENT(IN)     :: PGP(NPROMA,NGP)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)  :: PULP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PVLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PTLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PQLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PO3LP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PLLP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PILP9(NPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT)  :: PALP9(NPROMA,NFLSA:NFLEN)

! * INPUT-TEST:
CHARACTER*14,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:

REAL_B :: ZPBUP9(NPROMA,NFLEVG)
REAL_B :: ZPBVP9(NPROMA,NFLEVG)
REAL_B :: ZPBTP9(NPROMA,NFLEVG)
REAL_B :: ZPBQP9(NPROMA,NFLEVG)
REAL_B :: ZPBLP9(NPROMA,NFLEVG)
REAL_B :: ZPBIP9(NPROMA,NFLEVG)
REAL_B :: ZPBAP9(NPROMA,NFLEVG)
REAL_B :: ZPBO3P9(NPROMA,NFLEVG)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'EC_PHYS_LSLPHY')&
 & CALL ABOR1('EC_PHYS_LSLPHY: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------


CALL GPGETTEND(LDLFSTEP,KST,KEND,PGP(1,MVTEND),NFLEVG,NVTEND &
 &,ZPBUP9,ZPBVP9,ZPBTP9,ZPBQP9,ZPBLP9,ZPBIP9,ZPBAP9,ZPBO3P9)

IF(PDTPHY /= TDT) THEN
  TSPHY = MAX(PDTPHY,_ONE_)
ENDIF

CALL GPADDSLPHY(KST,KEND,TSPHY &
 &,ZPBUP9,ZPBVP9,ZPBTP9,ZPBQP9,ZPBLP9,ZPBIP9,ZPBAP9,ZPBO3P9 &
 &,PULP9(1,1),PVLP9(1,1),PTLP9(1,1),PQLP9(1,1)&
 &,PO3LP9(1,1),PLLP9(1,1),PILP9(1,1),PALP9(1,1))

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EC_PHYS_LSLPHY
