SUBROUTINE COBSLAGAD(KASLB1,PB1)

!**** *COBSLAGAD* - Observation horizontal interpolation lagged part .

!     Purpose.
!     --------
!           Observation horizontal interpolation lagged part .

!     Interface.
!     ----------
!        *CALL* *COBSLAGAD(...)*

!        Explicit arguments :
!        --------------------
!        PB1       : fields buffer for interpolation at observation points

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF documentation

!     Author.
!     -------
!        Drasko Vasiljevic and Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original  : 92-03-21
!     F.Bouttier   95-12-07 : Introduce LDMVO5 in interfaces, remove CDCONF
!     L. Isaksen   96-02-20 : NFLEV --> NFLEVG
!     F.Taillefer  97-05-27 : Add DL and DM arrays
!     E. Andersson 97-11-17 : Introduce CIW and O3
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG,NDGSA,NDGEN
USE YOMDIMO  , ONLY : NOBTOT
USE YOMCT0   , ONLY : LCANARI  ,LELAM
USE YOMSC2   , ONLY : NFLDOBB1
USE YOMECTAB , ONLY : NTSLTOB  ,NTSLOTNO  ,NTSLOTNOS  ,NTSLOTNOE
USE YOMGLOBS , ONLY : MAPRECVOBSAD
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KASLB1



REAL_B,INTENT(INOUT) :: PB1  (KASLB1,NFLDOBB1)

INTEGER_M :: IBUFP1(NDGSA:NDGEN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICURPO, IEND, IENOSQN, IPCT, IPROMB, IPROMBMP,&
             &ISTART, ISTOSQN, ITS, IUSE, JGL, JOBS, JTSLOT

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNEWB

!     LOCAL REAL SCALARS
REAL_B :: ZGL1, ZGL2, ZLAT


!    -------------------------------------------------------------------
!*       1.    Interface to global arrays.
!              ---------------------------


!    -------------------------------------------------------------------
!*       2.   LAGGED PART OF INTERPOLATION AT OBS. POINTS
!             -------------------------------------------


!*       2.0  LOOP OVER TIMESLOTS TO BE COMPARED

DO JTSLOT = NTSLOTNOS,NTSLOTNOE,-1
  NTSLOTNO  = JTSLOT

!*       2.1  INTERPOLATION AT OBS. POINTS

  ITS = NTSLOTNO
  IPROMB   = MAPRECVOBSAD(ITS)
  IPROMBMP = NTSLTOB(ITS)
  ISTOSQN  = 1
  IENOSQN  = MAPRECVOBSAD(ITS)


!       Note: OR,CO,AL,EM,LS,VG,PRW,PRS,ARG,SAB,HV,Z0H are constants,
!             thus neither included in TL nor AD code.
  CALL OBSHORAD(IBUFP1,ISTOSQN,IENOSQN,KASLB1,&
   &IPROMB,IPROMBMP,PB1)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE COBSLAGAD
