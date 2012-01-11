SUBROUTINE COBSLAGAD(YDSL,PB1,YDG,YDGOM,YDECVAR)

!**** *COBSLAGAD* - Observation horizontal interpolation lagged part (AD code).

!     Purpose.
!     --------
!           Observation horizontal interpolation lagged part .

!     Interface.
!     ----------
!        *CALL* *COBSLAGAD(...)*

!        Explicit arguments :
!        --------------------
!        YDSL      : SL_STRUCT definition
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
!      Drasko Vasiljevic and Mats Hamrud  *ECMWF*
!      Original  : 92-03-21

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jan 2010): revised code (first draft)
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      J.Hague:    21-Mar-2011: YDGOM Derived type added
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSC2   , ONLY : NFLDOBB1_TLAD
USE YOMECTAB , ONLY : TECVAR, NTSLTOB
USE YOMGLOBS , ONLY : TGLOBS
USE EINT_MOD , ONLY : SL_STRUCT
USE GOMS_MIX , ONLY : TYPE_GOMALL

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,NFLDOBB1_TLAD) 
TYPE(TGLOBS)      ,INTENT(INOUT) :: YDG
TYPE(TYPE_GOMALL) ,INTENT(INOUT) :: YDGOM
TYPE(TECVAR)      ,INTENT(INOUT) :: YDECVAR

!    -------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IPROMB, IPROMBMP, JTSLOT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "obshorad.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSLAGAD',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

!*       1.   LAGGED PART OF INTERPOLATION AT OBS. POINTS
!             -------------------------------------------

!*       1.0  LOOP OVER TIMESLOTS TO BE COMPARED

DO JTSLOT = YDECVAR%NTSLOTNOS,YDECVAR%NTSLOTNOE,-1
  YDECVAR%NTSLOTNO  = JTSLOT

  !*     1.1  FIND OUT STARTING/ENDING OBS. NUMBER

  IPROMB   = YDG%MAPRECVOBSAD(YDECVAR%NTSLOTNO)
  IPROMBMP = NTSLTOB(YDECVAR%NTSLOTNO)

  !*     1.2  INTERPOLATION AT OBS. POINTS

  !     Note: OR,CO,AL,EM,LS,VG,PRW,PRS,ARG,SAB,HV,Z0H are constants,
  !           thus neither included in TL nor AD code.
  CALL OBSHORAD(YDSL,IPROMB,IPROMBMP,PB1,YDG,YDGOM,YDECVAR)
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COBSLAGAD',1,ZHOOK_HANDLE)
END SUBROUTINE COBSLAGAD
