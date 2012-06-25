SUBROUTINE COBSLAGTL(YDSL,LDMVO5,PB1,YDG,YDGOM,YDECVAR)

!**** *COBSLAGTL* - Observation horizontal interpolation lagged part .

!     Purpose.
!     -------
!           Observation horizontal interpolation lagged part .

!     Interface.
!     ---------
!        *CALL* *COBSLAGTL(...)*

!        Explicit arguments.
!        ------------------
!        YDSL      : SL_STRUCT definition
!        LDMVO5    : transmitted to OBSHOR
!        PB1       : fields buffer for interpolation at observation points

!     Externals.
!     ---------

!     Author.
!     ------
!        Deborah Salmond after Drasko Vasiljevic and Mats Hamrud's COBSLAG

!     Modifications.
!     -------------
!    G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!    J.Hague     21-Mar-2011: YDGOM Derived type added
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSC2   , ONLY : NFLDOBB1
USE YOMECTAB , ONLY : TECVAR, NTSLTOB 
USE YOMGLOBS , ONLY : TGLOBS
USE EINT_MOD , ONLY : SL_STRUCT
USE GOMS_MIX , ONLY : TYPE_GOMALL

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
LOGICAL           ,INTENT(IN)    :: LDMVO5 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,NFLDOBB1) 
TYPE(TGLOBS)      ,INTENT(INOUT) :: YDG
TYPE(TYPE_GOMALL) ,INTENT(INOUT) :: YDGOM
TYPE(TECVAR)      ,INTENT(INOUT) :: YDECVAR

!    -------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IPROMB, IPROMBMP, JTSLOT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "obshortl.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSLAGTL',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

!*       1.   LAGGED PART OF INTERPOLATION AT OBS. POINTS
!             -------------------------------------------

!*       1.0  LOOP OVER TIMESLOTS TO BE COMPARED

DO JTSLOT = YDECVAR%NTSLOTNOS,YDECVAR%NTSLOTNOE
  YDECVAR%NTSLOTNO  = JTSLOT

  !*     1.1  FIND OUT STARTING/ENDING OBS. NUMBER

  IPROMB   = YDG%MAPSENDOBS(YDECVAR%NTSLOTNO)
  IPROMBMP = NTSLTOB(YDECVAR%NTSLOTNO)

  !*     1.2  INTERPOLATION AT OBS. POINTS

  !     Note: OR,CO,AL,EM,LS,VG,PRW,PRS,ARG,SAB,HV,Z0H are constants,
  !           thus neither included in TL nor AD code.
  CALL OBSHORTL(YDSL,LDMVO5,IPROMB,IPROMBMP,PB1,YDG,YDGOM,YDECVAR)
ENDDO

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSLAGTL',1,ZHOOK_HANDLE)
END SUBROUTINE COBSLAGTL
