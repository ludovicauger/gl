SUBROUTINE COBSLAGAD(KASLB1,PB1)

!**** *COBSLAGAD* - Observation horizontal interpolation lagged part (AD code).

!     Purpose.
!     --------
!           Observation horizontal interpolation lagged part .

!     Interface.
!     ----------
!        *CALL* *COBSLAGAD(...)*

!        Explicit arguments :
!        --------------------
!        KASLB1    : First dimension of PB1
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     K. Yessad (Jan 2010): revised code (first draft)
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSC2   , ONLY : NFLDOBB1
USE YOMECTAB , ONLY : NTSLTOB  ,NTSLOTNO ,NTSLOTNOS,NTSLOTNOE
USE YOMGLOBS , ONLY : MAPRECVOBSAD

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(KASLB1,NFLDOBB1) 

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

DO JTSLOT = NTSLOTNOS,NTSLOTNOE,-1
  NTSLOTNO  = JTSLOT

  !*     1.1  FIND OUT STARTING/ENDING OBS. NUMBER

  IPROMB   = MAPRECVOBSAD(NTSLOTNO)
  IPROMBMP = NTSLTOB(NTSLOTNO)

  !*     1.2  INTERPOLATION AT OBS. POINTS

  !     Note: OR,CO,AL,EM,LS,VG,PRW,PRS,ARG,SAB,HV,Z0H are constants,
  !           thus neither included in TL nor AD code.
  CALL OBSHORAD(KASLB1,IPROMB,IPROMBMP,PB1)
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COBSLAGAD',1,ZHOOK_HANDLE)
END SUBROUTINE COBSLAGAD
