SUBROUTINE COBSLAG(KASLB1,LDMVO5,PB1)

!**** *COBSLAG* - Observation horizontal interpolation lagged part .

!     Purpose.
!     -------
!           Observation horizontal interpolation lagged part .

!     Interface.
!     ---------
!        *CALL* *COBSLAG(...)*

!        Explicit arguments.
!        ------------------
!        KASLB1    : First dimension of PB1
!        LDMVO5    : transmitted to OBSHOR
!        PB1       : fields buffer for interpolation at observation points

!     Externals.
!     ---------

!     Author.
!     ------
!        Drasko Vasiljevic and Mats Hamrud  *ECMWF*

!     Modifications.
!     -------------
!     92-03-21 : D.Vasiljevic and M.Hamrud  Original
!     92-06-25 : D.Dent Remove event logic
!     95-12-07 : F.Bouttier Introduce LDMVO5 in interfaces, remove CDCONF
!     97-11-17 : E.Andersson Introduce CIW
!     99-09-01 : P.Viterbo   Surface tiles
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     30-Jun-2008 J. Masek     Removed array IBUFP1 in call to OBSHOR.
!     K. Yessad (Jan 2010): revised code (first draft)
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSC2   , ONLY : NFLDOBB1
USE YOMECTAB , ONLY : NTSLTOB  ,NTSLOTNO ,NTSLOTNOS,NTSLOTNOE  
USE YOMGLOBS , ONLY : MAPSENDOBS

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
LOGICAL           ,INTENT(IN)    :: LDMVO5 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(KASLB1,NFLDOBB1) 

!    -------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IPROMB, IPROMBMP, JTSLOT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "obshor.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSLAG',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

!*       1.   LAGGED PART OF INTERPOLATION AT OBS. POINTS
!             -------------------------------------------

!*       1.0  LOOP OVER TIMESLOTS TO BE COMPARED

DO JTSLOT = NTSLOTNOS,NTSLOTNOE
  NTSLOTNO  = JTSLOT

  !*     1.1  FIND OUT STARTING/ENDING OBS. NUMBER

  IPROMB   = MAPSENDOBS(NTSLOTNO)
  IPROMBMP = NTSLTOB(NTSLOTNO)

  !*     1.2  INTERPOLATION AT OBS. POINTS

  !     Note: OR,CO,AL,EM,LS,VG,PRW,PRS,ARG,SAB,HV,Z0H are constants,
  !           thus neither included in TL nor AD code.
  CALL OBSHOR(KASLB1,LDMVO5,IPROMB,IPROMBMP,PB1)
ENDDO

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSLAG',1,ZHOOK_HANDLE)
END SUBROUTINE COBSLAG
