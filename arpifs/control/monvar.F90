SUBROUTINE MONVAR(KREFTS,KANATS,KGRATS)

!**** *MONVAR* - Management of the 3-D/4-D VAR  events

!     Purpose.
!     --------
!     Set up the 3-D/4-D VAR events control arrays

!**   Interface.
!     ----------
!        *CALL* *MONVAR(...)

!        Explicit arguments :
!        --------------------
!        KREFTS : ARRAY CONTAINING SIMULATED OBS. EVENTS STEPS
!        KANATS : ARRAY CONTAINING ANALYSIS WRITE-OUT EVENTS
!        KGRATS : ARRAY CONTAINING GRADIENT WRITE-OUT EVENTS

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation (mon oeil !!)

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation ARPEGE  (mon oeil !!)

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*
!        somewhat based on MONIO written by P.Courtier.
!     Modifications.
!     --------------
!        Original : 91-09-05
!        Modified by Erik Andersson: 91-11-01 AN/GR events added
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NSTART   ,NSTOP
USE YOMVAR   , ONLY : NREFTS   ,NANATS   ,NGRATS   ,&
            &NSIMU    ,NDIAG    ,NFRREF   ,NFRANA   ,&
            &NFRGRA   ,NSIM4DL


IMPLICIT NONE

INTEGER_M :: KREFTS(0:NSTOP/NFRREF)
INTEGER_M :: KANATS(0:NSIM4DL/NFRANA),KGRATS(0:NSIM4DL/NFRGRA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISS, JS


!      -----------------------------------------------------------

!*       1.    Prepare occurences of simulated obs. events.
!              --------------------------------------------

DO JS=NSTART,NSTOP/NFRREF
  KREFTS(JS)=0
ENDDO

!*    1.5   SIMULATED OBS. EVENTS

IF(NREFTS(0) >= 1)THEN
  DO JS=1,NREFTS(0)
    ISS=NREFTS(JS)*NFRREF
    IF(ISS >= NSTART.AND.ISS <= NSTOP)THEN
      KREFTS(NREFTS(JS))=1
    ENDIF
  ENDDO
ELSE
  DO JS=NSTART,NSTOP
    IF(MOD(JS,NFRREF) == 0)THEN
      KREFTS(JS/NFRREF)=1
    ENDIF
  ENDDO
ENDIF


!      -----------------------------------------------------------------

!*       3.    Prepare occurences of ANALYSIS write-outs
!              -----------------------------------------

DO JS=0,NSIM4DL/NFRANA
  KANATS(JS)=0
ENDDO

!*    3.5   ANALYSIS WRITE OUT EVENTS

IF (NANATS(0) >= 1)THEN
  DO JS=1,NANATS(0)
    ISS=NANATS(JS)*NFRANA
    IF (ISS <= NSIMU) KANATS(NANATS(JS))=NDIAG
  ENDDO
ELSE
  DO JS=0,NSIMU
    IF (MOD(JS,NFRANA) == 0) KANATS(JS/NFRANA)=NDIAG
  ENDDO
ENDIF

!      -----------------------------------------------------------------

!*       4.    Prepare occurences of GRADIENT write-outs
!              -----------------------------------------

DO JS=0,NSIM4DL/NFRGRA
  KGRATS(JS)=0
ENDDO

!*    3.5   GRADIENT WRITE OUT EVENTS

IF (NGRATS(0) >= 1)THEN
  DO JS=1,NGRATS(0)
    ISS=NGRATS(JS)*NFRGRA
    IF (ISS <= NSIMU) KGRATS(NGRATS(JS))=NDIAG
  ENDDO
ELSE
  DO JS=0,NSIMU
    IF (MOD(JS,NFRGRA) == 0) KGRATS(JS/NFRGRA)=NDIAG
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE MONVAR



