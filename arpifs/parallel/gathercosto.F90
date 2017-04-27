SUBROUTINE GATHERCOSTO

!**** *GATHERCOSTO*  - Gather Jo function contributions

!     Purpose.
!     --------
!           Build up global diagnostic Jo cost function arrays

!**   Interface.
!     ----------
!        *CALL* *GATHERCOSTO(..)

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud ECMWF
!      Original  : 96-04-04

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Y.Tremolet    29-May-2008 Print Jo table by bins
!      A. Geer          22-Nov-2010 Event summary table 
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARDIMO  , ONLY : JPXVAR   
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMANCS  , ONLY : RMDI
USE YOMCT0   , ONLY : LSCREEN
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMCOSJO , ONLY : JOT, NJOTTSZ, NPRTBINS, JPST
USE YOMCMA   , ONLY : NMXOTP
USE YOMNMEV  , ONLY : NODEV1
USE MPL_MODULE

IMPLICIT NONE

REAL(KIND=JPRB) :: ZCOMSEND(NJOTTSZ)
REAL(KIND=JPRB),ALLOCATABLE :: ZCOMRECV(:)

INTEGER(KIND=JPIM) :: ISZSEND,  IOFF
INTEGER(KIND=JPIM) :: JROC, JOTP, JCTP, JBIN
INTEGER(KIND=JPIM) :: IRECVCOUNTS(NPROC)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GATHERCOSTO',0,ZHOOK_HANDLE)
ISZSEND = SIZE(ZCOMSEND)

!     1.    Store this PE's cost function contributions in global array
!           -----------------------------------------------------------

IF(NPROC == 1) THEN

!     2.    Make global view
!           ----------------

ELSE
  IF(MYPROC == 1) THEN
    ALLOCATE(ZCOMRECV(NPROC*NJOTTSZ))
  ELSE
    ALLOCATE(ZCOMRECV(1))
  ENDIF
    
  IOFF=0
  DO JOTP=1,NMXOTP
    DO JCTP=1,JOT(JOTP)%SIZE
      DO JBIN=1,NPRTBINS
        ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%JOST(JCTP)%COST(:,JBIN)
        IOFF=IOFF+JPXVAR
        ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%JOST(JCTP)%COUNT(:,JBIN)
        IOFF=IOFF+JPXVAR
        ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%JOST(JCTP)%COUNTALL(:,JBIN)
        IOFF=IOFF+JPXVAR
        ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%JOST(JCTP)%OBIMPACT(:,JBIN)
        IOFF=IOFF+JPXVAR
      ENDDO
      IF (LSCREEN) THEN
        DO JBIN=1,JPST
          ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%JOST(JCTP)%STATUS(:,JBIN)
          IOFF=IOFF+JPXVAR
        ENDDO
        DO JBIN=1,NODEV1
          ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%JOST(JCTP)%EVENT1(:,JBIN)
          IOFF=IOFF+JPXVAR
        ENDDO
      ENDIF
      ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%JOST(JCTP)%OBSERR(:)
      IOFF=IOFF+JPXVAR
      ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%JOST(JCTP)%BGERR(:)
      IOFF=IOFF+JPXVAR
    ENDDO
  ENDDO
  IF(IOFF /= ISZSEND) CALL ABOR1('GATHERCOSTO: ISZSEND /= IOFF')

  DO JROC=1,NPROC
    IRECVCOUNTS(JROC)=NJOTTSZ
  ENDDO
  
  CALL GSTATS_BARRIER(712)
  CALL GSTATS(610,0)
  CALL MPL_GATHERV(PSENDBUF=ZCOMSEND,PRECVBUF=ZCOMRECV,&
   & KRECVCOUNTS=IRECVCOUNTS,KROOT=1,CDSTRING='GATHERCOSTO:')  
  CALL GSTATS(610,1)
  CALL GSTATS_BARRIER2(712)
  
  IF(MYPROC == 1) THEN
    IOFF=0
    DO JROC=1,NPROC
      IF(JROC /= MYPROC ) THEN
        CALL GSTATS(1826,0)
        DO JOTP=1,NMXOTP
          DO JCTP=1,JOT(JOTP)%SIZE
            DO JBIN=1,NPRTBINS
              JOT(JOTP)%JOST(JCTP)%COST(:,JBIN)  = &
               & JOT(JOTP)%JOST(JCTP)%COST(:,JBIN) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)
              IOFF=IOFF+JPXVAR
              JOT(JOTP)%JOST(JCTP)%COUNT(:,JBIN) = &
               & JOT(JOTP)%JOST(JCTP)%COUNT(:,JBIN) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)
              IOFF=IOFF+JPXVAR
              JOT(JOTP)%JOST(JCTP)%COUNTALL(:,JBIN) = &
               & JOT(JOTP)%JOST(JCTP)%COUNTALL(:,JBIN) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)
              IOFF=IOFF+JPXVAR
              JOT(JOTP)%JOST(JCTP)%OBIMPACT(:,JBIN) = &
               & JOT(JOTP)%JOST(JCTP)%OBIMPACT(:,JBIN) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)  
              IOFF=IOFF+JPXVAR
            ENDDO
            IF (LSCREEN) THEN
              DO JBIN=1,JPST
                JOT(JOTP)%JOST(JCTP)%STATUS(:,JBIN) = &
                 & JOT(JOTP)%JOST(JCTP)%STATUS(:,JBIN) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)
                IOFF=IOFF+JPXVAR
              ENDDO
              DO JBIN=1,NODEV1
                JOT(JOTP)%JOST(JCTP)%EVENT1(:,JBIN) = &
                 & JOT(JOTP)%JOST(JCTP)%EVENT1(:,JBIN) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)
                IOFF=IOFF+JPXVAR
              ENDDO
            ENDIF
            JOT(JOTP)%JOST(JCTP)%OBSERR(:) = &
             & JOT(JOTP)%JOST(JCTP)%OBSERR(:) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)
            IOFF=IOFF+JPXVAR
            WHERE(ZCOMRECV(IOFF+1:IOFF+JPXVAR) == RMDI)
               JOT(JOTP)%JOST(JCTP)%BGERR(:) = RMDI
            ELSEWHERE
               JOT(JOTP)%JOST(JCTP)%BGERR(:) = &
             &   JOT(JOTP)%JOST(JCTP)%BGERR(:) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)
            ENDWHERE
            IOFF=IOFF+JPXVAR
          ENDDO
        ENDDO
        CALL GSTATS(1826,1)
      ELSE
        IOFF=IOFF+NJOTTSZ
      ENDIF
    
    ENDDO
  ENDIF
  DEALLOCATE(ZCOMRECV)
ENDIF

IF (LHOOK) CALL DR_HOOK('GATHERCOSTO',1,ZHOOK_HANDLE)
END SUBROUTINE GATHERCOSTO
