SUBROUTINE GATHERCOSTO(PFJOS,PFJOSG)

!**** *GATHERCOSTO*  - Gather Jo function contributions

!     Purpose.
!     --------
!           Build up global reproducible and diagnostic Jo cost function arrays

!**   Interface.
!     ----------
!        *CALL* *GATHERCOSTO(..)

!        Explicit arguments :
!        --------------------
!        PFJOS   : Local reproducible Jo cost function (FJOS)
!        PFJOSG  : Global reproducible Jo cost function (FJOS)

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
!        Mats Hamrud ECMWF

!     Modifications.
!     --------------
!        Original  : 96-04-04
!     D. Dent      : 00-09-01 MPE to MPL conversion
!     E. Andersson : 00-11-14 Changes to Jo-table
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO  , ONLY : NACTIM   ,NOBTOTG  ,JPXVAR   
USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : MYPROC
USE YOMGLOBS , ONLY : NOBTOTP  ,NTSLTOBP ,NSTAGLOBS
USE YOMECTAB , ONLY : NTSLTOB  ,NTSLTOBOFF
USE MPL_MODULE
USE YOMCOSJO , ONLY : JOT      ,NJOTTSZ
USE YOMCMA   , ONLY : NMXOTP
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PFJOS(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFJOSG(:) 
! === END OF INTERFACE BLOCK ===
REAL(KIND=JPRB) :: ZCOMSEND(SIZE(PFJOS)+NJOTTSZ)
REAL(KIND=JPRB) :: ZCOMRECV(NOBTOTG+NPROC*NJOTTSZ)

INTEGER(KIND=JPIM) :: ISZRECV, ISZSEND, INOBS, IOFF,&
 & IOFFG,  ISZFJOS  
INTEGER(KIND=JPIM) :: JROC, JTSLOT, JOTP, JCTP
INTEGER(KIND=JPIM) :: IRECVCOUNTS(NPROC)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GATHERCOSTO',0,ZHOOK_HANDLE)
ISZSEND = SIZE(ZCOMSEND)
ISZRECV = SIZE(ZCOMRECV)
ISZFJOS = SIZE(PFJOS)

!     1.    Store this PE's cost function contributions in global array
!           -----------------------------------------------------------

IF(NPROC == 1) THEN
  DO JTSLOT=1,NACTIM
    IOFF  = NTSLTOBOFF(JTSLOT)
    INOBS = NTSLTOB(JTSLOT)
    IOFFG = NSTAGLOBS(MYPROC,JTSLOT)
    PFJOSG(IOFFG+1:IOFFG+INOBS) = PFJOS(IOFF+1:IOFF+INOBS)
  ENDDO

!     2.    Make global view
!           ----------------

ELSE
  ZCOMSEND(1:ISZFJOS) = PFJOS(:)
  
  IOFF=ISZFJOS
  DO JOTP=1,NMXOTP
    DO JCTP=1,JOT(JOTP)%size
      ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%jost(JCTP)%cost(:)
      IOFF=IOFF+JPXVAR
      ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%jost(JCTP)%count(:)
      IOFF=IOFF+JPXVAR
      ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%jost(JCTP)%obserr(:)
      IOFF=IOFF+JPXVAR
      ZCOMSEND(IOFF+1:IOFF+JPXVAR)=JOT(JOTP)%jost(JCTP)%bgerr(:)
      IOFF=IOFF+JPXVAR
    ENDDO
  ENDDO
  IF(IOFF /= ISZSEND) CALL ABOR1('GATHERCOSTO: ISZSEND /= IOFF')

  DO JROC=1,NPROC
    IRECVCOUNTS(JROC)=NOBTOTP(JROC) + NJOTTSZ
  ENDDO

  IF (.NOT.LSYNCSTATS) CALL GSTATS(610,0)
  CALL MPL_ALLGATHERV(ZCOMSEND,ZCOMRECV,IRECVCOUNTS,&
   & CDSTRING='GATHERCOSTO:')  
  IF (.NOT.LSYNCSTATS) CALL GSTATS(610,1)
  
  IOFF=0
  DO JROC=1,NPROC
 
    DO JTSLOT=1,NACTIM
      IOFFG = NSTAGLOBS(JROC,JTSLOT)
      INOBS = NTSLTOBP(JROC,JTSLOT)
      PFJOSG(IOFFG+1:IOFFG+INOBS) = ZCOMRECV(IOFF+1:IOFF+INOBS)
      IOFF = IOFF+INOBS
    ENDDO

    IF(JROC /= MYPROC ) THEN
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1826,0)
      DO JOTP=1,NMXOTP
        DO JCTP=1,JOT(JOTP)%size
          JOT(JOTP)%jost(JCTP)%cost(:)  = &
           & JOT(JOTP)%jost(JCTP)%cost(:) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)  
          IOFF=IOFF+JPXVAR
          JOT(JOTP)%jost(JCTP)%count(:) = &
           & JOT(JOTP)%jost(JCTP)%count(:) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)  
          IOFF=IOFF+JPXVAR
          JOT(JOTP)%jost(JCTP)%obserr(:) = &
           & JOT(JOTP)%jost(JCTP)%obserr(:) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)  
          IOFF=IOFF+JPXVAR
          JOT(JOTP)%jost(JCTP)%bgerr(:) = &
           & JOT(JOTP)%jost(JCTP)%bgerr(:) + ZCOMRECV(IOFF+1:IOFF+JPXVAR)  
          IOFF=IOFF+JPXVAR
        ENDDO
      ENDDO
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1826,1)
    ELSE
      IOFF=IOFF+NJOTTSZ
    ENDIF
    
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('GATHERCOSTO',1,ZHOOK_HANDLE)
END SUBROUTINE GATHERCOSTO
