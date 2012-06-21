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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NACTIM   ,NOBTOTM  ,JPXVAR
USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG  ,MYRECVG
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGCOST
USE YOMGLOBS , ONLY : NOBTOTP  ,NTSLTOBP ,NSTAGLOBS
USE YOMECTAB , ONLY : NTSLTOB  ,NTSLTOBOFF
USE MPL_MODULE
USE YOMCOSJO , ONLY : JOT      ,NJOTTSZ
USE YOMCMA   , ONLY : NMXOTP

IMPLICIT NONE

REAL_B,INTENT(IN)  :: PFJOS (:)
REAL_B,INTENT(OUT) :: PFJOSG(:)

! === END OF INTERFACE BLOCK ===
REAL_B :: ZCOMSEND(SIZE(PFJOS)+NJOTTSZ)
REAL_B :: ZCOMRECV(NOBTOTM+NJOTTSZ)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISZRECV, ISZSEND, IERR, ILREC, INOBS, IOFF,&
             &IOFFG, IRECV, ISEND, ITAG, &
             &ITAGR, ISZFJOS
INTEGER_M :: JROC, JTSLOT, JOTP, JCTP

!     ------------------------------------------------------------------

ISZSEND = SIZE(ZCOMSEND)
ISZRECV = SIZE(ZCOMRECV)
ISZFJOS = SIZE(PFJOS)

!     1.    Store this PE's cost function contributions in global array
!           -----------------------------------------------------------

DO JTSLOT=1,NACTIM
  IOFF  = NTSLTOBOFF(JTSLOT)
  INOBS = NTSLTOB(JTSLOT)
  IOFFG = NSTAGLOBS(MYPROC,JTSLOT)
  PFJOSG(IOFFG+1:IOFFG+INOBS) = PFJOS(IOFF+1:IOFF+INOBS)
ENDDO

!     2.    Send local arrays to all other PEs
!           ----------------------------------

IF (NPROC > 1) THEN
  ITAG = MTAGCOST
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

  DO JROC=1,NPROC-1

    ISEND = MYSENDG(JROC)
    CALL MPL_SEND(ZCOMSEND(1:ISZSEND),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
     &   CDSTRING='GATHERCOSTO:')

    IRECV = MYRECVG(JROC)
    CALL MPL_RECV(ZCOMRECV(1:ISZRECV),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
     & KOUNT=ILREC,CDSTRING='GATHERCOSTO:')

    IF (ILREC /= NOBTOTP(IRECV) + NJOTTSZ)&
     &CALL ABOR1('GATHERCOSTO : RECEIVED MESSAGE HAS WRONG LENGTH')

    IOFF = 0
    DO JTSLOT=1,NACTIM
      IOFFG = NSTAGLOBS(IRECV,JTSLOT)
      INOBS = NTSLTOBP(IRECV,JTSLOT)
      PFJOSG(IOFFG+1:IOFFG+INOBS) = ZCOMRECV(IOFF+1:IOFF+INOBS)
      IOFF = IOFF+INOBS
    ENDDO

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
    
  ENDDO
ENDIF


RETURN
END SUBROUTINE GATHERCOSTO
