SUBROUTINE GATHERJCDFI(PJCCOST,PFJCCOSTG)

!**** *GATHERJCDFI*  - Gather partitioned spectral cost function contributions

!     Purpose.
!     --------
!           Build up global spectral cost function arrays.
!           This is done in a reproducible manner.

!**   Interface.
!     ----------
!        *CALL* *GATHERJCDFI(PJCCOST,PFJCCOSTG)

!        Explicit arguments :
!        --------------------
!        PJCCOST(NUMP)           : Local contribution to JC
!        PFJCCOSTG(0:NVARMAX)      : Global version of JC

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------

!     Modifications.
!     --------------
!        Original   : 99-01-12
!        J.N Thepaut: 99-06-24 : accomodate for cy20
!        C. Fischer : 99-08-05 : substitute nsmax by nvarmax for aladin/DM
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NVARMAX    ,NUMP
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPRTRW
USE YOMLAP   , ONLY : MYMS
USE YOMMP    , ONLY : NPRCIDS  ,NCOSTLAG ,NUMPP    ,NPTRMS   ,&
            &NALLMS,MYSETV,MYSETW
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGCOST


IMPLICIT NONE

REAL_B,INTENT(IN)  :: PJCCOST(:)
REAL_B,INTENT(OUT) :: PFJCCOSTG(0:NVARMAX)

! === END OF INTERFACE BLOCK ===
REAL_B :: ZCOMSEND(NUMP)
REAL_B :: ZCOMRECV(NVARMAX+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFRECV, IBUFSEND, IERR, ILREC, IM, IRECV,&
             &IRECVID, IRECVNUMP, IRECVSETA, ISEND, ITAG, &
             &ITAGR, J, JMLOC, JROC,ISENDSETA
!     INTEGER FUNCTIONS
INTEGER_M :: MYSENDSET,MYRECVSET

!     ------------------------------------------------------------------

IBUFSEND=SIZE(ZCOMSEND)
IBUFRECV=SIZE(ZCOMRECV)
!WRITE(NULOUT,*)'GATHERJCDFI- Collecting pieces of the Jc-DFI'

!     1.    Store this PE's cost function contributions in global array
!           -----------------------------------------------------------

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  PFJCCOSTG(IM)=PJCCOST(JMLOC)
ENDDO

!WRITE(NULOUT,*)'Jc-DFI Global:', (PFJCCOSTG(J),J=0,NVARMAX)

!     2.    Send local spectral arrays to all other PEs
!           -------------------------------------------

ITAG=MTAGCOST
ZCOMSEND(:)=PJCCOST(:)
DO JROC=1,NPRTRW-1+NCOSTLAG

  IF (JROC < NPRTRW) THEN
    ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
    CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)

    CALL MPE_SEND(ZCOMSEND,IBUFSEND,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
    IF (IERR < 0)CALL ABOR1(' GATHERCOSTJCDFI : error in MPE_SEND')
  ENDIF

  IF (JROC > NCOSTLAG) THEN
    IRECVSETA=MYRECVSET(NPRTRW,MYSETW,JROC)
    CALL SET2PE(IRECV,0,0,IRECVSETA,MYSETV)

    IRECVNUMP=NUMPP(IRECVSETA)
    CALL MPE_RECV(ZCOMRECV,IBUFRECV,MREALT,NPRCIDS(IRECV),&
     &ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
    IF (IERR < 0)CALL ABOR1(' GATHERCOSTJCDFI : error in MPE_RECV')

    IF (ILREC /= IRECVNUMP) THEN
      CALL ABOR1('GATHERJCDFI : received message has wrong length')
    ENDIF

!           ------------------------------------------------

    DO JMLOC=1,IRECVNUMP
      IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
      PFJCCOSTG(IM)=ZCOMRECV(JMLOC)
    ENDDO

  ENDIF
ENDDO

RETURN
END SUBROUTINE GATHERJCDFI
