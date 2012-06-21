SUBROUTINE GATHERCOST1(KDIM,PJBCOST,PJCCOST,PFJBCOSTG,PFJCCOSTG)

!**** *GATHERCOST1*  - Gather partitioned spectral cost function contributions

!     Purpose.
!     --------
!           Build up global spectral cost function arrays.
!           This is done in a reproducible manner.

!**   Interface.
!     ----------
!        *CALL* *GATHERCOST1(KDIM,PJBCOST,PJCCOST,PFJBCOSTG,PFJCCOSTG)

!        Explicit arguments :
!        --------------------
!        KDIM  ( NF3D+NFD2D or NF3D+NFD2D+NFC2D ) : Dimension
!        PJBCOST(KDIM,NUMP)      : Local contribution to JB
!        PJCCOST(KDIM,NUMP)      : Local contribution to JC
!        PFJBCOSTG(KDIM,0:NVARMAX) : Global version of JB
!        PFJCCOSTG(KDIM,0:NVARMAX) : Global version of JC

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
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-04-04
!        L. Isaksen : 96-07-07 Fix and cleaning
!        C. Fischer : 99-06-21 nvarmax for global cost function (aladin)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NVARMAX  ,NUMP
USE YOMCT0   , ONLY : NPRTRW
USE YOMLAP   , ONLY : MYMS
USE YOMMP    , ONLY : NPRCIDS  ,NCOSTLAG ,NUMPP    ,NPTRMS   ,&
            &NALLMS ,MYSETV,MYSETW
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGCOST


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM


REAL_B,INTENT(IN)  :: PJBCOST(:,:)
REAL_B,INTENT(IN)  :: PJCCOST(:,:)
REAL_B,INTENT(OUT) :: PFJBCOSTG(KDIM,0:NVARMAX)
REAL_B,INTENT(OUT) :: PFJCCOSTG(KDIM,0:NVARMAX)

! === END OF INTERFACE BLOCK ===
REAL_B :: ZCOMSEND(2,KDIM,NUMP)
REAL_B :: ZCOMRECV(2,KDIM,NVARMAX+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFRECV, IBUFSEND, IERR, ILREC, IM, IRECV,&
             &IRECVID, IRECVNUMP, IRECVSETA, ISENDSETA,ISEND, ITAG, &
             &ITAGR, JMLOC, JROC
!     INTEGER FUNCTIONS
INTEGER_M :: MYSENDSET,MYRECVSET

!     ------------------------------------------------------------------

IBUFSEND=SIZE(ZCOMSEND)
IBUFRECV=SIZE(ZCOMRECV)

!     1.    Store this PE's cost function contributions in global array
!           -----------------------------------------------------------

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  PFJBCOSTG(:,IM)=PJBCOST(:,JMLOC)
  PFJCCOSTG(:,IM)=PJCCOST(:,JMLOC)
ENDDO

!     2.    Send local spectral arrays to all other PEs
!           -------------------------------------------

ITAG=MTAGCOST
ZCOMSEND(1,:,:)=PJBCOST(:,:)
ZCOMSEND(2,:,:)=PJCCOST(:,:)
DO JROC=1,NPRTRW-1+NCOSTLAG

  IF (JROC < NPRTRW) THEN
    ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
    CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
    CALL MPE_SEND(ZCOMSEND,IBUFSEND,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' GATHERCOST1 : ERROR IN MPE_SEND')
  ENDIF

  IF (JROC > NCOSTLAG) THEN
    IRECVSETA=MYRECVSET(NPRTRW,MYSETW,JROC)
    CALL SET2PE(IRECV,0,0,IRECVSETA,MYSETV)
    IRECVNUMP=NUMPP(IRECVSETA)
    CALL MPE_RECV(ZCOMRECV,IBUFRECV,MREALT,NPRCIDS(IRECV),&
     &ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
    IF (IERR < 0) CALL ABOR1(' GATHERCOST1 : ERROR IN MPE_RECV')

    IF (ILREC /= KDIM*IRECVNUMP*2)&
     &CALL ABOR1('GATHERCOST1: RECEIVED MESSAGE HAS WRONG LENGTH')

!     3.    Store received contribution in the global arrays
!           ------------------------------------------------

    DO JMLOC=1,IRECVNUMP
      IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
      PFJBCOSTG(:,IM)=ZCOMRECV(1,:,JMLOC)
      PFJCCOSTG(:,IM)=ZCOMRECV(2,:,JMLOC)
    ENDDO

  ENDIF
ENDDO

RETURN
END SUBROUTINE GATHERCOST1
