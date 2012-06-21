SUBROUTINE GATHERJCVERT(PLOCAL,PGLOBAL,KFIELDS,PSURF,KSURF)

!**** *GATHERJCVERT*  - Gather three arrays partitioned over levels into
!                       global arrays.

!     Purpose.
!     --------
!           Simple help routine needed to keep JC reproducible.

!**   Interface.
!     ----------
!        *CALL* *GATHERJCVERT(KFIELDS,PLOCAL,PGLOBAL,PSURF,KSURF)

!        Explicit arguments :
!        --------------------
!        PLOCAL(KFIELDS,NUMP,NFLEVL)  : Local part of cost function contribution
!        PGLOBAL(KFIELDS,NUMP,NFLEVG) : Global version of cost function contribution
!        KFIELDS                      : Number of 3D fields
!        PSURF(KSURF,NUMP)            : Surface field cost function contribution
!        KSURF                        : Number of surface fields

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
!        Original   : 98-08-08
!        G.Mozdzynski : 99-09-28 Add communication for surface field(s) 
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NUMP
USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : NPRCIDS  ,NPTRLL   ,MYLEVS   ,&
            &NUMLL   ,NPSP   ,MYSETW, MYSETV
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGCOST


IMPLICIT NONE

INTEGER_M,INTENT(IN)  :: KFIELDS,KSURF
REAL_B,INTENT(IN)     :: PLOCAL(NFLEVL,NUMP,KFIELDS)
REAL_B,INTENT(OUT)    :: PGLOBAL(NFLEVG,NUMP,KFIELDS)
REAL_B,INTENT(INOUT)  :: PSURF(KSURF,NUMP)

REAL_B :: ZCOMRECV(NFLEVG*NUMP*KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IFRSTLEV, II, ILASTLEV, ILRECV, IRECV,&
             &IRECVID, IRECVLEN, IRECVLEV, IRECVSET, ISEND, &
             &ISENDLEN, ITAG, ITAGR, JLEV, JLEVRECV, JMLOC, &
             &JROCB, JTYPE,ISENDSET
!     INTEGER FUNCTIONS
INTEGER_M :: MYSENDSET,MYRECVSET

!     ------------------------------------------------------------------

IRECVLEN=SIZE(ZCOMRECV)

!     1.    Plain copy of data if NPRTRV is 1.

IF (NPRTRV == 1) THEN
  PGLOBAL(:,:,:)=PLOCAL(:,:,:)
ELSE

!       2. If NPRTRV>1 communication within B-sets are required.

!       2.1 Store this PE's local part in global output array.

  DO JLEV=1,NFLEVL
    PGLOBAL(MYLEVS(JLEV),:,:)=PLOCAL(JLEV,:,:)
  ENDDO

  ISENDLEN=SIZE(PLOCAL)

!       2.2   Send local arrays to all other PE's in this PE's B-set

  ITAG=MTAGCOST+4

  DO JROCB=1,NPRTRV-1
    ISENDSET = MYSENDSET(NPRTRV,MYSETV,JROCB)
    CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)

    CALL MPE_SEND(PLOCAL,ISENDLEN,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' GATHERJCVERT : ERROR IN MPE_SEND')
  ENDDO

!       2.3 Receive and store data in the proper place in global arrays.

  DO JROCB=1,NPRTRV-1
    IRECVSET = MYRECVSET(NPRTRV,MYSETV,JROCB)
    CALL SET2PE(IRECV,0,0,MYSETW,IRECVSET)

    CALL MPE_RECV(ZCOMRECV,IRECVLEN,MREALT,NPRCIDS(IRECV),&
     &ITAG,0,0,0,ILRECV,IRECVID,ITAGR,IERR)
    IF (IERR < 0) CALL ABOR1(' GATHERJCVERT : ERROR IN MPE_RECV')

    IRECVLEV=NUMLL(IRECVSET)
    IF (ILRECV /= IRECVLEV*NUMP*KFIELDS)&
     &CALL ABOR1(' GATHERJCVERT : RECEIVED MESSAGE WRONG LENGTH')

    IFRSTLEV=NPTRLL(IRECVSET)
    ILASTLEV=NPTRLL(IRECVSET+1)-1

!         The received data is packed in the order: level waves type

    II=0
    DO JTYPE=1,KFIELDS
      DO JMLOC=1,NUMP
        DO JLEVRECV=IFRSTLEV,ILASTLEV
          II=II+1
          PGLOBAL(JLEVRECV,JMLOC,JTYPE)=ZCOMRECV(II)
        ENDDO
      ENDDO
    ENDDO
  ENDDO

!       2.4 Send/Receive surface field contributions

  ISENDLEN=SIZE(PSURF)
  IRECVLEN=SIZE(PSURF)

  IF (NPSP == 1) THEN

    DO JROCB=1,NPRTRV-1
      ISENDSET = MYSENDSET(NPRTRV,MYSETV,JROCB)
      CALL SET2PE(ISEND,0,0,MYSETW,ISENDSET)

      CALL MPE_SEND(PSURF,ISENDLEN,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
      IF (IERR < 0) CALL ABOR1(' GATHERJCVERT : ERROR IN MPE_SEND SURF')
    ENDDO

  ELSE

    CALL SET2PE(IRECV,0,0,MYSETW,NPRTRV)
    CALL MPE_RECV(PSURF,IRECVLEN,MREALT,NPRCIDS(IRECV),&
     &ITAG,0,0,0,ILRECV,IRECVID,ITAGR,IERR)
    IF (IERR < 0) CALL ABOR1(' GATHERJCVERT : ERROR IN MPE_RECV SURF')
    IF (ILRECV /= IRECVLEN)&
     &CALL ABOR1(' GATHERJCVERT : RECEIVED MESSAGE WRONG LENGTH SURF')

  ENDIF

ENDIF

RETURN
END SUBROUTINE GATHERJCVERT
