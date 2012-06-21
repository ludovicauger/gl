SUBROUTINE ECOMMSPNORM1(KFIELDSL, KFIELDSG, PMLOCAL, PMGLOBAL)

#ifdef DOC
!**** *ECOMMSPNORM1* Communicates spectral norm data for fullpos


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *ECOMMSPNORM1(...)

!        Explicit arguments : KFIELDSL  - number of fields (input)
!        -------------------- KFIELDSG  - number of fields (input)
!                             PMLOCAL   - local m wave data   (input)
!                             PMGLOBAL  - global m wave data  (output)

!        Implicit arguments :
!        --------------------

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
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 97-08-08
!        C.FISCHER 97-12-10: adapt commspnorm1 to aladin communications
!        C.FISCHER 98-12-09: phase with cy20
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NMSMAX   ,NUMP
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NUMPP    ,NPTRMS   ,NALLMS
USE YOMTAG   , ONLY : MTAGSPNO
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELDSG
INTEGER_M :: KFIELDSL



REAL_B :: PMLOCAL(KFIELDSL,NUMP), PMGLOBAL(KFIELDSG,0:NMSMAX)

REAL_B :: ZSENDBUF(KFIELDSL*NUMP), ZRECVBUF(KFIELDSG*(NMSMAX+1))
DATA IADDTAG/0/

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADDTAG, IBUFLENR, IBUFLENS, IERR, ILEV,&
             &IM, IMSGLEN, IOMASTER, IRECVID, IRECVLEV, &
             &IRECVNUMP, IRECVSETA, IRECVSETB, ISTLEV, &
             &ISTOTAL, ITAG, ITAGR, ITOTAL, IV, IW, JL, &
             &JMLOC, JROF


IBUFLENS=SIZE(ZSENDBUF)
IBUFLENR=SIZE(ZRECVBUF)

IOMASTER=MIN(NPROC,1)
ITAG = MTAGSPNO+IADDTAG
IADDTAG=MOD(IADDTAG+1,100)

! ------------------------------------------------------------------

!     2.    Send local data to the IOMASTER PE
!           ----------------------------------

ISTOTAL = SIZE(PMLOCAL)

ZSENDBUF(1:ISTOTAL) = RESHAPE(PMLOCAL,SHAPE(ZSENDBUF(1:ISTOTAL)))

IF (ISTOTAL > IBUFLENS) CALL ABOR1(' ECOMMSPNORM1 : SEND BUFFER '&
    &// 'TOO SMALL ')
IF (NPROC > 1.AND.MYPROC /= IOMASTER) THEN
  CALL MPE_SEND(ZSENDBUF,ISTOTAL,MREALT,NPRCIDS(IOMASTER),ITAG,0,0,0,IERR)
  IF (IERR < 0) CALL ABOR1(' ECOMMSPNORM1 : ERROR IN MPE_SEND')
ENDIF

! ------------------------------------------------------------------

!     3.    Receive and store data in global version. Local data
!           is treated as if it was received from another PE
!           ------------------------------------------------

IF (MYPROC == IOMASTER) THEN
  DO JROF=1,NPROC
    IF (JROF == IOMASTER) THEN
      ZRECVBUF(1:ISTOTAL)=ZSENDBUF(1:ISTOTAL)
      IRECVID=MYPROC
      IMSGLEN=ISTOTAL
    ELSE
      CALL MPE_RECV(ZRECVBUF,IBUFLENR,MREALT,-1,ITAG,0,0,0,&
       &IMSGLEN,IRECVID,ITAGR,IERR)
      IF (IERR < 0)CALL ABOR1(' ECOMMSPNORM1 : ERROR IN MPE_RECV')
    ENDIF

    CALL PE2SET(IRECVID,IRECVSETA,IRECVSETB,IW,IV)

    IRECVNUMP=NUMPP(IRECVSETA)
    IF (IRECVSETB > 1)&
     &CALL ABOR1(' ECOMMSPNORM1 : NPRTRV>1 NOT '&
     &// ' IMPLEMENTED' )
!C        IRECVLEV=NUMLL(IRECVSETB)
    IRECVLEV=KFIELDSL
!C        ISTLEV=NPTRLL(IRECVSETB)
    ISTLEV=1

!CLI In the line below we should really use KFIELDSL from the RECV

    ITOTAL=KFIELDSL*IRECVNUMP
    IF (IMSGLEN /= ITOTAL) THEN
      WRITE(NULOUT,*) ' ECOMMSPNORM1 : IMSGLEN, IEXPECTED',IMSGLEN,ITOTAL
      CALL ABOR1('ECOMMSPNORM1 : '//' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
    ENDIF

    DO JMLOC=1,IRECVNUMP
      IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
      DO JL=1,IRECVLEV
        ILEV=ISTLEV+JL-1
        PMGLOBAL(ILEV,IM)=ZRECVBUF((JMLOC-1)*IRECVLEV+JL)
      ENDDO
    ENDDO
  ENDDO
ENDIF

RETURN
END SUBROUTINE ECOMMSPNORM1
