SUBROUTINE COMMSPNORM1(KFIELDSL, KFIELDSG, PMLOCAL, PMGLOBAL,&
                       &KSMAX, KIOMASTER)

!**** *COMMSPNORM1* Communicates spectral norm data for fullpos


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *COMMSPNORM1(...)

!        Explicit arguments : KFIELDSL  - number of fields (input)
!        -------------------- KFIELDSG  - number of fields (input)
!                             PMLOCAL   - local m wave data   (input)
!                             PMGLOBAL  - global m wave data  (output)
!                             KSMAX     - truncation
!                             KIOMASTER - processor receiving data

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
!        R. El Khatib 99-02-03 KSMAX and KIOMASTER as arguments 
!        D.Dent       00-01-10 corrections to partitioning in wave space
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NUMP
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NUMPP    ,NPTRMS   ,NALLMS
USE YOMTAG   , ONLY : MTAGSPNO
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


INTEGER_M, INTENT(IN)  :: KSMAX, KIOMASTER, KFIELDSL, KFIELDSG
REAL_B,    INTENT(IN)  :: PMLOCAL(KFIELDSL,NUMP)
REAL_B,    INTENT(OUT) :: PMGLOBAL(KFIELDSG,0:KSMAX)

REAL_B :: ZSENDBUF(KFIELDSL*NUMP), ZRECVBUF(KFIELDSG*(KSMAX+1))

!     LOCAL INTEGER SCALARS
INTEGER_M, SAVE :: IADDTAG = 0
INTEGER_M :: IBUFLENR, IBUFLENS, IERR, ILEV,&
             &IM, IMSGLEN, IRECVID, IRECVLEV, IRECVNUMP, &
             &IRECVSETA, IRECVSETB, ISTLEV, ISTOTAL, ITAG, &
             &ITAGR, ITOTAL, IV, IW, JL, JMLOC, JROF


IBUFLENS=SIZE(ZSENDBUF)
IBUFLENR=SIZE(ZRECVBUF)

ITAG = MTAGSPNO+IADDTAG
IADDTAG=MOD(IADDTAG+1,100)

! ------------------------------------------------------------------

!     2.    Send local data to the KIOMASTER PE
!           ----------------------------------

ISTOTAL = SIZE(PMLOCAL)

ZSENDBUF(1:ISTOTAL) = RESHAPE(PMLOCAL,SHAPE(ZSENDBUF(1:ISTOTAL)))

IF (ISTOTAL > IBUFLENS) CALL ABOR1(' COMMSPNORM1 : SEND BUFFER '&
    &// 'TOO SMALL ')
IF (NPROC > 1.AND.MYPROC /= KIOMASTER) THEN
  CALL MPE_SEND(ZSENDBUF,ISTOTAL,MREALT,NPRCIDS(KIOMASTER),ITAG,0,0,0,IERR)
  IF (IERR < 0) CALL ABOR1(' COMMSPNORM : ERROR IN MPE_SEND')
ENDIF

! ------------------------------------------------------------------

!     3.    Receive and store data in global version. Local data 
!           is treated as if it was received from another PE
!           ------------------------------------------------

IF (MYPROC == KIOMASTER) THEN
  DO JROF=1,NPROC
    IF (JROF == KIOMASTER) THEN
      ZRECVBUF(1:ISTOTAL)=ZSENDBUF(1:ISTOTAL)
      IRECVID=MYPROC
      IMSGLEN=ISTOTAL
    ELSE
      CALL MPE_RECV(ZRECVBUF,IBUFLENR,MREALT,-1,ITAG,0,0,0,&
       &IMSGLEN,IRECVID,ITAGR,IERR)
      IF (IERR < 0) CALL ABOR1(' COMMSPNORM : ERROR IN MPE_RECV')
    ENDIF

    CALL PE2SET(IRECVID,IRECVSETA,IRECVSETB,IW,IV)
    IRECVNUMP=NUMPP(IW)
    IF (IV > 1) CALL ABOR1(' COMMSPNORM : NPRTRV>1 NOT '&
     &// ' IMPLEMENTED' )
!C        IRECVLEV=NUMLL(IV)
    IRECVLEV=KFIELDSL
!C        ISTLEV=NPTRLL(IV)
    ISTLEV=1

!CLI In the line below we should really use KFIELDSL from the RECV

    ITOTAL=KFIELDSL*IRECVNUMP
    IF (IMSGLEN /= ITOTAL) THEN
      WRITE(NULOUT,*) ' COMMSPNORM1 : IMSGLEN, IEXPECTED',IMSGLEN,ITOTAL
      CALL ABOR1('COMMSPNORM1 : '//' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
    ENDIF

    DO JMLOC=1,IRECVNUMP
      IM=NALLMS(NPTRMS(IW)-1+JMLOC)
      DO JL=1,IRECVLEV
        ILEV=ISTLEV+JL-1
        PMGLOBAL(ILEV,IM)=ZRECVBUF((JMLOC-1)*IRECVLEV+JL)
      ENDDO
    ENDDO
  ENDDO
ENDIF

RETURN
END SUBROUTINE COMMSPNORM1
