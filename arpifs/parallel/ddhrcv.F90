SUBROUTINE DDHRCV(PRCV,KLEN,KUNIT)

!**** *ddhrcv * - Routine to input ddh restart data and distribute

!     Purpose.
!     --------
!     To input ddh restart data and distribute

!**   Interface.
!     ----------
!        *CALL* *ddhrcv *

!        Explicit arguments :
!        --------------------
!        PRCV   : data to send
!        KLEN   : length of data to receive
!        KUNIT  : unit to read restart data

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-08-27
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDDHRES
USE YOMMPI   , ONLY : MINTET   ,MREALT
USE YOMCT0   , ONLY : NPROC
USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
USE MPL_MODULE


IMPLICIT NONE


INTEGER_M :: KLEN,KUNIT
REAL_B :: PRCV(KLEN)

REAL_B, ALLOCATABLE :: ZBUF(:)
INTEGER_M :: ILENR(NPROC)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, ILENMAX, ILENRR, IRCV,&
             &IRET, ISND, ITAG, JROC


IF( MYPROC == 1 )THEN

  ILENMAX=KLEN
  ILENR(MYPROC)=KLEN
  DO JROC=2,NPROC
    ITAG=MTAGDDHRES+JROC*10+2
    IRCV=JROC
    ILEN=1
    CALL MPL_RECV(ILENR(JROC:JROC),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
     & CDSTRING='DDHRCV:')
    IF( ILENR(JROC) > ILENMAX )THEN
      ILENMAX=ILENR(JROC)
    ENDIF
  ENDDO

  ALLOCATE(ZBUF(1:ILENMAX))

  IF( KLEN > 0 )THEN
    CALL PBREAD(KUNIT,ILENRR,NINTLEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - ILENRR.1')
    ENDIF
    IF( KLEN /= ILENRR )THEN
      CALL ABOR1('DDHRCV: WRONG LENGTH, INTERNAL ERROR.1')
    ENDIF
    CALL PBREAD(KUNIT,PRCV,KLEN*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - PRCV')
    ENDIF
  ENDIF

  DO JROC=2,NPROC
    ITAG=MTAGDDHRES+JROC*10+3
    ISND=JROC
    ILEN=ILENR(JROC)
    IF( ILEN > 0 )THEN
      CALL PBREAD(KUNIT,ILENRR,NINTLEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - ILENRR.2')
      ENDIF
      IF( ILEN /= ILENRR )THEN
        CALL ABOR1('DDHRCV: WRONG LENGTH, INTERNAL ERROR.2')
      ENDIF
      CALL PBREAD(KUNIT,ZBUF,ILEN*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - ZBUF')
      ENDIF
      CALL MPL_SEND(ZBUF(1:ILEN),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
             &   CDSTRING='DDHRCV:')

    ENDIF

  ENDDO

  DEALLOCATE(ZBUF)

ELSE

  ITAG=MTAGDDHRES+MYPROC*10+2
  ISND=1
  ILENR(1)=KLEN
  CALL MPL_SEND(ILENR(1:1),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
           &   CDSTRING='DDHRCV:')

  ITAG=MTAGDDHRES+MYPROC*10+3
  IRCV=1
  ILEN=KLEN
  IF( ILEN > 0 )THEN
    CALL MPL_RECV(PRCV(1:ILEN),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
     &  CDSTRING='DDHRCV:')
  ENDIF

ENDIF

IF( NPROC > 1 )THEN
  CALL MPL_BARRIER(CDSTRING='DDHRCV:')
ENDIF

RETURN
END SUBROUTINE DDHRCV
