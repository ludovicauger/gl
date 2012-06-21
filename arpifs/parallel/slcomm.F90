SUBROUTINE SLCOMM(KSLWIDE,KASLB1,KSLPROCS,KSLMPBUFSZ,KSLRPT,&
 &KSLSPT,KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM,&
 &KFLDSLB,LDINC,PB1A)
!****-------------------------------------------------------------------
!**** *SLCOMM* - Interpolation buffer communication
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!           This routine is called to perform the inter-processor 
!     communication required for schemes needing horizontal interpolations.

!**   Interface.
!     ----------
!        *CALL* *SLCOMM

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KSLWIDE        - number of rows the model lagged part runs behind.
!          KASLB1         - local inner dimension of interpolation buffer.
!          KSLPROCS       - number of processors to communicate with.
!          KSLMPBUFSZ     - communications buffer size.
!          KSLRPT         - dimension for KSLRECVPOS.
!          KSLSPT         - dimension for KSLSENDPOS.
!          KSLSENDPOS     - the addresses within the interpolation buffer 
!                           of point sent from this PE.
!          KSLRECVPOS     - the addresses within the interpolation buffer 
!                           of point received on this PE.
!          KSENDPTR       - pointer to the first point for each of the PE's 
!                           that has to receive interpolation halo-data from 
!                           this. Used for addressing KSLSENDPOS().
!          KRECVPTR       - pointer to the first point for each of the PE's 
!                           that are sending interpolation halo-data to this PE.
!                           Used for addressing KSLRECVPOS().
!          KSLCOMM        - interpolation buffer communication: list of the
!                           processors this processor has to communicate with.
!          KFLDSLB        - number of fields in interpolation buffer.
!          LDINC          - increment flag for interpolation buffer.
!        INPUT/OUTPUT:
!          PB1A           - interpolation buffer.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!     The method used is to send and receive data in blocks of a fixed
!     number of grid columns each of size KFLDSLB words. In this method
!     we will only send the next block to a particular processor if 
!     there is no outstanding block to receive from that processor. 
!     We adopt this approach to both minimize the message buffer 
!     requirements for interpolation buffer communication and also to perform
!     dynamic communication. Dynamic communication simply means that we
!     only continue communicating with those processors that are in 
!     SLCOMM and are sending us data. By probing for messages we avoid 
!     waiting for any processor on a receive.

!     Externals.
!     ----------
!        MPL_BARRIER, MPL_PROBE, MPL_SEND, MPL_RECV  - Communication Interface
!        Is called by SCAN2MDM, SCAN2MTL, CPCLIMO, CPCLIMI, FPMODPREC


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-06-04
!        Modified by K. YESSAD (JAN 1998): adaptation in order to make
!         this routine more general, for ex to be used for FULL-POS
!         horizontal interpolations.
!        =99-03-29= Deborah Salmond. Optimised loop to copy out of buffer
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,LFAST
USE YOMDIM   , ONLY : NDGSAL   ,NDGENL
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,NCOMBFLEN,  MP_TYPE  ,LIMP
USE YOMTAG   , ONLY : MTAGSLAG
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY:
INTEGER_M,INTENT(IN) :: KSLWIDE
INTEGER_M,INTENT(IN) :: KASLB1
INTEGER_M,INTENT(IN) :: KSLPROCS
INTEGER_M,INTENT(IN) :: KSLMPBUFSZ
INTEGER_M,INTENT(IN) :: KSLRPT
INTEGER_M,INTENT(IN) :: KSLSPT
INTEGER_M,INTENT(IN) :: KSLSENDPOS(KSLSPT)
INTEGER_M,INTENT(IN) :: KSLRECVPOS(KSLRPT)
INTEGER_M,INTENT(IN) :: KSENDPTR(KSLPROCS+1)
INTEGER_M,INTENT(IN) :: KRECVPTR(KSLPROCS+1)
INTEGER_M,INTENT(IN) :: KSLCOMM(KSLPROCS)
INTEGER_M,INTENT(IN) :: KFLDSLB
LOGICAL,INTENT(IN)   :: LDINC
REAL_B,INTENT(INOUT) :: PB1A(KASLB1,KFLDSLB)

!     LOCAL:
REAL_B,ALLOCATABLE :: ZRECVBUF(:,:),ZSENDBUF(:,:)
LOGICAL LLWAITRECV(KSLPROCS)
INTEGER_M :: ISENT    (KSLPROCS)
INTEGER_M :: IRCVD    (KSLPROCS)
INTEGER_M :: ISENDTOT (KSLPROCS)
INTEGER_M :: IRECVTOT (KSLPROCS)
INTEGER_M :: ISENDREQ (KSLPROCS)
INTEGER_M :: IRECVREQ (KSLPROCS)
INTEGER_M :: IRECVLEN (KSLPROCS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBEG, IBLK, IBUF, IEND, IERR, ILEN, IPOS,&
             &IPT, IRECVPROC, IRLEN, ISENDPROC, &
             &ITAG, J, JFLD, JNUM, IRECV, INUMSENT
INTEGER_M :: JJ, JPOS(NPROC), JSEND(NPROC)
INTEGER_M :: JR, JS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOMMDBGL, LLDONE, LLEXIST, LLWAIT, LLRECV



!     Mark all processors as having no outstanding receives,
!     nothing sent or received.

JS=0
JR=0
INUMSENT=0
DO J=1,KSLPROCS
  LLWAITRECV(J)=.FALSE.
  ISENT(J)=0
  IRCVD(J)=0
  ISENDTOT(J)=KSENDPTR(J+1)-KSENDPTR(J)
  IRECVTOT(J)=KRECVPTR(J+1)-KRECVPTR(J)
  IF(ISENDTOT(J) > 0 ) JS=JS+1
  IF(IRECVTOT(J) > 0 ) JR=JR+1
ENDDO

!     Determine the maximum number of grid columns that can be communicated

IBLK=KSLMPBUFSZ/KFLDSLB
IF( IBLK <= 0 )THEN
  WRITE(NULOUT,'("SLCOMM: IBLK <= 0, IBLK=",I6," KSLMPBUFSZ=",I8,&
   &" KFLDSLB=",I6," NCOMBFLEN=",I8)')&
   &IBLK,KSLMPBUFSZ,KFLDSLB,NCOMBFLEN
  CALL ABOR1('SLCOMM: IBLK <= 0, INCREASE NCOMBFLEN')
ENDIF
IF (JS > 0 ) ALLOCATE (ZSENDBUF(KSLMPBUFSZ,JS))
IF (JR > 0 ) ALLOCATE (ZRECVBUF(KSLMPBUFSZ,JR))

LLDONE=.FALSE.

ITAG=MTAGSLAG
IBUF=KSLMPBUFSZ

LLCOMMDBGL=.FALSE.

IF( LLCOMMDBGL )THEN
  DO J=1,KSLPROCS
    WRITE(NULOUT,'("SLCOMM: J,KSLCOMM(J),ISENDTOT(J),",&
     &"IRECVTOT(J)=",4I6)')J,KSLCOMM(J),ISENDTOT(J),IRECVTOT(J)
    CALL FLUSH(NULOUT)
  ENDDO
ENDIF


!     Loop over the number of processors we need to communicate with

DO WHILE( .NOT.LLDONE )

  LLDONE=.TRUE.

!  For immediate send/recv, post receives first

  IF(LIMP) THEN

    JR=0
    JS=0
    DO J=1,KSLPROCS

      ISENDPROC=KSLCOMM(J)
      IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
        JR=JR+1
        CALL MPL_RECV(ZRECVBUF(1:IBUF,JR),KSOURCE=NPRCIDS(ISENDPROC),KTAG=ITAG,&
        &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IRECVREQ(JR), &
        &    CDSTRING='SLCOMM: LIMP RECV' )
      ENDIF
    ENDDO
  ELSE
    JR=1
    JS=1
  ENDIF

!       Send loop.............................................................

  DO J=1,KSLPROCS

!         Check if there is no outstanding receive, and we have data to send

    IF( .NOT.LLWAITRECV(J).AND.ISENDTOT(J)-ISENT(J) > 0 )THEN

      LLDONE=.FALSE.
      IRECVPROC=KSLCOMM(J)
      ILEN=MIN(IBLK,ISENDTOT(J)-ISENT(J))
      IBEG=KSENDPTR(J)+ISENT(J)
      IEND=IBEG+ILEN-1

      IF (IEND > KSLSPT) CALL ABOR1('SLCOMM: IEND > KSLSPT')

      IPOS=0
      IF(LIMP) JS=JS+1
      DO JNUM=IBEG,IEND
        IPT=KSLSENDPOS(JNUM)
        DO JFLD=1,KFLDSLB
          IPOS=IPOS+1
          ZSENDBUF(IPOS,JS)=PB1A(IPT,JFLD)
        ENDDO
      ENDDO

      IF( IPOS > IBLK*KFLDSLB )THEN
        WRITE(NULOUT,'("SLCOMM: SEND BUFFER SIZE INTERNAL &
         &ERROR, ",&
         &" IPOS=",I9," IBLK=",I6," KFLDSLB=",I6)')&
         &IPOS,IBLK,KFLDSLB
        CALL ABOR1('SLCOMM: SEND BUFFER SIZE INTERNAL ERROR')
      ENDIF

      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM: SENDING ",I6," TO ",I6,&
         &" ITAG=",I9)')IPOS,IRECVPROC,ITAG
        CALL FLUSH(NULOUT)
      ENDIF
      IF(LIMP) THEN
        JPOS(JS)=IPOS
        JSEND(JS)=NPRCIDS(IRECVPROC)
      ELSE
        CALL MPL_SEND(ZSENDBUF(1:IPOS,JS),KDEST=NPRCIDS(IRECVPROC), &
      &    KTAG=ITAG,CDSTRING='SLCOMM:' )
      ENDIF

      ISENT(J)=ISENT(J)+ILEN

      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM: SENT ",I9," TO ",I4)')ISENT(J),IRECVPROC
        CALL FLUSH(NULOUT)
      ENDIF

    ENDIF
  ENDDO

!  send all messages simultaneously for isend/irecv option

  IF(LIMP) THEN
    DO J=1,JS
      CALL MPL_SEND(ZSENDBUF(1:JPOS(J),J),KDEST=JSEND(J),KTAG=ITAG, &
        &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(J), &
        &    CDSTRING='SLCOMM: LIMP SEND ' )
    ENDDO
    INUMSENT=JS
  ENDIF

!       Receive loop.........................................................

!         Check if there is data to receive

  IF ( .NOT.LIMP ) THEN
    LLRECV=.FALSE.
    DO J=1,KSLPROCS
      IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
        LLRECV=.TRUE.
        LLDONE=.FALSE.
      ENDIF
    ENDDO

    IF( LLRECV )THEN

! Probe and wait for a message from anybody

      CALL MPL_PROBE(KTAG=ITAG,LDWAIT=.TRUE.,LDFLAG=LLEXIST, &
      &    CDSTRING='SLCOMM: PROBEING FOR ANY MESSAGE')

    ENDIF
  ENDIF

! A message should now be ready to be received

  IF(LIMP) JR=0
  DO J=1,KSLPROCS

    IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN

      ISENDPROC=KSLCOMM(J)
      IF(LIMP) THEN
        LLEXIST=.TRUE.
      ELSE
        CALL MPL_PROBE(KSOURCE=NPRCIDS(ISENDPROC),KTAG=ITAG,LDWAIT=.FALSE., &
         &   LDFLAG=LLEXIST,CDSTRING='SLCOMM: PROBEING FOR MESSAGE' )
      ENDIF

      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM: PROBED ",I4," MSG EXISTS=",L1)')&
         &ISENDPROC,LLEXIST
        CALL FLUSH(NULOUT)
      ENDIF

!     * For the adjoint model we must perform increments in a fixed order so
!       we have to wait on a receive even though a message is not ready

      LLEXIST=LLEXIST .OR. LDINC

      IF( LLEXIST )THEN

        IBEG=KRECVPTR(J)+IRCVD(J)
        ILEN=MIN(IBLK,IRECVTOT(J)-IRCVD(J))
        IBUF=ILEN*KFLDSLB
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM: RECEIVING ",I6," FROM ",I6,&
           &" ITAG=",I9)')ILEN,ISENDPROC,ITAG
          CALL FLUSH(NULOUT)
        ENDIF
        IF(LIMP) THEN
          JR=JR+1
          CALL MPL_WAIT(ZRECVBUF(1:IBUF,JR),KREQUEST=IRECVREQ(JR), &
            & KCOUNT=IRLEN,CDSTRING='SLCOMM: LIMP WAITS ' )
        ELSE
          CALL MPL_RECV(ZRECVBUF(1:IBUF,JR),KSOURCE=NPRCIDS(ISENDPROC), &
           & KTAG=ITAG,KOUNT=IRLEN,CDSTRING='SLCOMM:' )
        ENDIF

        IF (IBUF /= IRLEN) THEN
          WRITE(NULOUT,'("SLCOMM: RECV MESSAGE LENGTH ERROR, ",&
           &"ISENDPROC=",I4," IBUF=",I9," IRLEN=",I9)')&
           &ISENDPROC,IBUF,IRLEN
          CALL ABOR1('SLCOMM: RECV MESSAGE LENGTH ERROR')
        ENDIF

!             Extract communication buffer data and place in right position 
!             of PB1A.
!             Polar mimics are handled by the routine slextpol.F

        IBEG=KRECVPTR(J)+IRCVD(J)
        IEND=IBEG+ILEN-1

        IF (IEND > KSLRPT) CALL ABOR1('SLCOMM: IEND > KSLRPT')

        IPOS=0
        IF( LDINC )THEN
          DO JNUM=IBEG,IEND
            IPT=KSLRECVPOS(JNUM)
            DO JFLD=1,KFLDSLB
            IPOS=IPOS+1
              PB1A(IPT,JFLD)=PB1A(IPT,JFLD)+ZRECVBUF(IPOS,JR)
            ENDDO
          ENDDO
        ELSE
          DO JNUM=IBEG,IEND
            IPT=KSLRECVPOS(JNUM)
            DO JFLD=1,KFLDSLB
            IPOS=IPOS+1
              PB1A(IPT,JFLD)=ZRECVBUF(IPOS,JR)
            ENDDO
          ENDDO
        ENDIF

        IRCVD(J)=IRCVD(J)+ILEN

        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM: RECEIVED ",I9," FROM ",I4)')&
           &IRCVD(J),ISENDPROC
          CALL FLUSH(NULOUT)
        ENDIF

        LLWAITRECV(J)=.FALSE.

      ELSE

!             Expecting data but none found, set outstanding receive flag

        LLWAITRECV(J)=.TRUE.

      ENDIF

    ELSE

!           No data to receive

      LLWAITRECV(J)=.FALSE.
    ENDIF

  ENDDO

  IF(LIMP) THEN
    IF(INUMSENT > 0) THEN
      CALL MPL_WAIT(ZRECVBUF(1:IBUF,1),KREQUEST=ISENDREQ(1:INUMSENT), &
      & CDSTRING='SLCOMM: ERROR IN MPL_WAIT FOR SENDS')
    ENDIF
  ENDIF

ENDDO

!     Perform barrier synchronisation to guarantee all processors have
!     completed communication

IF( NPROC > 1.AND..NOT.LFAST )THEN
  CALL MPL_BARRIER(CDSTRING='SLCOMM:')
ENDIF

IF (JS > 0 ) DEALLOCATE (ZSENDBUF)
IF (JR > 0 ) DEALLOCATE (ZRECVBUF)

RETURN
END SUBROUTINE SLCOMM
