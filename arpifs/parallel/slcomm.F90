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
!        MPE_BARRIER, MPE_PROBE, MPE_SEND, MPE_RECV  - Communication Interface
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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,LFAST
USE YOMDIM   , ONLY : NDGSAL   ,NDGENL
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,NCOMBFLEN
USE YOMTAG   , ONLY : MTAGSLAG
USE YOMMPI   , ONLY : MREALT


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
REAL_B :: ZSENDBUF(KSLMPBUFSZ)
LOGICAL LLWAITRECV(KSLPROCS)
INTEGER_M :: ISENT    (KSLPROCS)
INTEGER_M :: IRCVD    (KSLPROCS)
INTEGER_M :: ISENDTOT (KSLPROCS)
INTEGER_M :: IRECVTOT (KSLPROCS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBEG, IBLK, IBUF, IEND, IERR, ILEN, IPOS,&
             &IPT, IRECVPROC, IRLEN, IRSEND, IRTYPE, ISENDPROC, &
             &ITAG, J, JFLD, JNUM, IRECV

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOMMDBGL, LLDONE, LLEXIST, LLWAIT, LLRECV



!     Mark all processors as having no outstanding receives,
!     nothing sent or received.

DO J=1,KSLPROCS
  LLWAITRECV(J)=.FALSE.
  ISENT(J)=0
  IRCVD(J)=0
  ISENDTOT(J)=KSENDPTR(J+1)-KSENDPTR(J)
  IRECVTOT(J)=KRECVPTR(J+1)-KRECVPTR(J)
ENDDO

!     Determine the maximum number of grid columns that can be communicated

IBLK=KSLMPBUFSZ/KFLDSLB
IF( IBLK <= 0 )THEN
  WRITE(NULOUT,'("SLCOMM: IBLK <= 0, IBLK=",I6," KSLMPBUFSZ=",I8,&
   &" KFLDSLB=",I6," NCOMBFLEN=",I8)')&
   &IBLK,KSLMPBUFSZ,KFLDSLB,NCOMBFLEN
  CALL ABOR1('SLCOMM: IBLK <= 0, INCREASE NCOMBFLEN')
ENDIF

LLDONE=.FALSE.

ITAG=MTAGSLAG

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
      DO JNUM=IBEG,IEND
        IPT=KSLSENDPOS(JNUM)
        DO JFLD=1,KFLDSLB
          IPOS=IPOS+1
          ZSENDBUF(IPOS)=PB1A(IPT,JFLD)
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
      CALL MPE_SEND(ZSENDBUF,IPOS,MREALT,NPRCIDS(IRECVPROC),ITAG,0,0,0,IERR)

      IF( IERR < 0 )THEN
        CALL ABOR1('SLCOMM: ERROR IN MPE_SEND')
      ENDIF

      ISENT(J)=ISENT(J)+ILEN

      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM: SENT ",I9," TO ",I4)')ISENT(J),IRECVPROC
        CALL FLUSH(NULOUT)
      ENDIF

    ENDIF
  ENDDO


!       Receive loop.........................................................


!         Check if there is data to receive

  LLRECV=.FALSE.
  DO J=1,KSLPROCS
    IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
      LLRECV=.TRUE.
      LLDONE=.FALSE.
    ENDIF
  ENDDO

  IF( LLRECV )THEN

! Probe and wait for a message from anybody

    IRECV=-1
    LLWAIT=.TRUE.
    CALL MPE_PROBE(IRECV,ITAG,0,LLWAIT,LLEXIST,IERR)
    IF( IERR < 0 )THEN
      CALL ABOR1('SLCOMM: ERROR IN MPE_PROBE WAIT=T')
    ENDIF

  ENDIF

! A message should now be ready to be received

  DO J=1,KSLPROCS

    IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN

      ISENDPROC=KSLCOMM(J)
      LLWAIT=.FALSE.
      CALL MPE_PROBE(NPRCIDS(ISENDPROC),ITAG,0,LLWAIT,LLEXIST,IERR)
      IF( IERR < 0 )THEN
        CALL ABOR1('SLCOMM: ERROR IN MPE_PROBE WAIT=F')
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

        ILEN=MIN(IBLK,IRECVTOT(J)-IRCVD(J))
        IBUF=ILEN*KFLDSLB
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM: RECEIVING ",I6," FROM ",I6,&
           &" ITAG=",I9)')ILEN,ISENDPROC,ITAG
          CALL FLUSH(NULOUT)
        ENDIF

        CALL MPE_RECV(ZSENDBUF,IBUF,MREALT,NPRCIDS(ISENDPROC),&
         &ITAG,0,0,0,IRLEN,IRSEND,IRTYPE,IERR)

        IF( IERR < 0 )THEN
          WRITE(NULOUT,'("SLCOMM: ERROR in MPE_RECV, ISENDPROC=",&
           &I4," IBUF=",I9," IRLEN=",I9," IERR=",I6)')&
           &ISENDPROC,IBUF,IRLEN,IERR
          CALL ABOR1('SLCOMM: ERROR in MPE_RECV')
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
              PB1A(IPT,JFLD)=PB1A(IPT,JFLD)+ZSENDBUF(IPOS)
            ENDDO
          ENDDO
        ELSE
          DO JNUM=IBEG,IEND
            IPT=KSLRECVPOS(JNUM)
            DO JFLD=1,KFLDSLB
            IPOS=IPOS+1
              PB1A(IPT,JFLD)=ZSENDBUF(IPOS)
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


ENDDO

!     Perform barrier synchronisation to guarantee all processors have
!     completed communication

IF( NPROC > 1.AND..NOT.LFAST )THEN
  CALL MPE_BARRIER(IERR)
  IF( IERR /= 0 )THEN
    CALL ABOR1('SLCOMM: ERROR IN MPE_BARRIER')
  ENDIF
ENDIF

RETURN
END SUBROUTINE SLCOMM
