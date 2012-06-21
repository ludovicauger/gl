SUBROUTINE SLCOMM1(KSLWIDE,KASLB1,KSLPROCS,KSLMPBUFSZ,KSLRPT,&
 &KSLSPT,KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM,&
 &KFIXFLD,KMASK1,KMASK2,&
 &KFLDSLB,LDINC,PB1A)
!****-------------------------------------------------------------------
!**** *SLCOMM1* - Interpolation buffer communication
!                 Particular version used in SL scheme when "on demand"
!                 communications are activated.
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!           This routine is called to perform the inter-processor 
!     communication required for schemes needing horizontal interpolations.

!**   Interface.
!     ----------
!        *CALL* *SLCOMM1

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
!          KFIXFLD        - description of 'fixed' fields.
!                           These are always sent for all levels.
!                           IFIXFLD(1)=index into interpolation buffer for the
!                                      first fixed field
!                           IFIXFLD(2)=index into interpolation buffer for the
!                                      last level of the last fixed field
!          KMASK1         - Mask1 for on demand-comms (not used)
!          KMASK2         - Mask2 for on demand-comms (not used)
!          LDINC          - increment flag for interpolation buffer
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
!     SLCOMM1 and are sending us data. By probing for messages we avoid 
!     waiting for any processor on a receive.
!     
!     FORMAT of message:
!     (1)   first point number (index into KSLSENDPOS table)
!     (2)   last  point number (index into KSLSENDPOS table)
!     (3)   first fixed field  (index into PB1A field dimension)
!     (4)   last  fixed field  (index into PB1A field dimension)
!     (5)   position of dynamic table (located after the field data)
!           = 0 if no dynamic table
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
!        =99-09-29= D.Dent & Deborah Salmond. 'On demand' communications
!         00-09-01  D.Dent           MPE to MPL conversion
!         01-11-23  Deborah Salmond  LIMP_NOOLAP Option for non-overlapping 
!                                    message passing and buffer packing
!         26-05-02  Deborah Salmond  Memory save for LIMP_NOOLAP
!         02-10-01  G.Mozdzynski     support for radiation on-demand comms
!     ------------------------------------------------------------------
#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,NCOMBFLEN, MYPROC, LIMP, LIMP_NOOLAP
USE YOMTAG   , ONLY : MTAGSLAG
USE YOMMPI   , ONLY : MREALT   ,MINTET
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
INTEGER_M,INTENT(IN) :: KFIXFLD(2)
INTEGER_M            :: KMASK1(KASLB1+4)
INTEGER_M            :: KMASK2(KASLB1+4)
REAL_B,INTENT(INOUT) :: PB1A(KASLB1,KFLDSLB)
LOGICAL :: LDINC

!     LOCAL:
REAL_B,ALLOCATABLE :: ZSENDBUF(:),ZRECVBUF(:)
REAL_B,ALLOCATABLE :: ZSENDBF(:,:),ZRECVBF(:,:)

INTEGER_M :: ISENT    (KSLPROCS)
INTEGER_M :: IRCVD    (KSLPROCS)
INTEGER_M :: ISENDTOT (KSLPROCS)
INTEGER_M :: IRECVTOT (KSLPROCS)
INTEGER_M :: ISENDREQ (KSLPROCS)
INTEGER_M :: IRECVREQ (KSLPROCS)
INTEGER_M :: IRECVLEN (KSLPROCS)
INTEGER_M :: JPOS(KSLPROCS)
INTEGER_M :: JSEND(KSLPROCS)
INTEGER_M :: ISEND_POS(KSLPROCS)
INTEGER_M :: IRECV_POS(KSLPROCS)
INTEGER_M :: IFIXFLD(2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBEG, IBLK, IBUF, IEND, ILEN, IPOS,&
             &IPT, IRECVPROC, IRLEN(KSLPROCS), ISENDPROC, &
             &ITAG, J, JFLD, JNUM, IRECV, ITOT,  INUMFIELDS, &
             &JR, JS, INUMSENT, JM, JJ, KPOS

INTEGER_M :: ISLCOMM_TOT,ISLCOMM2_TOT,ISLCOMM_ORIG
INTEGER_M :: ISENDCOUNT,IRECVCOUNT
INTEGER_M,ALLOCATABLE :: IPTA(:)

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOMMDBGL, LLDONE, LLEXIST, LLRECV
INTEGER_M :: MSENDTOT, MRECVTOT

IFIXFLD(1)=KFIXFLD(1)
IFIXFLD(2)=KFIXFLD(2)
IBUF=KSLMPBUFSZ
  
!     Mark all processors as having no outstanding receives,
!     nothing sent or received.

JS=0
JR=0
INUMSENT=0
ISENDCOUNT=0
IRECVCOUNT=0
MSENDTOT=0
MRECVTOT=0
INUMFIELDS=IFIXFLD(2)-IFIXFLD(1)+1
DO J=1,KSLPROCS
  ISENT(J)=0
  IRCVD(J)=0
  ISENDTOT(J)=KSENDPTR(J+1)-KSENDPTR(J)
  IRECVTOT(J)=KRECVPTR(J+1)-KRECVPTR(J)
  IF(ISENDTOT(J) > 0 ) THEN
    JS=JS+1
    ISEND_POS(JS)=MSENDTOT*INUMFIELDS
    MSENDTOT=MSENDTOT+ISENDTOT(J)+1
  ENDIF
  IF(IRECVTOT(J) > 0 ) THEN
    JR=JR+1
    IRECV_POS(JR)=MRECVTOT*INUMFIELDS
    MRECVTOT=MRECVTOT+IRECVTOT(J)+1
  ENDIF
  ISENDCOUNT=MAX(ISENDCOUNT,ISENDTOT(J))
  IRECVCOUNT=MAX(IRECVCOUNT,IRECVTOT(J))
ENDDO

ISENDCOUNT=INUMFIELDS*ISENDCOUNT
IRECVCOUNT=INUMFIELDS*IRECVCOUNT
ALLOCATE(IPTA(MAX(ISENDCOUNT,IRECVCOUNT)))

IF(LIMP_NOOLAP)THEN
  IF (JS > 0 ) ALLOCATE (ZSENDBUF(0:MSENDTOT*INUMFIELDS))
  IF (JR > 0 ) ALLOCATE (ZRECVBUF(0:MRECVTOT*INUMFIELDS))
ELSE
  IF (JS > 0 ) ALLOCATE (ZSENDBF(0:KSLMPBUFSZ,JS))
  IF (JR > 0 ) ALLOCATE (ZRECVBF(0:KSLMPBUFSZ,JR))
ENDIF

!     Determine the maximum number of grid columns that can be communicated

IBLK=KSLMPBUFSZ/INUMFIELDS

IF( IBLK <= 0 )THEN
  WRITE(NULOUT,'("SLCOMM1: IBLK <= 0, IBLK=",I6," KSLMPBUFSZ=",I8,&
   &" KFLDSLB=",I6," NCOMBFLEN=",I8)')&
   &IBLK,KSLMPBUFSZ,KFLDSLB,NCOMBFLEN
  CALL ABOR1('SLCOMM1: IBLK <= 0, INCREASE NCOMBFLEN')
ENDIF

LLDONE=.FALSE.

ITAG=MTAGSLAG

LLCOMMDBGL=.FALSE.

IF( LLCOMMDBGL )THEN
  DO J=1,KSLPROCS
    WRITE(NULOUT,'("SLCOMM1: J,KSLCOMM(J),ISENDTOT(J),",&
     &"IRECVTOT(J)=",4I6)')J,KSLCOMM(J),ISENDTOT(J),IRECVTOT(J)
    CALL FLUSH(NULOUT)
  ENDDO
ENDIF

IF(LIMP_NOOLAP)THEN

  JS=0
!       Pack loop.............................................................
  CALL GSTATS(1115,0)
  DO J=1,KSLPROCS
    IF( ISENDTOT(J) > 0 )THEN
      IRECVPROC=KSLCOMM(J)
      JS=JS+1
      IBEG=KSENDPTR(J)
      IEND=KSENDPTR(J+1)-1

      CALL SL1_PACK

      JPOS(JS)=(IFIXFLD(2)-IFIXFLD(1)+1)*JM
      JSEND(JS)=NPRCIDS(IRECVPROC)

      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM1: SENDING ",I6," TO ",I6,&
         &" ITAG=",I9)')IPOS,IRECVPROC,ITAG
        CALL FLUSH(NULOUT)
      ENDIF
    ENDIF
  ENDDO
  CALL GSTATS(1115,1)

!       Send loop.............................................................
  CALL GSTATS(509,0)
  DO J=1,JS
    CALL MPL_SEND(ZSENDBUF(ISEND_POS(J):ISEND_POS(J)+JPOS(J)),KDEST=JSEND(J),KTAG=ITAG, &
      &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(J), &
      &    CDSTRING='SLCOMM1: LIMP SEND ' )
  ENDDO
  CALL GSTATS(509,1)
  INUMSENT=JS

!       Receive loop.........................................................
  JR=0
  CALL GSTATS(510,0)
  DO J=1,KSLPROCS

    IF( IRECVTOT(J) > 0 )THEN
      ISENDPROC=KSLCOMM(J)
      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM1: RECEIVING FROM ",I6,&
         &" ITAG=",I9)')ISENDPROC,ITAG
        CALL FLUSH(NULOUT)
      ENDIF
      JR=JR+1
    ILEN=IRECVTOT(J)*INUMFIELDS
    CALL MPL_RECV(ZRECVBUF(IRECV_POS(JR):IRECV_POS(JR)+ILEN),KSOURCE=NPRCIDS(ISENDPROC), &
       &    KTAG=ITAG,&
        &    KMP_TYPE=JP_BLOCKING_STANDARD,KOUNT=IRLEN(J),&
        &    CDSTRING='SLCOMM2: LIMP RECV' )
    ENDIF
  ENDDO

!       Wait for all outstanding sends

  IF(INUMSENT > 0) THEN
      CALL MPL_WAIT(ZRECVBUF,KREQUEST=ISENDREQ(1:INUMSENT), &
      & CDSTRING='SLCOMM2: ERROR IN MPL_WAIT FOR SENDS')
  ENDIF
  CALL GSTATS(510,1)

!       Unpack loop.........................................................
  CALL GSTATS(1116,0)
  JR=0
  DO J=1,KSLPROCS

    IF( IRECVTOT(J) > 0 )THEN
      JR=JR+1
      IBEG=KRECVPTR(J)
      IEND=KRECVPTR(J)+ZRECVBUF(IRECV_POS(JR))-1

      CALL SL1_UNPACK

      IF (IPOS+1 /= IRLEN(J)) THEN
        WRITE(NULOUT,'("SLCOMM1: RECV MESSAGE LENGTH ERROR, ",&
         &"ISENDPROC=",I4," IPOS=",I9," IRLEN=",I9)')&
         &ISENDPROC,IPOS,IRLEN(J)
        CALL ABOR1('SLCOMM1: RECV MESSAGE LENGTH ERROR')
      ENDIF

    ENDIF
  ENDDO
  CALL GSTATS(1116,1)


ELSE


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
        CALL MPL_RECV(ZRECVBF(0:IBUF,JR),KSOURCE=NPRCIDS(ISENDPROC),KTAG=ITAG,&
          &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IRECVREQ(JR), &
          &    CDSTRING='SLCOMM1: LIMP RECV' )
        ENDIF
      ENDDO
    ELSE
      JR=1
      JS=1
    ENDIF
  
!       Send loop.............................................................
  
    DO J=1,KSLPROCS
  
!         Check if there is no outstanding receive, and we have data to send
  
      IF( ISENDTOT(J)-ISENT(J) > 0 )THEN
  
        LLDONE=.FALSE.
        IRECVPROC=KSLCOMM(J)
        IBEG=KSENDPTR(J)+ISENT(J)
        IEND=KSENDPTR(J+1)-1
        IF(LIMP) JS=JS+1
        CALL SL1_PACK
        IEND=JNUM-1
        ZSENDBF(0,JS)=IEND-KSENDPTR(J)+1
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM1: SENDING ",I6," TO ",I6,&
           &" ITAG=",I9)')IPOS,IRECVPROC,ITAG
          CALL FLUSH(NULOUT)
        ENDIF
        IF(LIMP) THEN
          JPOS(JS)=IPOS
          JSEND(JS)=NPRCIDS(IRECVPROC)
        ELSE
          CALL MPL_SEND(ZSENDBF(0:IPOS,JS),KDEST=NPRCIDS(IRECVPROC), &
                 & KTAG=ITAG,CDSTRING='SLCOMM1:')
        ENDIF
        ISENT(J)=IEND-IBEG+1+ISENT(J)
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM1: SENT ",I9," TO ",I4)')ISENT(J),IRECVPROC
          CALL FLUSH(NULOUT)
        ENDIF
  
      ENDIF
    ENDDO
  
!  send all messages simultaneously for isend/irecv option
  
    IF(LIMP) THEN
      DO J=1,JS
        CALL MPL_SEND(ZSENDBF(0:JPOS(J),J),KDEST=JSEND(J),KTAG=ITAG, &
          &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(J), &
          &    CDSTRING='SLCOMM1: LIMP SEND ' )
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
  
    ENDIF
  
! A message should now be ready to be received
  
    IF(LIMP) JR=0
    DO J=1,KSLPROCS
  
      IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
  
        ISENDPROC=KSLCOMM(J)
  
! For the adjoint model we must perform increments in a fixed order so
! we have to wait on a receive even though a message is not ready
  
  
  
          IBEG=KRECVPTR(J)+IRCVD(J)
          IF( LLCOMMDBGL )THEN
            WRITE(NULOUT,'("SLCOMM1: RECEIVING FROM ",I6,&
             &" ITAG=",I9)')ISENDPROC,ITAG
            CALL FLUSH(NULOUT)
          ENDIF
  
          IF(LIMP) THEN
            JR=JR+1
            CALL MPL_WAIT(ZRECVBF(0:IBUF,JR),KREQUEST=IRECVREQ(JR), &
              & KCOUNT=IRLEN(J),CDSTRING='SLCOMM1: LIMP WAITS ' )
          ELSE
            CALL MPL_RECV(ZRECVBF(0:IBUF,JR),KSOURCE=NPRCIDS(ISENDPROC),&
             & KTAG=ITAG,KOUNT=IRLEN(J),CDSTRING='SLCOMM1:')
          ENDIF
  
          IEND=ZRECVBF(0,JR)+KRECVPTR(J)-1
  
          CALL SL1_UNPACK
  
          IF (IPOS+1 /= IRLEN(J)) THEN
            WRITE(NULOUT,'("SLCOMM1: RECV MESSAGE LENGTH ERROR, ",&
             &"ISENDPROC=",I4," IPOS=",I9," IRLEN=",I9)')&
             &ISENDPROC,IPOS,IRLEN(J)
            CALL ABOR1('SLCOMM1: RECV MESSAGE LENGTH ERROR')
          ENDIF
  
          IRCVD(J)=IEND-IBEG+1+IRCVD(J)
  
          IF( LLCOMMDBGL )THEN
            WRITE(NULOUT,'("SLCOMM1: RECEIVED ",I9," FROM ",I4)')&
             &IRCVD(J),ISENDPROC
            CALL FLUSH(NULOUT)
          ENDIF
  
      ENDIF
  
    ENDDO
  
    IF(LIMP) THEN
      IF(INUMSENT > 0) THEN
        CALL MPL_WAIT(ZRECVBF(0:IBUF,1),KREQUEST=ISENDREQ(1:INUMSENT), &
        & CDSTRING='SLCOMM: ERROR IN MPL_WAIT FOR SENDS')
      ENDIF
    ENDIF
  
  ENDDO
  
!     Perform barrier synchronisation to guarantee all processors have
!     completed communication
  
  IF( NPROC > 1 )THEN
    CALL MPL_BARRIER(CDSTRING='SLCOMM1:')
  ENDIF

ENDIF

IF (ALLOCATED(ZSENDBUF)) DEALLOCATE (ZSENDBUF)
IF (ALLOCATED(ZRECVBUF)) DEALLOCATE (ZRECVBUF)
IF (ALLOCATED(ZSENDBF)) DEALLOCATE (ZSENDBF)
IF (ALLOCATED(ZRECVBF)) DEALLOCATE (ZRECVBF)
IF (ALLOCATED(IPTA))     DEALLOCATE (IPTA)

RETURN

CONTAINS

SUBROUTINE SL1_PACK

IF(LIMP_NOOLAP)THEN
  JM=0
  DO JNUM=IBEG,IEND
    JM=JM+1
    IPTA(JM)=KSLSENDPOS(JNUM)
  ENDDO
  IPOS=ISEND_POS(JS)
!$OMP PARALLEL DO PRIVATE(JFLD,JJ,KPOS)
  DO JFLD=IFIXFLD(1),IFIXFLD(2)
    KPOS=IPOS+(JFLD-IFIXFLD(1))*JM
    DO JJ=1,JM
      ZSENDBUF(KPOS+JJ)=PB1A(IPTA(JJ),JFLD)
    ENDDO
  ENDDO
  ZSENDBUF(ISEND_POS(JS))=ISENDTOT(J)
ELSE
  IPOS=0
  DO JNUM=IBEG,IEND
    IF(IPOS+INUMFIELDS .GT. KSLMPBUFSZ) EXIT
    IPT=KSLSENDPOS(JNUM)
    DO JFLD=IFIXFLD(1),IFIXFLD(2)
      IPOS=IPOS+1
      ZSENDBF(IPOS,JS)=PB1A(IPT,JFLD)
    ENDDO
  ENDDO
  ZSENDBF(0,JS)=IEND-KSENDPTR(J)+1

ENDIF


IF( (.NOT.LIMP_NOOLAP).AND.IPOS > IBLK*INUMFIELDS )THEN
  WRITE(NULOUT,'("SLCOMM1: SEND BUFFER SIZE INTERNAL &
   &ERROR, ",&
   &" IPOS=",I9," IBLK=",I6," KFLDSLB=",I6)')&
   &IPOS,IBLK,KFLDSLB
  CALL ABOR1('SLCOMM1: SEND BUFFER SIZE INTERNAL ERROR')
ENDIF
END SUBROUTINE SL1_PACK

SUBROUTINE SL1_UNPACK

!       Extract communication buffer data and place in right position of PB1A.
!       Polar mimics are handled by the routine slextpol.F

IF(LIMP_NOOLAP)THEN
  IPOS=IRECV_POS(JR)
  JM=0
  DO JNUM=IBEG,IEND
    JM=JM+1
    IPTA(JM)=KSLRECVPOS(JNUM)
  ENDDO
  IF( LDINC )THEN
!$OMP PARALLEL DO PRIVATE(JFLD,JJ,KPOS)
    DO JFLD=IFIXFLD(1),IFIXFLD(2)
      KPOS=IPOS+(JFLD-IFIXFLD(1))*JM
      DO JJ=1,JM
        PB1A(IPTA(JJ),JFLD)=PB1A(IPTA(JJ),JFLD)+ZRECVBUF(KPOS+JJ)
      ENDDO
    ENDDO
  ELSE
!$OMP PARALLEL DO PRIVATE(JFLD,JJ,KPOS)
    DO JFLD=IFIXFLD(1),IFIXFLD(2)
      KPOS=IPOS+(JFLD-IFIXFLD(1))*JM
      DO JJ=1,JM
        PB1A(IPTA(JJ),JFLD)=ZRECVBUF(KPOS+JJ)
      ENDDO
    ENDDO
  ENDIF
  IPOS=(IFIXFLD(2)-IFIXFLD(1)+1)*JM
ELSE
  IPOS=0
  IF( LDINC )THEN
      DO JNUM=IBEG,IEND
        IPT=KSLRECVPOS(JNUM)
        DO JFLD=IFIXFLD(1),IFIXFLD(2)
          IPOS=IPOS+1
          PB1A(IPT,JFLD)=PB1A(IPT,JFLD)+ZRECVBF(IPOS,JR)
        ENDDO
      ENDDO
  ELSE
      DO JNUM=IBEG,IEND
        IPT=KSLRECVPOS(JNUM)
        DO JFLD=IFIXFLD(1),IFIXFLD(2)
          IPOS=IPOS+1
          PB1A(IPT,JFLD)=ZRECVBF(IPOS,JR)
        ENDDO
      ENDDO
  ENDIF
ENDIF


END SUBROUTINE SL1_UNPACK

END SUBROUTINE SLCOMM1
