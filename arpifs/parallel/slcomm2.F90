SUBROUTINE SLCOMM2(KSLWIDE,KASLB1,KSLPROCS,KSLMPBUFSZ,KSLRPT,&
 &KSLSPT,KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM,&
 &KFLDSLB,LDINC,PB1A)
!****-------------------------------------------------------------------
!**** *SLCOMM2* - Interpolation buffer communication
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!           This routine is called to perform the inter-processor 
!     communication required for schemes needing horizontal interpolations.

!**   Interface.
!     ----------
!        *CALL* *SLCOMM2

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
!          IFIXFLD        - description of 'fixed' fields.
!        INPUT/OUTPUT:
!          PB1A           - interpolation buffer.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!       Copy of SLCOMM for 'on demand' Semi-Lagrangian Communications

!     Externals.
!     ----------
!        MPL_BARRIER,  MPL_SEND, MPL_RECV, MPL_WAIT
!                                   - Communication Interface

!        Is called by SCAN2MDM, SCAN2MTL, CPCLIMO, CPCLIMI, FPMODPREC


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Deborah Salmond

!     Modifications
!     -------------

!        00-09-01  D.Dent:  conversion from MPE to MPL
!        01-11-23  Deborah Salmond  LIMP_NOOLAP Option for non-overlapping 
!                                    message passing and buffer packing

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NDGSAL   ,NDGENL   ,NFLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,NCOMBFLEN, NASLB1, MYPROC, &
                    & MP_TYPE  ,LIMP, LIMP_NOOLAP
USE YOMTAG   , ONLY : MTAGSLAG
USE YOMMPI   , ONLY : MREALT   ,MINTET
USE YOMMASK  , ONLY : MASK_SL1, MASK_SL2, NFIXSFLD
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
LOGICAL LDINC
REAL_B,INTENT(INOUT) :: PB1A(KASLB1,KFLDSLB)

!     LOCAL:
REAL_B,ALLOCATABLE :: ZSENDBUF(:,:),ZRECVBUF(:,:)

INTEGER_M :: IRECVMAP(0:KSLRPT,KSLPROCS)
INTEGER_M :: ISENDMAP(0:KSLSPT,KSLPROCS)

INTEGER_M :: ISENT    (KSLPROCS)
INTEGER_M :: IRCVD    (KSLPROCS)
INTEGER_M :: ISENDTOT (KSLPROCS)
INTEGER_M :: IRECVTOT (KSLPROCS)
INTEGER_M :: ISENDREQ (KSLPROCS)
INTEGER_M :: IRECVREQ (KSLPROCS)
INTEGER_M :: IRECVLEN (KSLPROCS)
INTEGER_M :: JPOS     (KSLPROCS)
INTEGER_M :: JSEND    (KSLPROCS)
INTEGER_M :: IFIXFLD(2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBEG, IBLK, IBUF, IEND, IERR, ILEN, IPOS,&
             &IPT, IRECVPROC, IRLEN(KSLPROCS), ISENDPROC, &
             &ITAG, J, JFLD, JNUM, IRECV, ITOT,  INUMFIELDS, &
             &JR, JS, INUMSENT, JJ,JM

INTEGER_M :: ISENDCOUNT,IRECVCOUNT
INTEGER_M,ALLOCATABLE :: IPTA(:)

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOMMDBGL, LLDONE, LLEXIST, LLWAIT, LLRECV

IFIXFLD(1)=NFIXSFLD(1)
IFIXFLD(2)=NFIXSFLD(2)
IBUF=KSLMPBUFSZ

!     Mark all processors as having no outstanding receives,
!     nothing sent or received.

JR=0
JS=0
INUMSENT=0
ISENDCOUNT=0
IRECVCOUNT=0
DO J=1,KSLPROCS
  ISENT(J)=0
  IRCVD(J)=0
  ISENDTOT(J)=KSENDPTR(J+1)-KSENDPTR(J)
  IRECVTOT(J)=KRECVPTR(J+1)-KRECVPTR(J)
  IF(ISENDTOT(J) > 0 ) JS=JS+1
  IF(IRECVTOT(J) > 0 ) JR=JR+1
  ISENDCOUNT=MAX(ISENDCOUNT,ISENDTOT(J))
  IRECVCOUNT=MAX(IRECVCOUNT,IRECVTOT(J))
ENDDO

INUMFIELDS=KFLDSLB-IFIXFLD(2)+IFIXFLD(1)-1

ISENDCOUNT=INUMFIELDS*ISENDCOUNT
IRECVCOUNT=INUMFIELDS*IRECVCOUNT
ALLOCATE(IPTA(MAX(ISENDCOUNT,IRECVCOUNT)))


IF(LIMP_NOOLAP)THEN
  IF (JS > 0 ) ALLOCATE (ZSENDBUF(0:ISENDCOUNT,JS))
  IF (JR > 0 ) ALLOCATE (ZRECVBUF(0:IRECVCOUNT,JR))
ELSE
  IF (JS > 0 ) ALLOCATE (ZSENDBUF(0:KSLMPBUFSZ,JS))
  IF (JR > 0 ) ALLOCATE (ZRECVBUF(0:KSLMPBUFSZ,JR))
ENDIF

!     Determine the maximum number of grid columns that can be communicated

IBLK=KSLMPBUFSZ/INUMFIELDS

IF( IBLK <= 0 )THEN
  WRITE(NULOUT,'("SLCOMM2: IBLK <= 0, IBLK=",I6," KSLMPBUFSZ=",I8,&
   &" KFLDSLB=",I6," NCOMBFLEN=",I8)')&
   &IBLK,KSLMPBUFSZ,KFLDSLB,NCOMBFLEN
  CALL ABOR1('SLCOMM2: IBLK <= 0, INCREASE NCOMBFLEN')
ENDIF

LLDONE=.FALSE.

ITAG=MTAGSLAG

LLCOMMDBGL=.FALSE.

IF( LLCOMMDBGL )THEN
  DO J=1,KSLPROCS
    WRITE(NULOUT,'("SLCOMM2: J,KSLCOMM(J),ISENDTOT(J),",&
     &"IRECVTOT(J)=",4I6)')J,KSLCOMM(J),ISENDTOT(J),IRECVTOT(J)
    CALL FLUSH(NULOUT)
  ENDDO
ENDIF

  DO IPT=NASLB1,1,-1

    IF(MASK_SL2(IPT) == 4) THEN

       MASK_SL2(IPT  )=1
       MASK_SL2(IPT+1)=1
       MASK_SL2(IPT+2)=1
       MASK_SL2(IPT+3)=1

     ENDIF

  ENDDO

IF(LIMP_NOOLAP)THEN

IF(LDINC)THEN
  DO J=1,KSLPROCS
    ITOT=0
    IBEG=KSENDPTR(J)
    IEND=KSENDPTR(J+1)-1
    DO JNUM=IBEG,IEND
      IPT=KSLSENDPOS(JNUM)
      ISENDMAP(JNUM-IBEG+1,J)= MASK_SL1(IPT)
      IF(MASK_SL1(IPT) == 1)ITOT=ITOT+1
    ENDDO
    ISENDMAP(0,J)=ITOT
    IF(ISENDMAP(0,J) == 0) ISENDTOT(J)=0
  ENDDO

  DO J=1,KSLPROCS
    ISENDPROC=KSLCOMM(J)
    ILEN=(KSENDPTR(J+1)-KSENDPTR(J))
    CALL MPL_SEND(ISENDMAP(0:ILEN,J),KDEST=NPRCIDS(ISENDPROC),KTAG=ITAG, &
      &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(J), &
      &    CDSTRING='SLCOMM2: LIMP SEND MAP ' )
  ENDDO


    DO J=1,KSLPROCS
      IRECVPROC=KSLCOMM(J)
      ILEN=(KRECVPTR(J+1)-KRECVPTR(J))
      CALL MPL_RECV(IRECVMAP(0:ILEN,J),KSOURCE=NPRCIDS(IRECVPROC),KTAG=ITAG, &
      &    KMP_TYPE=JP_BLOCKING_STANDARD, &
      &    CDSTRING='SLCOMM2: LIMP RECV ' )

      IF(IRECVMAP(0,J) == 0) IRECVTOT(J)=0

    ENDDO

ELSE ! LDINC

  DO J=1,KSLPROCS
    ITOT=0
    ISENDPROC=KSLCOMM(J)
    IBEG=KRECVPTR(J)
    IEND=KRECVPTR(J+1)-1
    DO JNUM=IBEG,IEND
      IPT=KSLRECVPOS(JNUM)
      IRECVMAP(JNUM-IBEG+1,J)= MASK_SL2(IPT)
      IF(MASK_SL2(IPT) == 1)ITOT=ITOT+1
    ENDDO
    IRECVMAP(0,J)=ITOT
    IF(IRECVMAP(0,J) == 0) IRECVTOT(J)=0 
  ENDDO
  DO J=1,KSLPROCS
      ISENDPROC=KSLCOMM(J)
      ILEN=(KRECVPTR(J+1)-KRECVPTR(J))
      CALL MPL_SEND(IRECVMAP(0:ILEN,J),KDEST=NPRCIDS(ISENDPROC),KTAG=ITAG, &
        &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(J), &
        &    CDSTRING='SLCOMM2: LIMP SEND MAP ' )
  ENDDO

    DO J=1,KSLPROCS
      IRECVPROC=KSLCOMM(J)
      ILEN=(KSENDPTR(J+1)-KSENDPTR(J))
      CALL MPL_RECV(ISENDMAP(0:ILEN,J),KSOURCE=NPRCIDS(IRECVPROC),KTAG=ITAG,&
      &    KMP_TYPE=JP_BLOCKING_STANDARD, &
      &    CDSTRING='SLCOMM2: LIMP RECV' )
    ENDDO

    DO J=1,KSLPROCS
      IF(ISENDMAP(0,J) == 0) ISENDTOT(J)=0 
    ENDDO


ENDIF ! LDINC

!     Loop over the number of processors we need to communicate with

ITAG=ITAG+1

  JS=0

!       Pack loop.............................................................

  CALL GSTATS(1117,0)
  DO J=1,KSLPROCS

    IF( ISENDTOT(J) > 0 )THEN
      IRECVPROC=KSLCOMM(J)
      JS=JS+1
      IBEG=KSENDPTR(J)
      IEND=KSENDPTR(J+1)-1

      CALL SL2_PACK

      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM2: SENDING ",I6," TO ",I6,&
         &" ITAG=",I9)')IPOS,IRECVPROC,ITAG
        CALL FLUSH(NULOUT)
      ENDIF
      JPOS(JS)=IPOS
      JSEND(JS)=NPRCIDS(IRECVPROC)

      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM2: SENT ",I9," TO ",I4)')ISENT(J),IRECVPROC
        CALL FLUSH(NULOUT)
      ENDIF

    ENDIF
  ENDDO
  CALL GSTATS(1117,1)

!       Send loop.............................................................

  CALL GSTATS(511,0)
  DO J=1,JS
      CALL MPL_SEND(ZSENDBUF(0:JPOS(J),J),KDEST=JSEND(J),KTAG=ITAG, &
        &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(J), &
        &    CDSTRING='SLCOMM2: LIMP SEND ' )
  ENDDO
  CALL GSTATS(511,1)
  INUMSENT=JS

!       Receive loop.........................................................

  JR=0
  CALL GSTATS(512,0)
  DO J=1,KSLPROCS

    IF( IRECVTOT(J) > 0 )THEN
      ISENDPROC=KSLCOMM(J)
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM2: RECEIVING ",I6," FROM ",I6,&
           &" ITAG=",I9)')ILEN,ISENDPROC,ITAG
          CALL FLUSH(NULOUT)
        ENDIF
        JR=JR+1
  CALL MPL_RECV(ZRECVBUF(0:IRECVCOUNT,JR),KSOURCE=NPRCIDS(ISENDPROC),KTAG=ITAG,&
        &    KMP_TYPE=JP_BLOCKING_STANDARD,KOUNT=IRLEN(J),&
        &    CDSTRING='SLCOMM2: LIMP RECV' )
    ENDIF
  ENDDO

    IF(INUMSENT > 0) THEN
      CALL MPL_WAIT(ZRECVBUF(0:ISENDCOUNT,1),KREQUEST=ISENDREQ(1:INUMSENT), &
      & CDSTRING='SLCOMM2: ERROR IN MPL_WAIT FOR SENDS')
    ENDIF

  CALL GSTATS(512,1)

!     Unpack loop.............................................................
  JR=0
  CALL GSTATS(1118,0)
  DO J=1,KSLPROCS

    IF( IRECVTOT(J) > 0 )THEN
        JR=JR+1
        IBEG=KRECVPTR(J)
        IEND=ZRECVBUF(0,JR)+KRECVPTR(J)-1

        CALL SL2_UNPACK

        IF (IPOS+1 /= IRLEN(J)) THEN
          WRITE(NULOUT,'("SLCOMM2: RECV MESSAGE LENGTH ERROR, ",&
           &"ISENDPROC=",I4," IPOS=",I9," IRLEN=",I9)')&
           &ISENDPROC,IPOS,IRLEN(J)
          CALL ABOR1('SLCOMM2: RECV MESSAGE LENGTH ERROR')
        ENDIF

        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM2: RECEIVED ",I9," FROM ",I4)')&
           &IRCVD(J),ISENDPROC
          CALL FLUSH(NULOUT)
        ENDIF

    ENDIF

  ENDDO
  CALL GSTATS(1118,1)


ELSE ! LIMP_NOOLAP


!     Find krecvmap of points needed on my PE and send 

  IF(LDINC)THEN
  
!  For immediate send/recv, post receives first
  
    IF(LIMP) THEN
      JR=0
      DO J=1,KSLPROCS
        IRECVPROC=KSLCOMM(J)
        ILEN=(KRECVPTR(J+1)-KRECVPTR(J))
        JR=JR+1
        CALL MPL_RECV(IRECVMAP(0:ILEN,J),KSOURCE=NPRCIDS(IRECVPROC),KTAG=ITAG,&
        &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IRECVREQ(JR), &
        &    CDSTRING='SLCOMM2: LIMP RECV' )
    
      ENDDO
    ENDIF
    DO J=1,KSLPROCS
      ITOT=0
      ISENDPROC=KSLCOMM(J)
      IBEG=KSENDPTR(J)
      IEND=KSENDPTR(J+1)-1
      DO JNUM=IBEG,IEND
        IPT=KSLSENDPOS(JNUM)
        ISENDMAP(JNUM-IBEG+1,J)= MASK_SL1(IPT)
        IF(MASK_SL1(IPT) == 1)ITOT=ITOT+1
      ENDDO
  
      ILEN=(KSENDPTR(J+1)-KSENDPTR(J))
  
      ISENDMAP(0,J)=ITOT
      IF(ISENDMAP(0,J) == 0) ISENDTOT(J)=0
  
      IF(LIMP) THEN
        CALL MPL_SEND(ISENDMAP(0:ILEN,J),KDEST=NPRCIDS(ISENDPROC),KTAG=ITAG, &
          &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(J), &
          &    CDSTRING='SLCOMM2: LIMP SEND MAP ' )
      ELSE
        CALL MPL_SEND(ISENDMAP(0:ILEN,J),KDEST=NPRCIDS(ISENDPROC), &
       &    KTAG=ITAG,CDSTRING='SLCOMM2: SEND MAP ' )
      ENDIF
    ENDDO
  
!     Receive ksendmap
  
    IF(LIMP) THEN
  
      CALL MPL_WAIT(ISENDMAP(:,1),KREQUEST=ISENDREQ(1:KSLPROCS), &
      & CDSTRING='SLCOMM2: ERROR IN MPL_WAIT FOR MAP')
      CALL MPL_WAIT(IRECVMAP(:,1),KREQUEST=IRECVREQ(1:KSLPROCS), &
      & CDSTRING='SLCOMM2: ERROR IN MPL_WAIT FOR MAP')
  
      DO J=1,KSLPROCS
        IF(IRECVMAP(0,J) == 0) IRECVTOT(J)=0
      ENDDO
  
    ELSE
  
      DO J=1,KSLPROCS
        IRECVPROC=KSLCOMM(J)
        ILEN=(KRECVPTR(J+1)-KRECVPTR(J))
        CALL MPL_RECV(IRECVMAP(0:ILEN,J),KSOURCE=NPRCIDS(IRECVPROC), &
       &         KTAG=ITAG,KOUNT=IRLEN(J),CDSTRING='SLCOMM2: RECV MAP ' )
  
        IF(IRECVMAP(0,J) == 0) IRECVTOT(J)=0
  
      ENDDO
  
    ENDIF
  
  ELSE ! LDINC
  
!  For immediate send/recv, post receives first
  
    IF(LIMP) THEN
      JR=0
      DO J=1,KSLPROCS
        IRECVPROC=KSLCOMM(J)
        ILEN=(KSENDPTR(J+1)-KSENDPTR(J))
        JR=JR+1
        CALL MPL_RECV(ISENDMAP(0:ILEN,J),KSOURCE=NPRCIDS(IRECVPROC),KTAG=ITAG,&
        &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IRECVREQ(JR), &
        &    CDSTRING='SLCOMM2: LIMP RECV' )
    
      ENDDO
    ENDIF
    
    DO J=1,KSLPROCS
      ITOT=0
      ISENDPROC=KSLCOMM(J)
      IBEG=KRECVPTR(J)
      IEND=KRECVPTR(J+1)-1
      DO JNUM=IBEG,IEND
        IPT=KSLRECVPOS(JNUM)
        IRECVMAP(JNUM-IBEG+1,J)= MASK_SL2(IPT)
        IF(MASK_SL2(IPT) == 1)ITOT=ITOT+1
      ENDDO
  
      IRECVMAP(0,J)=ITOT
      IF(IRECVMAP(0,J) == 0) IRECVTOT(J)=0 
  
      ILEN=(KRECVPTR(J+1)-KRECVPTR(J))
      IF(LIMP) THEN
        CALL MPL_SEND(IRECVMAP(0:ILEN,J),KDEST=NPRCIDS(ISENDPROC),KTAG=ITAG, &
          &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(J), &
          &    CDSTRING='SLCOMM2: LIMP SEND MAP ' )
      ELSE
        CALL MPL_SEND(IRECVMAP(0:ILEN,J),KDEST=NPRCIDS(ISENDPROC), &
       &    KTAG=ITAG,CDSTRING='SLCOMM2: SEND MAP ' )
      ENDIF
    ENDDO
  
!     Receive ksendmap 
  
    IF(LIMP) THEN
  
      CALL MPL_WAIT(ISENDMAP(:,1),KREQUEST=ISENDREQ(1:KSLPROCS), &
      & CDSTRING='SLCOMM2: ERROR IN MPL_WAIT FOR MAP')
      CALL MPL_WAIT(IRECVMAP(:,1),KREQUEST=IRECVREQ(1:KSLPROCS), &
      & CDSTRING='SLCOMM2: ERROR IN MPL_WAIT FOR MAP')
  
      DO J=1,KSLPROCS
        IF(ISENDMAP(0,J) == 0) ISENDTOT(J)=0 
      ENDDO
  
    ELSE
  
      DO J=1,KSLPROCS
        IRECVPROC=KSLCOMM(J)
        ILEN=(KSENDPTR(J+1)-KSENDPTR(J))
        CALL MPL_RECV(ISENDMAP(0:ILEN,J),KSOURCE=NPRCIDS(IRECVPROC), &
       &         KTAG=ITAG,KOUNT=IRLEN(J),CDSTRING='SLCOMM2: RECV MAP ' )
  
        IF(ISENDMAP(0,J) == 0) ISENDTOT(J)=0 
  
      ENDDO
  
    ENDIF
  
  ENDIF ! LDINC
  
!     Loop over the number of processors we need to communicate with
  
  IBUF=KSLMPBUFSZ
  ITAG=ITAG+1
  
  DO WHILE( .NOT.LLDONE )
  
    LLDONE=.TRUE.
  
!  For immediate send/recv, post receives first
  
    JR=0
    JS=0
    IF(LIMP) THEN
  
      DO J=1,KSLPROCS
  
        IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
          JR=JR+1
          ISENDPROC=KSLCOMM(J)
          CALL MPL_RECV(ZRECVBUF(0:IBUF,JR),KSOURCE=NPRCIDS(ISENDPROC),KTAG=ITAG,&
          &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IRECVREQ(JR), &
          &    CDSTRING='SLCOMM2: LIMP RECV' )
        ENDIF
  
      ENDDO
  
    ENDIF
  
!       Send loop.............................................................
  
    DO J=1,KSLPROCS
  
!         Check if there is no outstanding receive, and we have data to send
  
      IF( ISENDTOT(J)-ISENT(J) > 0 )THEN
  
        JS=JS+1
        LLDONE=.FALSE.
        IRECVPROC=KSLCOMM(J)
  
        IBEG=KSENDPTR(J)+ISENT(J)
        IEND=KSENDPTR(J+1)-1
  
        CALL SL2_PACK
        IEND=JNUM-1
        ZSENDBUF(0,JS)=IEND-KSENDPTR(J)+1

        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM2: SENDING ",I6," TO ",I6,&
           &" ITAG=",I9)')IPOS,IRECVPROC,ITAG
          CALL FLUSH(NULOUT)
        ENDIF
        JPOS(JS)=IPOS
        JSEND(JS)=NPRCIDS(IRECVPROC)
  
        ISENT(J)=IEND-IBEG+1+ISENT(J)
  
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM2: SENT ",I9," TO ",I4)')ISENT(J),IRECVPROC
          CALL FLUSH(NULOUT)
        ENDIF
  
      ENDIF
    ENDDO
  
    DO J=1,JS
      IF(LIMP) THEN
        CALL MPL_SEND(ZSENDBUF(0:JPOS(J),J),KDEST=JSEND(J),KTAG=ITAG, &
          &    KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(J), &
          &    CDSTRING='SLCOMM2: LIMP SEND ' )
      ELSE
        CALL MPL_SEND(ZSENDBUF(0:JPOS(J),J),KDEST=JSEND(J),KTAG=ITAG, &
          &    CDSTRING='SLCOMM2: DATA SEND ' )
      ENDIF
    ENDDO
    INUMSENT=JS
  
!       Receive loop.........................................................
  
!         Check if there is data to receive
  
    LLRECV=.FALSE.
    DO J=1,KSLPROCS
      IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
        LLRECV=.TRUE.
        LLDONE=.FALSE.
      ENDIF
    ENDDO
  
    JR=0
    DO J=1,KSLPROCS
  
      IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
  
        ISENDPROC=KSLCOMM(J)
  
        IBEG=KRECVPTR(J)+IRCVD(J)
  
        IBUF=KSLMPBUFSZ
  
          IF( LLCOMMDBGL )THEN
            WRITE(NULOUT,'("SLCOMM2: RECEIVING ",I6," FROM ",I6,&
             &" ITAG=",I9)')ILEN,ISENDPROC,ITAG
            CALL FLUSH(NULOUT)
          ENDIF
  
          JR=JR+1
          IF(LIMP) THEN
            CALL MPL_WAIT(ZRECVBUF(0:IBUF,JR),KREQUEST=IRECVREQ(JR), &
              & KCOUNT=IRLEN(J),CDSTRING='SLCOMM2: LIMP WAITS ' )
          ELSE
            CALL MPL_RECV(ZRECVBUF(0:IBUF,JR),KSOURCE=NPRCIDS(ISENDPROC), &
             & KTAG=ITAG,KOUNT=IRLEN(J),CDSTRING='SLCOMM2:' )
          ENDIF
  
          IEND=ZRECVBUF(0,JR)+KRECVPTR(J)-1
  
          CALL SL2_UNPACK
  
          IF (IPOS+1 /= IRLEN(J)) THEN
            WRITE(NULOUT,'("SLCOMM2: RECV MESSAGE LENGTH ERROR, ",&
             &"ISENDPROC=",I4," IPOS=",I9," IRLEN=",I9)')&
             &ISENDPROC,IPOS,IRLEN(J)
            CALL ABOR1('SLCOMM2: RECV MESSAGE LENGTH ERROR')
          ENDIF
  
          IRCVD(J)=IEND-IBEG+1+IRCVD(J)
  
          IF( LLCOMMDBGL )THEN
            WRITE(NULOUT,'("SLCOMM2: RECEIVED ",I9," FROM ",I4)')&
             &IRCVD(J),ISENDPROC
            CALL FLUSH(NULOUT)
          ENDIF
  
      ENDIF
  
    ENDDO
  
    IF(LIMP) THEN
      IF(INUMSENT > 0) THEN
        CALL MPL_WAIT(ZRECVBUF(0:IBUF,1),KREQUEST=ISENDREQ(1:INUMSENT), &
        & CDSTRING='SLCOMM2: ERROR IN MPL_WAIT FOR SENDS')
      ENDIF
    ENDIF
  
  
  ENDDO
  
!     Perform barrier synchronisation to guarantee all processors have
!     completed communication
  
  IF( NPROC > 1 )THEN
    CALL MPL_BARRIER(CDSTRING='SLCOMM2:')
  ENDIF

ENDIF ! LIMP_NOOLAP

IF (ALLOCATED(ZSENDBUF)) DEALLOCATE (ZSENDBUF)
IF (ALLOCATED(ZRECVBUF)) DEALLOCATE (ZRECVBUF)
IF (ALLOCATED(IPTA))     DEALLOCATE (IPTA)

RETURN
CONTAINS

SUBROUTINE SL2_PACK

IF(LIMP_NOOLAP)THEN
  JM=0
  DO JNUM=IBEG,IEND
    IF(ISENDMAP((JNUM-KSENDPTR(J)+1),J).eq.1)THEN
      JM=JM+1
      IPTA(JM)=KSLSENDPOS(JNUM)
    ENDIF
  ENDDO
!$OMP PARALLEL DO PRIVATE(JFLD,JJ,IPOS)
  DO JFLD=1,IFIXFLD(1)-1
    DO JJ=1,JM
      IPOS=(JFLD-1)*JM+JJ
      ZSENDBUF(IPOS,JS)=PB1A(IPTA(JJ),JFLD)
    ENDDO
  ENDDO
!$OMP PARALLEL DO PRIVATE(JFLD,JJ,IPOS)
  DO JFLD=IFIXFLD(2)+1,KFLDSLB
    DO JJ=1,JM
      IPOS=(JFLD-IFIXFLD(2)+IFIXFLD(1)-2)*JM+JJ
      ZSENDBUF(IPOS,JS)=PB1A(IPTA(JJ),JFLD)
    ENDDO
  ENDDO
  IPOS=(KFLDSLB-IFIXFLD(2)+IFIXFLD(1)-1)*JM
ELSE
  IPOS=0
  
  DO JNUM=IBEG,IEND
    IF(IPOS+INUMFIELDS .GT. KSLMPBUFSZ) EXIT
    IPT=KSLSENDPOS(JNUM)
    IF(ISENDMAP((JNUM-KSENDPTR(J)+1),J).eq.1)THEN
      DO JFLD=1,IFIXFLD(1)-1
        IPOS=IPOS+1
        ZSENDBUF(IPOS,JS)=PB1A(IPT,JFLD)
      ENDDO
      DO JFLD=IFIXFLD(2)+1,KFLDSLB
        IPOS=IPOS+1
        ZSENDBUF(IPOS,JS)=PB1A(IPT,JFLD)
      ENDDO
    ENDIF
  
  ENDDO
ENDIF

ZSENDBUF(0,JS)=IEND-KSENDPTR(J)+1

IF( .NOT.LIMP_NOOLAP.AND.(IPOS > IBLK*INUMFIELDS) )THEN
  WRITE(NULOUT,'("SLCOMM2: SEND BUFFER SIZE INTERNAL &
   &ERROR, ",&
   &" IPOS=",I9," IBLK=",I6," KFLDSLB=",I6)')&
   &IPOS,IBLK,KFLDSLB
  CALL ABOR1('SLCOMM2: SEND BUFFER SIZE INTERNAL ERROR')
ENDIF
END SUBROUTINE SL2_PACK

SUBROUTINE SL2_UNPACK

!             Extract communication buffer data and place in right position 
!             of PB1A.
!             Polar mimics are handled by the routine slextpol.F

IF(LIMP_NOOLAP)THEN
  JM=0
  DO JNUM=IBEG,IEND
    IF(IRECVMAP(JNUM-KRECVPTR(J)+1,J).eq.1)THEN
      JM=JM+1
      IPTA(JM)=KSLRECVPOS(JNUM)
    ENDIF
  ENDDO
  IF( LDINC )THEN
!$OMP PARALLEL DO PRIVATE(JFLD,JJ,IPOS)
    DO JFLD=1,IFIXFLD(1)-1
      DO JJ=1,JM
        IPOS=(JFLD-1)*JM+JJ
        PB1A(IPTA(JJ),JFLD)=PB1A(IPTA(JJ),JFLD)+ZRECVBUF(IPOS,JR)
      ENDDO
    ENDDO
!$OMP PARALLEL DO PRIVATE(JFLD,JJ,IPOS)
    DO JFLD=IFIXFLD(2)+1,KFLDSLB
      DO JJ=1,JM
        IPOS=(JFLD-IFIXFLD(2)+IFIXFLD(1)-2)*JM+JJ
        PB1A(IPTA(JJ),JFLD)=PB1A(IPTA(JJ),JFLD)+ZRECVBUF(IPOS,JR)
      ENDDO
    ENDDO
  ELSE
!$OMP PARALLEL DO PRIVATE(JFLD,JJ,IPOS)
    DO JFLD=1,IFIXFLD(1)-1
      DO JJ=1,JM
        IPOS=(JFLD-1)*JM+JJ
        PB1A(IPTA(JJ),JFLD)=ZRECVBUF(IPOS,JR)
      ENDDO
    ENDDO
!$OMP PARALLEL DO PRIVATE(JFLD,JJ,IPOS)
    DO JFLD=IFIXFLD(2)+1,KFLDSLB
      DO JJ=1,JM
        IPOS=(IFIXFLD(1)-1+(JFLD-(IFIXFLD(2)+1)))*JM+JJ
        PB1A(IPTA(JJ),JFLD)=ZRECVBUF(IPOS,JR)
      ENDDO
    ENDDO
  ENDIF
  IPOS=(KFLDSLB-IFIXFLD(2)+IFIXFLD(1)-1)*JM
ELSE
  IPOS=0
  IF(LDINC)THEN
    DO JNUM=IBEG,IEND
      IPT=KSLRECVPOS(JNUM)
      IF(IRECVMAP(JNUM-KRECVPTR(J)+1,J).eq.1)THEN
        DO JFLD=1,IFIXFLD(1)-1
          IPOS=IPOS+1
          PB1A(IPT,JFLD)=PB1A(IPT,JFLD)+ZRECVBUF(IPOS,JR)
        ENDDO
        DO JFLD=IFIXFLD(2)+1,KFLDSLB
         IPOS=IPOS+1
         PB1A(IPT,JFLD)=PB1A(IPT,JFLD)+ZRECVBUF(IPOS,JR)
       ENDDO
      ENDIF
    ENDDO
  ELSE
    DO JNUM=IBEG,IEND
      IPT=KSLRECVPOS(JNUM)
      IF(IRECVMAP(JNUM-KRECVPTR(J)+1,J).eq.1)THEN
        DO JFLD=1,IFIXFLD(1)-1
          IPOS=IPOS+1
          PB1A(IPT,JFLD)=ZRECVBUF(IPOS,JR)
        ENDDO
        DO JFLD=IFIXFLD(2)+1,KFLDSLB
          IPOS=IPOS+1
          PB1A(IPT,JFLD)=ZRECVBUF(IPOS,JR)
        ENDDO
      ENDIF
    ENDDO
  ENDIF
ENDIF


END SUBROUTINE SL2_UNPACK

END SUBROUTINE SLCOMM2

