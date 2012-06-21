SUBROUTINE SLCOMM1(KSLWIDE,KASLB1,KSLPROCS,KSLMPBUFSZ,KSLRPT,&
 &KSLSPT,KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM,&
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
!          IFIXFLD        - description of 'fixed' fields.
!                           These are always sent for all levels.
!                           IFIXFLD(1)=index into interpolation buffer for the
!                                      first fixed field
!                           IFIXFLD(2)=index into interpolation buffer for the
!                                      last level of the last fixed field
!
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
!        =99-09-29= D.Dent & Deborah Salmond. 'On demand' communications
!     ------------------------------------------------------------------
#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,LFAST
USE YOMDIM   , ONLY : NDGSAL   ,NDGENL   
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,NCOMBFLEN, NASLB1, MYPROC
USE YOMTAG   , ONLY : MTAGSLAG
USE YOMMPI   , ONLY : MREALT   ,MINTET
USE YOMMASK  , ONLY : MASK_SL1 ,MASK_SL2, TOTAL_COMMS_SL, &
       &              NFIXSFLD, LSLONDEM_ACTIVE
USE YOMGEM   , ONLY : NGPTOT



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
REAL_B,INTENT(INOUT) :: PB1A(KASLB1,KFLDSLB)
LOGICAL :: LDINC

!     LOCAL:
REAL_B :: ZSENDBUF(0:KSLMPBUFSZ)

LOGICAL LLWAITRECV(KSLPROCS)
INTEGER_M :: ISENT    (KSLPROCS)
INTEGER_M :: IRCVD    (KSLPROCS)
INTEGER_M :: ISENDTOT (KSLPROCS)
INTEGER_M :: IRECVTOT (KSLPROCS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBEG, IBLK, IBUF, IEND, IERR, IPOS,&
             &IPT, IRECVPROC, IRLEN, IRSEND, IRTYPE, ISENDPROC, &
             &ITAG, J, JFLD, JNUM, IRECV, ITOT,  INUMFIELDS
INTEGER_M :: IFIXFLD(2)

INTEGER_M :: ISLCOMM_TOT,ISLCOMM2_TOT,ISLCOMM_ORIG

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOMMDBGL, LLDONE, LLEXIST, LLWAIT, LLRECV

IF(LSLONDEM_ACTIVE)THEN
  IFIXFLD(1)=NFIXSFLD(1)
  IFIXFLD(2)=NFIXSFLD(2)
ELSE
  IFIXFLD(1)=1
  IFIXFLD(2)=KFLDSLB
ENDIF

IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)THEN

! MASKS FOR SLCOMM2
  IF(.NOT.ALLOCATED(MASK_SL1)) THEN
    ALLOCATE(MASK_SL1(NASLB1))
    TOTAL_COMMS_SL=0
  ENDIF
  
  IF(.NOT.ALLOCATED(MASK_SL2)) ALLOCATE(MASK_SL2(NASLB1))
  
  DO IPT=1,NASLB1
    MASK_SL1(IPT)=0
    MASK_SL2(IPT)=0
  ENDDO
  
  
  ISLCOMM_TOT=(NASLB1-NGPTOT)*(IFIXFLD(2)-IFIXFLD(1)+1)
  WRITE(NULOUT,*)'COMMS in SLCOMM1: ',ISLCOMM_TOT
  ISLCOMM2_TOT=TOTAL_COMMS_SL*(KFLDSLB-IFIXFLD(2)+IFIXFLD(1)-1)
  ISLCOMM_ORIG=(NASLB1-NGPTOT)*(KFLDSLB-IFIXFLD(2)+IFIXFLD(1)-1)
  WRITE(NULOUT,*)'COMMS in SLCOMM2: ACTUAL COMMS = ',&
    &         ISLCOMM2_TOT,' TOTAL HALO= ',ISLCOMM_ORIG
  TOTAL_COMMS_SL=0
  
ENDIF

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

INUMFIELDS=IFIXFLD(2)-IFIXFLD(1)+1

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


!     Loop over the number of processors we need to communicate with

DO WHILE( .NOT.LLDONE )

  LLDONE=.TRUE.


!       Send loop.............................................................

  DO J=1,KSLPROCS

!         Check if there is no outstanding receive, and we have data to send

    IF( .NOT.LLWAITRECV(J).AND.ISENDTOT(J)-ISENT(J) > 0 )THEN

      LLDONE=.FALSE.
      IRECVPROC=KSLCOMM(J)

      IBEG=KSENDPTR(J)+ISENT(J)

      IPOS=0

      DO JNUM=IBEG,KSENDPTR(J+1)-1

        IF(IPOS+INUMFIELDS .GT. KSLMPBUFSZ) EXIT

        IPT=KSLSENDPOS(JNUM)
          DO JFLD=IFIXFLD(1),IFIXFLD(2)
            IPOS=IPOS+1
            ZSENDBUF(IPOS)=PB1A(IPT,JFLD)
          ENDDO

      ENDDO

      IEND=JNUM-1
      ZSENDBUF(0)=IEND-KSENDPTR(J)+1

      IF( IPOS > IBLK*INUMFIELDS )THEN
        WRITE(NULOUT,'("SLCOMM1: SEND BUFFER SIZE INTERNAL &
         &ERROR, ",&
         &" IPOS=",I9," IBLK=",I6," KFLDSLB=",I6)')&
         &IPOS,IBLK,KFLDSLB
        CALL ABOR1('SLCOMM1: SEND BUFFER SIZE INTERNAL ERROR')
      ENDIF

      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM1: SENDING ",I6," TO ",I6,&
         &" ITAG=",I9)')IPOS,IRECVPROC,ITAG
        CALL FLUSH(NULOUT)
      ENDIF
      CALL MPE_SEND(ZSENDBUF,IPOS+1,MREALT,NPRCIDS(IRECVPROC),ITAG,0,0,0,IERR)

      IF( IERR < 0 )THEN
        CALL ABOR1('SLCOMM1: ERROR IN MPE_SEND')
      ENDIF

      ISENT(J)=IEND-IBEG+1+ISENT(J)

      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM1: SENT ",I9," TO ",I4)')ISENT(J),IRECVPROC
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
      CALL ABOR1('SLCOMM1: ERROR IN MPE_PROBE WAIT=T')
    ENDIF

  ENDIF

! A message should now be ready to be received

  DO J=1,KSLPROCS

    IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN

      ISENDPROC=KSLCOMM(J)
      LLWAIT=.FALSE.
      CALL MPE_PROBE(NPRCIDS(ISENDPROC),ITAG,0,LLWAIT,LLEXIST,IERR)
      IF( IERR < 0 )THEN
        CALL ABOR1('SLCOMM1: ERROR IN MPE_PROBE WAIT=F')
      ENDIF

      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM1: PROBED ",I4," MSG EXISTS=",L1)')&
         &ISENDPROC,LLEXIST
        CALL FLUSH(NULOUT)
      ENDIF

! For the adjoint model we must perform increments in a fixed order so
! we have to wait on a receive even though a message is not ready

      LLEXIST=LLEXIST .OR. LDINC

      IF( LLEXIST )THEN

      IBEG=KRECVPTR(J)+IRCVD(J)

      IBUF=KSLMPBUFSZ

        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM1: RECEIVING FROM ",I6,&
           &" ITAG=",I9)')ISENDPROC,ITAG
          CALL FLUSH(NULOUT)
        ENDIF

        CALL MPE_RECV(ZSENDBUF,IBUF+1,MREALT,NPRCIDS(ISENDPROC),&
         &ITAG,0,0,0,IRLEN,IRSEND,IRTYPE,IERR)

        IEND=ZSENDBUF(0)+KRECVPTR(J)-1

        IF( IERR < 0 )THEN
          WRITE(NULOUT,'("SLCOMM1: ERROR in MPE_RECV, ISENDPROC=",&
           &I4," IBUF=",I9," IRLEN=",I9," IERR=",I6)')&
           &ISENDPROC,IBUF,IRLEN,IERR
          CALL ABOR1('SLCOMM1: ERROR in MPE_RECV')
        ENDIF


!             Extract communication buffer data and place in right position 
!             of PB1A.
!             Polar mimics are handled by the routine slextpol.F

        IPOS=0
        IF( LDINC )THEN
          DO JNUM=IBEG,IEND
            IPT=KSLRECVPOS(JNUM)
            DO JFLD=IFIXFLD(1),IFIXFLD(2)
              IPOS=IPOS+1
              PB1A(IPT,JFLD)=PB1A(IPT,JFLD)+ZSENDBUF(IPOS)
            ENDDO
          ENDDO
        ELSE
          DO JNUM=IBEG,IEND
            IPT=KSLRECVPOS(JNUM)
            DO JFLD=IFIXFLD(1),IFIXFLD(2)
              IPOS=IPOS+1
              PB1A(IPT,JFLD)=ZSENDBUF(IPOS)
            ENDDO
          ENDDO
        ENDIF

        IF (IPOS+1 /= IRLEN) THEN
          WRITE(NULOUT,'("SLCOMM1: RECV MESSAGE LENGTH ERROR, ",&
           &"ISENDPROC=",I4," IPOS=",I9," IRLEN=",I9)')&
           &ISENDPROC,IPOS,IRLEN
          CALL ABOR1('SLCOMM1: RECV MESSAGE LENGTH ERROR')
        ENDIF

        IRCVD(J)=IEND-IBEG+1+IRCVD(J)

        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM1: RECEIVED ",I9," FROM ",I4)')&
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
    CALL ABOR1('SLCOMM1: ERROR IN MPE_BARRIER')
  ENDIF
ENDIF

RETURN
END SUBROUTINE SLCOMM1
