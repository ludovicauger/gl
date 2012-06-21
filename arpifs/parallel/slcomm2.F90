SUBROUTINE SLCOMM2(KSLWIDE,KASLB1,KSLPROCS,KSLMPBUFSZ,KSLRPT,&
 &KSLSPT,KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM,&
 &KFLDSLB,PB1A)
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
!          KFIXFLD        - description of 'fixed' fields.
!        INPUT/OUTPUT:
!          PB1A           - interpolation buffer.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!       Copy of SLCOMM for 'on demand' Semi-Lagrangian Communications

!     Externals.
!     ----------
!        MPE_BARRIER, MPE_PROBE, MPE_SEND, MPE_RECV  - Communication Interface
!        Is called by SCAN2MDM, SCAN2MTL, CPCLIMO, CPCLIMI, FPMODPREC


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Deborah Salmond

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,LFAST
USE YOMDIM   , ONLY : NDGSAL   ,NDGENL   ,NFLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,NCOMBFLEN, NASLB1, MYPROC
USE YOMTAG   , ONLY : MTAGSLAG
USE YOMMPI   , ONLY : MREALT   ,MINTET
USE YOMMASK  , ONLY : MASK_SL1 ,MASK_SL2, TOTAL_COMMS_SL , &
       &              NFIXSFLD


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

!     LOCAL:
REAL_B :: ZSENDBUF(0:KSLMPBUFSZ)

INTEGER_M :: KRECVMAP(0:KSLRPT,KSLPROCS)
INTEGER_M :: KSENDMAP(0:KSLSPT,KSLPROCS)

LOGICAL LLWAITRECV(KSLPROCS)
INTEGER_M :: ISENT    (KSLPROCS)
INTEGER_M :: IRCVD    (KSLPROCS)
INTEGER_M :: ISENDTOT (KSLPROCS)
INTEGER_M :: IRECVTOT (KSLPROCS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBEG, IBLK, IBUF, IEND, IERR, ILEN, IPOS,&
             &IPT, IRECVPROC, IRLEN, IRSEND, IRTYPE, ISENDPROC, &
             &ITAG, J, JFLD, JNUM, IRECV, ITOT,  INUMFIELDS
INTEGER_M :: KFIXFLD(2)

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOMMDBGL, LLDONE, LLEXIST, LLWAIT, LLRECV


  KFIXFLD(1)=NFIXSFLD(1)
  KFIXFLD(2)=NFIXSFLD(2)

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

INUMFIELDS=KFLDSLB-KFIXFLD(2)+KFIXFLD(1)-1

IBLK=KSLMPBUFSZ/INUMFIELDS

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

  DO IPT=NASLB1,1,-1

    IF(MASK_SL2(IPT) == 4) THEN

       MASK_SL2(IPT  )=1
       MASK_SL2(IPT+1)=1
       MASK_SL2(IPT+2)=1
       MASK_SL2(IPT+3)=1

     ENDIF

  ENDDO


  DO IPT=1,NASLB1
    IF(MASK_SL1(IPT) == 1) THEN
       MASK_SL2(IPT  )=0
    ENDIF
  ENDDO

!     Find krecvmap of points needed on my PE and send 

  DO J=1,KSLPROCS
    ITOT=0
    ISENDPROC=KSLCOMM(J)
    IBEG=KRECVPTR(J)
    IEND=KRECVPTR(J+1)-1
    DO JNUM=IBEG,IEND
      IPT=KSLRECVPOS(JNUM)
      KRECVMAP(JNUM-IBEG+1,J)= MASK_SL2(IPT)
      IF(MASK_SL2(IPT) == 1)ITOT=ITOT+1
    ENDDO

    TOTAL_COMMS_SL=TOTAL_COMMS_SL+ITOT
    KRECVMAP(0,J)=ITOT
    IF(KRECVMAP(0,J) == 0) IRECVTOT(J)=0 

    ILEN=(KRECVPTR(J+1)-KRECVPTR(J))+1
      CALL MPE_SEND(KRECVMAP(0,J),ILEN,MINTET,NPRCIDS(ISENDPROC), &
     & ITAG,0,0,0,IERR)
  ENDDO

  DO IPT=1,NASLB1
  MASK_SL1(IPT)=MAX(MASK_SL2(IPT),MASK_SL1(IPT))
  MASK_SL2(IPT)=0
  ENDDO

!     Receive ksendmap 

  DO J=1,KSLPROCS
    IRECVPROC=KSLCOMM(J)
    ILEN=(KSENDPTR(J+1)-KSENDPTR(J))+1
       CALL MPE_RECV(KSENDMAP(0,J),ILEN,MINTET,NPRCIDS(IRECVPROC),&
     & ITAG,0,0,0,IRLEN,IRSEND,IRTYPE,IERR)

    IF(KSENDMAP(0,J) == 0) ISENDTOT(J)=0 

  ENDDO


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
        IF(KSENDMAP((JNUM-KSENDPTR(J)+1),J).eq.1)THEN
          DO JFLD=1,KFIXFLD(1)-1
            IPOS=IPOS+1
            ZSENDBUF(IPOS)=PB1A(IPT,JFLD)
          ENDDO
          DO JFLD=KFIXFLD(2)+1,KFLDSLB
            IPOS=IPOS+1
            ZSENDBUF(IPOS)=PB1A(IPT,JFLD)
          ENDDO
        ENDIF

      ENDDO

      IEND=JNUM-1
      ZSENDBUF(0)=IEND-KSENDPTR(J)+1

      IF( IPOS > IBLK*INUMFIELDS )THEN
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
      CALL MPE_SEND(ZSENDBUF,IPOS+1,MREALT,NPRCIDS(IRECVPROC),ITAG,0,0,0,IERR)

      IF( IERR < 0 )THEN
        CALL ABOR1('SLCOMM: ERROR IN MPE_SEND')
      ENDIF

      ISENT(J)=IEND-IBEG+1+ISENT(J)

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

      IF( LLEXIST )THEN

      IBEG=KRECVPTR(J)+IRCVD(J)

      IBUF=KSLMPBUFSZ

        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM: RECEIVING ",I6," FROM ",I6,&
           &" ITAG=",I9)')ILEN,ISENDPROC,ITAG
          CALL FLUSH(NULOUT)
        ENDIF

        CALL MPE_RECV(ZSENDBUF,IBUF+1,MREALT,NPRCIDS(ISENDPROC),&
         &ITAG,0,0,0,IRLEN,IRSEND,IRTYPE,IERR)

        IEND=ZSENDBUF(0)+KRECVPTR(J)-1

        IF( IERR < 0 )THEN
          WRITE(NULOUT,'("SLCOMM: ERROR in MPE_RECV, ISENDPROC=",&
           &I4," IBUF=",I9," IRLEN=",I9," IERR=",I6)')&
           &ISENDPROC,IBUF,IRLEN,IERR
          CALL ABOR1('SLCOMM: ERROR in MPE_RECV')
        ENDIF


!             Extract communication buffer data and place in right position 
!             of PB1A.
!             Polar mimics are handled by the routine slextpol.F

        IPOS=0
        DO JNUM=IBEG,IEND
          IPT=KSLRECVPOS(JNUM)
          IF(KRECVMAP(JNUM-KRECVPTR(J)+1,J).eq.1)THEN
            DO JFLD=1,KFIXFLD(1)-1
              IPOS=IPOS+1
              PB1A(IPT,JFLD)=ZSENDBUF(IPOS)
            ENDDO
            DO JFLD=KFIXFLD(2)+1,KFLDSLB
              IPOS=IPOS+1
              PB1A(IPT,JFLD)=ZSENDBUF(IPOS)
            ENDDO
          ENDIF
        ENDDO

        IF (IPOS+1 /= IRLEN) THEN
          WRITE(NULOUT,'("SLCOMM: RECV MESSAGE LENGTH ERROR, ",&
           &"ISENDPROC=",I4," IPOS=",I9," IRLEN=",I9)')&
           &ISENDPROC,IPOS,IRLEN
          CALL ABOR1('SLCOMM: RECV MESSAGE LENGTH ERROR')
        ENDIF

        IRCVD(J)=IEND-IBEG+1+IRCVD(J)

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
END SUBROUTINE SLCOMM2
