SUBROUTINE SLCOMM1(KSLWIDE,KASLB1,KSLPROCS,KSLMPBUFSZ,KSLRPT,&
 & KSLSPT,KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM,&
 & KFIXFLD,KMASK1,KMASK2,&
 & KFLDSLB,LDINC,PB1A)  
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
!         03-01-07  Deborah Salmond  Tidy up
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        G.Mozdzynski  10-Nov-2005 Optimised OpenMP parallelisation
!     ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,NCOMBFLEN, LIMP, LIMP_NOOLAP
USE YOMTAG   , ONLY : MTAGSLAG
USE YOMGSTATS, ONLY : LBARRIER_STATS
USE MPL_MODULE

IMPLICIT NONE

!     DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLPROCS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLRPT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLSPT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB 
INTEGER(KIND=JPIM)               :: KSLWIDE ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLMPBUFSZ 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLSENDPOS(KSLSPT) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLRECVPOS(KSLRPT) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENDPTR(KSLPROCS+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRECVPTR(KSLPROCS+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLCOMM(KSLPROCS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIXFLD(2) 
INTEGER(KIND=JPIM)               :: KMASK1(KASLB1+4) ! Argument NOT used
INTEGER(KIND=JPIM)               :: KMASK2(KASLB1+4) ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDINC 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1A(KASLB1,KFLDSLB) 
REAL(KIND=JPRB),ALLOCATABLE :: ZSENDBUF(:),ZRECVBUF(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSENDBF(:),ZRECVBF(:)

INTEGER(KIND=JPIM) :: ISENT    (KSLPROCS)
INTEGER(KIND=JPIM) :: IRCVD    (KSLPROCS)
INTEGER(KIND=JPIM) :: ISENDTOT (KSLPROCS)
INTEGER(KIND=JPIM) :: IRECVTOT (KSLPROCS)
INTEGER(KIND=JPIM) :: ISENDREQ (KSLPROCS)
INTEGER(KIND=JPIM) :: JPOS     (KSLPROCS)
INTEGER(KIND=JPIM) :: JSEND    (KSLPROCS)
INTEGER(KIND=JPIM) :: ISEND_POS(KSLPROCS)
INTEGER(KIND=JPIM) :: IRECV_POS(KSLPROCS)
INTEGER(KIND=JPIM) :: IFIXFLD(2)

INTEGER(KIND=JPIM) :: IBEG, IBLK, IBUF, IEND, ILEN, IPOS,&
 & IPT, IRECVPROC, IRLEN(KSLPROCS), ISENDPROC, &
 & ITAG, J, JJ, JFLD, JNUM,  INUMFIELDS, &
 & JR, JS, INUMSENT, I_KPOS  

INTEGER(KIND=JPIM) :: ISENDCOUNT,IRECVCOUNT

LOGICAL :: LLCOMMDBGL, LLDONE, LLRECV
INTEGER(KIND=JPIM) :: I_MSENDTOT, I_MRECVTOT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('SLCOMM1',0,ZHOOK_HANDLE)

IF(LBARRIER_STATS)THEN
  CALL GSTATS(757,0)
  CALL MPL_BARRIER(CDSTRING='SLCOMM1:')
  CALL GSTATS(757,1)
ENDIF

IFIXFLD(1)=KFIXFLD(1)
IFIXFLD(2)=KFIXFLD(2)
IBUF=KSLMPBUFSZ
  
!     Mark all processors as having no outstanding receives,
!     nothing sent or received.

JR=0
JS=0
INUMSENT=0
ISENDCOUNT=0
IRECVCOUNT=0
I_MSENDTOT=0
I_MRECVTOT=0
INUMFIELDS=IFIXFLD(2)-IFIXFLD(1)+1
DO J=1,KSLPROCS
  ISENT(J)=0
  IRCVD(J)=0
  ISENDTOT(J)=KSENDPTR(J+1)-KSENDPTR(J)
  IRECVTOT(J)=KRECVPTR(J+1)-KRECVPTR(J)
  IF(ISENDTOT(J) > 0 ) THEN
    JS=JS+1
    ISEND_POS(J)=I_MSENDTOT*INUMFIELDS
    I_MSENDTOT=I_MSENDTOT+ISENDTOT(J)+1
  ENDIF
  IF(IRECVTOT(J) > 0 ) THEN
    JR=JR+1
    IRECV_POS(J)=I_MRECVTOT*INUMFIELDS
    I_MRECVTOT=I_MRECVTOT+IRECVTOT(J)+1
  ENDIF
  ISENDCOUNT=MAX(ISENDCOUNT,ISENDTOT(J))
  IRECVCOUNT=MAX(IRECVCOUNT,IRECVTOT(J))
ENDDO

ISENDCOUNT=INUMFIELDS*ISENDCOUNT
IRECVCOUNT=INUMFIELDS*IRECVCOUNT

IF(LIMP_NOOLAP)THEN
  IF (JS > 0 ) ALLOCATE (ZSENDBUF(0:I_MSENDTOT*INUMFIELDS))
  IF (JR > 0 ) ALLOCATE (ZRECVBUF(0:I_MRECVTOT*INUMFIELDS))
ELSE
  IF (JS > 0 ) ALLOCATE (ZSENDBF(0:KSLMPBUFSZ))
  IF (JR > 0 ) ALLOCATE (ZRECVBF(0:KSLMPBUFSZ))
ENDIF

!     Determine the maximum number of grid columns that can be communicated

IBLK=KSLMPBUFSZ/INUMFIELDS

IF( IBLK <= 0 )THEN
  WRITE(NULOUT,'("SLCOMM1: IBLK <= 0, IBLK=",I6," KSLMPBUFSZ=",I8,&
   & " KFLDSLB=",I6," NCOMBFLEN=",I8)')&
   & IBLK,KSLMPBUFSZ,KFLDSLB,NCOMBFLEN  
  CALL ABOR1('SLCOMM1: IBLK <= 0, INCREASE NCOMBFLEN')
ENDIF

LLDONE=.FALSE.

ITAG=MTAGSLAG

LLCOMMDBGL=.FALSE.

IF( LLCOMMDBGL )THEN
  DO J=1,KSLPROCS
    WRITE(NULOUT,'("SLCOMM1: J,KSLCOMM(J),ISENDTOT(J),",&
     & "IRECVTOT(J)=",4I6)')J,KSLCOMM(J),ISENDTOT(J),IRECVTOT(J)  
    CALL FLUSH(NULOUT)
  ENDDO
ENDIF

IF(LIMP_NOOLAP)THEN

!       Pack loop.............................................................
  CALL GSTATS(1119,0)
  DO J=1,KSLPROCS
    IF( ISENDTOT(J) > 0 )THEN
      IRECVPROC=KSLCOMM(J)
      IBEG=KSENDPTR(J)
      IEND=KSENDPTR(J+1)-1
      ILEN=IEND-IBEG+1
      JPOS(J)=(IFIXFLD(2)-IFIXFLD(1)+1)*ILEN
      JSEND(J)=NPRCIDS(IRECVPROC)
      ZSENDBUF(ISEND_POS(J))=ISENDTOT(J)
      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM1: SENDING ",I6," TO ",I6,&
         & " ITAG=",I9)')ISEND_POS(J),IRECVPROC,ITAG
        CALL FLUSH(NULOUT)
      ENDIF
    ENDIF
  ENDDO
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,J,IBEG,IEND,ILEN,I_KPOS,JJ)
  DO JFLD=IFIXFLD(1),IFIXFLD(2)
    DO J=1,KSLPROCS
      IF( ISENDTOT(J) > 0 )THEN
        IBEG=KSENDPTR(J)
        IEND=KSENDPTR(J+1)-1
        ILEN=IEND-IBEG+1
        I_KPOS=ISEND_POS(J)+(JFLD-IFIXFLD(1))*ILEN
        DO JJ=IBEG,IEND
          ZSENDBUF(I_KPOS+JJ-IBEG+1)=PB1A(KSLSENDPOS(JJ),JFLD)
        ENDDO
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1119,1)

!       Send loop.............................................................
  CALL GSTATS(509,0)
  JS=0
  DO J=1,KSLPROCS
    IF( ISENDTOT(J) > 0 )THEN
      JS=JS+1
      CALL MPL_SEND(ZSENDBUF(ISEND_POS(J):ISEND_POS(J)+JPOS(J)),&
       & KDEST=JSEND(J),KTAG=ITAG, &
       & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JS), &
       & CDSTRING='SLCOMM1: LIMP SEND ' )  
    ENDIF
  ENDDO
  INUMSENT=JS

!       Receive loop.........................................................
  DO J=1,KSLPROCS

    IF( IRECVTOT(J) > 0 )THEN
      ISENDPROC=KSLCOMM(J)
      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM1: RECEIVING FROM ",I6,&
         & " ITAG=",I9)')ISENDPROC,ITAG  
        CALL FLUSH(NULOUT)
      ENDIF
      ILEN=IRECVTOT(J)*INUMFIELDS
      CALL MPL_RECV(ZRECVBUF(IRECV_POS(J):IRECV_POS(J)+ILEN),&
       & KSOURCE=NPRCIDS(ISENDPROC), &
       & KTAG=ITAG,&
       & KMP_TYPE=JP_BLOCKING_STANDARD,KOUNT=IRLEN(J),&
       & CDSTRING='SLCOMM1: LIMP RECV' )  
    ENDIF
  ENDDO

!       Wait for all outstanding sends

  IF(INUMSENT > 0) THEN
    CALL MPL_WAIT(ZRECVBUF,KREQUEST=ISENDREQ(1:INUMSENT), &
     & CDSTRING='SLCOMM1: ERROR IN MPL_WAIT FOR SENDS')  
  ENDIF
  CALL GSTATS(509,1)

!       Unpack loop.........................................................

!       Extract communication buffer data and place in right position of PB1A.
!       Polar mimics are handled by the routine slextpol.F

  CALL GSTATS(1120,0)
  DO J=1,KSLPROCS
    IF( IRECVTOT(J) > 0 )THEN
      ISENDPROC=KSLCOMM(J)
      IBEG=KRECVPTR(J)
      IEND=KRECVPTR(J)+ZRECVBUF(IRECV_POS(J))-1
      ILEN=IEND-IBEG+1
      IPOS=(IFIXFLD(2)-IFIXFLD(1)+1)*ILEN
      IF (IPOS+1 /= IRLEN(J)) THEN
        WRITE(NULOUT,'("SLCOMM1: RECV MESSAGE LENGTH ERROR, ",&
         & "ISENDPROC=",I4," IPOS=",I9," IRLEN=",I9)')&
         & ISENDPROC,IPOS,IRLEN(J)
        CALL ABOR1('SLCOMM1: RECV MESSAGE LENGTH ERROR')
      ENDIF
    ENDIF
  ENDDO
  IF( LDINC )THEN
    DO J=1,KSLPROCS
      IF( IRECVTOT(J) > 0 )THEN
        IBEG=KRECVPTR(J)
        IEND=KRECVPTR(J)+ZRECVBUF(IRECV_POS(J))-1
        ILEN=IEND-IBEG+1
        I_KPOS=IRECV_POS(J)+(JFLD-IFIXFLD(1))*ILEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,JJ)
        DO JFLD=IFIXFLD(1),IFIXFLD(2)
          DO JJ=IBEG,IEND
            PB1A(KSLRECVPOS(JJ),JFLD)=PB1A(KSLRECVPOS(JJ),JFLD)+ZRECVBUF(I_KPOS+JJ-IBEG+1)
          ENDDO
        ENDDO
!$OMP END PARALLEL DO
      ENDIF
    ENDDO
  ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,J,IBEG,IEND,ILEN,I_KPOS,JJ)
    DO JFLD=IFIXFLD(1),IFIXFLD(2)
      DO J=1,KSLPROCS
        IF( IRECVTOT(J) > 0 )THEN
          IBEG=KRECVPTR(J)
          IEND=KRECVPTR(J)+ZRECVBUF(IRECV_POS(J))-1
          ILEN=IEND-IBEG+1
          I_KPOS=IRECV_POS(J)+(JFLD-IFIXFLD(1))*ILEN
          DO JJ=IBEG,IEND
            PB1A(KSLRECVPOS(JJ),JFLD)=ZRECVBUF(I_KPOS+JJ-IBEG+1)
          ENDDO
        ENDIF
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  CALL GSTATS(1120,1)

  IF (ALLOCATED(ZSENDBUF)) DEALLOCATE (ZSENDBUF)
  IF (ALLOCATED(ZRECVBUF)) DEALLOCATE (ZRECVBUF)

ELSE  ! NOT LIMP_NOOLAP

!     Loop over the number of processors we need to communicate with

  DO WHILE( .NOT.LLDONE )
  
    LLDONE=.TRUE.
  
!       Send loop.............................................................
  
    DO J=1,KSLPROCS
  
!         Check if there is no outstanding receive, and we have data to send
  
      IF( ISENDTOT(J)-ISENT(J) > 0 )THEN
  
        LLDONE=.FALSE.
        IRECVPROC=KSLCOMM(J)
        IBEG=KSENDPTR(J)+ISENT(J)
        IEND=KSENDPTR(J+1)-1
        IPOS=0
        DO JNUM=IBEG,IEND
          IF(IPOS+INUMFIELDS > KSLMPBUFSZ) EXIT
          IPT=KSLSENDPOS(JNUM)
          DO JFLD=IFIXFLD(1),IFIXFLD(2)
            IPOS=IPOS+1
            ZSENDBF(IPOS)=PB1A(IPT,JFLD)
          ENDDO
        ENDDO
        ZSENDBF(0)=IEND-KSENDPTR(J)+1

        IF( IPOS > IBLK*INUMFIELDS )THEN
          WRITE(NULOUT,'("SLCOMM1: SEND BUFFER SIZE INTERNAL &
           & ERROR, ",&
           & " IPOS=",I9," IBLK=",I6," KFLDSLB=",I6)')&
           & IPOS,IBLK,KFLDSLB  
          CALL ABOR1('SLCOMM1: SEND BUFFER SIZE INTERNAL ERROR')
        ENDIF
        IEND=JNUM-1
        ZSENDBF(0)=IEND-KSENDPTR(J)+1
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM1: SENDING ",I6," TO ",I6,&
           & " ITAG=",I9)')IPOS,IRECVPROC,ITAG  
          CALL FLUSH(NULOUT)
        ENDIF
        CALL MPL_SEND(ZSENDBF(0:IPOS),KDEST=NPRCIDS(IRECVPROC), &
         & KTAG=ITAG,CDSTRING='SLCOMM1:')  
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
  
! A message should now be ready to be received
  
    DO J=1,KSLPROCS
  
      IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
  
        ISENDPROC=KSLCOMM(J)
  
! For the adjoint model we must perform increments in a fixed order so
! we have to wait on a receive even though a message is not ready
  
        IBEG=KRECVPTR(J)+IRCVD(J)
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM1: RECEIVING FROM ",I6,&
           & " ITAG=",I9)')ISENDPROC,ITAG  
          CALL FLUSH(NULOUT)
        ENDIF

        CALL MPL_RECV(ZRECVBF(0:IBUF),KSOURCE=NPRCIDS(ISENDPROC),&
         & KTAG=ITAG,KOUNT=IRLEN(J),CDSTRING='SLCOMM1:')  

        IEND=ZRECVBF(0)+KRECVPTR(J)-1

!       Extract communication buffer data and place in right position of PB1A.
!       Polar mimics are handled by the routine slextpol.F

        IPOS=0
        IF( LDINC )THEN
          DO JNUM=IBEG,IEND
            IPT=KSLRECVPOS(JNUM)
            DO JFLD=IFIXFLD(1),IFIXFLD(2)
              IPOS=IPOS+1
              PB1A(IPT,JFLD)=PB1A(IPT,JFLD)+ZRECVBF(IPOS)
            ENDDO
          ENDDO
        ELSE
          DO JNUM=IBEG,IEND
            IPT=KSLRECVPOS(JNUM)
            DO JFLD=IFIXFLD(1),IFIXFLD(2)
              IPOS=IPOS+1
              PB1A(IPT,JFLD)=ZRECVBF(IPOS)
            ENDDO
          ENDDO
        ENDIF
        IF (IPOS+1 /= IRLEN(J)) THEN
          WRITE(NULOUT,'("SLCOMM1: RECV MESSAGE LENGTH ERROR, ",&
           & "ISENDPROC=",I4," IPOS=",I9," IRLEN=",I9)')&
           & ISENDPROC,IPOS,IRLEN(J)  
          CALL ABOR1('SLCOMM1: RECV MESSAGE LENGTH ERROR')
        ENDIF

        IRCVD(J)=IEND-IBEG+1+IRCVD(J)
  
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM1: RECEIVED ",I9," FROM ",I4)')&
           & IRCVD(J),ISENDPROC  
          CALL FLUSH(NULOUT)
        ENDIF
  
      ENDIF
  
    ENDDO
  
  ENDDO
  
!     Perform barrier synchronisation to guarantee all processors have
!     completed communication
  
  IF( NPROC > 1 )THEN
    CALL MPL_BARRIER(CDSTRING='SLCOMM1:')
  ENDIF

  IF (ALLOCATED(ZSENDBF)) DEALLOCATE (ZSENDBF)
  IF (ALLOCATED(ZRECVBF)) DEALLOCATE (ZRECVBF)

ENDIF ! LIMP_NOOLAP

IF (LHOOK) CALL DR_HOOK('SLCOMM1',1,ZHOOK_HANDLE)

END SUBROUTINE SLCOMM1
