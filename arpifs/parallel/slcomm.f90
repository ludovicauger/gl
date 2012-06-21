      SUBROUTINE SLCOMM(KSLWIDE,KASLB1,KSLPROCS,KSLMPBUFSZ,KSLRPT,
     & KSLSPT,KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM,
     & KFLDSLB,PB1A)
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
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC    ,LFAST
      USE YOMDIM   , ONLY : NDGSAL   ,NDGENL
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGSLAG
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KSLWIDE
      INTEGER,INTENT(IN) :: KASLB1
      INTEGER,INTENT(IN) :: KSLPROCS
      INTEGER,INTENT(IN) :: KSLMPBUFSZ
      INTEGER,INTENT(IN) :: KSLRPT
      INTEGER,INTENT(IN) :: KSLSPT
      INTEGER,INTENT(IN) :: KSLSENDPOS(KSLSPT)
      INTEGER,INTENT(IN) :: KSLRECVPOS(KSLRPT)
      INTEGER,INTENT(IN) :: KSENDPTR(KSLPROCS+1)
      INTEGER,INTENT(IN) :: KRECVPTR(KSLPROCS+1)
      INTEGER,INTENT(IN) :: KSLCOMM(KSLPROCS)
      INTEGER,INTENT(IN) :: KFLDSLB
      REAL,INTENT(INOUT) :: PB1A(KASLB1,KFLDSLB)

!     LOCAL:
      REAL ZSENDBUF(KSLMPBUFSZ)
      LOGICAL LLWAITRECV(KSLPROCS)
      INTEGER ISENT    (KSLPROCS)
      INTEGER IRCVD    (KSLPROCS)
      INTEGER ISENDTOT (KSLPROCS)
      INTEGER IRECVTOT (KSLPROCS)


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
      IF( IBLK.LE.0 )THEN
        WRITE(NULOUT,'("SLCOMM: IBLK.LE.0, IBLK=",I6," KSLMPBUFSZ=",I8,
     &    " KFLDSLB=",I6," NCOMBFLEN=",I8)')
     &    IBLK,KSLMPBUFSZ,KFLDSLB,NCOMBFLEN
        CALL ABOR1('SLCOMM: IBLK.LE.0, INCREASE NCOMBFLEN')
      ENDIF

      LLDONE=.FALSE.

      LLCOMMDBGL=.FALSE.

      IF( LLCOMMDBGL )THEN
        DO J=1,KSLPROCS
          WRITE(NULOUT,'("SLCOMM: J,KSLCOMM(J),ISENDTOT(J),",
     &      "IRECVTOT(J)=",4I6)')J,KSLCOMM(J),ISENDTOT(J),IRECVTOT(J)
          CALL FLUSH(NULOUT)
        ENDDO
      ENDIF


!     Loop over the number of processors we need to communicate with

      DO WHILE( .NOT.LLDONE )

        LLDONE=.TRUE.


!       Send loop.............................................................

        DO J=1,KSLPROCS

!         Check if there is no outstanding receive, and we have data to send

          IF( .NOT.LLWAITRECV(J).AND.ISENDTOT(J)-ISENT(J).GT.0 )THEN

            LLDONE=.FALSE.
            IRECVPROC=KSLCOMM(J)
            ILEN=MIN(IBLK,ISENDTOT(J)-ISENT(J))
            IBEG=KSENDPTR(J)+ISENT(J)
            IEND=IBEG+ILEN-1
            IPOS=0

            IF (IEND.GT.KSLSPT) CALL ABOR1('SLCOMM: IEND > KSLSPT')

            DO JNUM=IBEG,IEND
              DO JFLD=1,KFLDSLB
                IPOS=IPOS+1
                ZSENDBUF(IPOS)=PB1A(KSLSENDPOS(JNUM),JFLD)
              ENDDO
            ENDDO

            IF( IPOS.GT.IBLK*KFLDSLB )THEN
              WRITE(NULOUT,'("SLCOMM: SEND BUFFER SIZE INTERNAL 
     &         ERROR, ",
     &          " IPOS=",I9," IBLK=",I6," KFLDSLB=",I6)')
     &          IPOS,IBLK,KFLDSLB
              CALL ABOR1('SLCOMM: SEND BUFFER SIZE INTERNAL ERROR')
            ENDIF

            ITAG=MTAGSLAG+ISENT(J)/IBLK+1
            IF( LLCOMMDBGL )THEN
              WRITE(NULOUT,'("SLCOMM: SENDING ",I6," TO ",I6,
     &          " ITAG=",I9)')IPOS,IRECVPROC,ITAG
              CALL FLUSH(NULOUT)
            ENDIF
            CALL MPE_SEND(ZSENDBUF,IPOS,MREALT,NPRCIDS(IRECVPROC),
     &                    ITAG,0,0,0,IERR)

            IF( IERR.LT.0 )THEN
              CALL ABOR1('SLCOMM: ERROR IN MPE_SEND')
            ENDIF
  
            ISENT(J)=ISENT(J)+ILEN

            IF( LLCOMMDBGL )THEN
              WRITE(NULOUT,'("SLCOMM: SENT ",I9," TO ",I4)')
     &          ISENT(J),IRECVPROC
              CALL FLUSH(NULOUT)
            ENDIF

          ENDIF
        ENDDO


!       Receive loop.........................................................

        DO J=1,KSLPROCS

!         Check if there is data to receive

          IF( IRECVTOT(J)-IRCVD(J).GT.0 )THEN

!           There is data to receive, probe for a message

            LLDONE=.FALSE.
            ISENDPROC=KSLCOMM(J)
            ITAG=MTAGSLAG+IRCVD(J)/IBLK+1
            LLWAIT=.FALSE.

            CALL MPE_PROBE(NPRCIDS(ISENDPROC),ITAG,0,LLWAIT,
     &       LLEXIST,IERR)

            IF( IERR.LT.0 )THEN
              CALL ABOR1('SLCOMM: ERROR IN MPE_PROBE')
            ENDIF

            IF( LLCOMMDBGL )THEN
              WRITE(NULOUT,'("SLCOMM: PROBED ",I4," MSG EXISTS=",L1)')
     &          ISENDPROC,LLEXIST
              CALL FLUSH(NULOUT)
            ENDIF


!           If a message exists, receive it, otherwise flag an outstanding
!           receive situation exists so that we will avoid sending next block 
!           in above send loop.

            IF( LLEXIST )THEN

              ILEN=MIN(IBLK,IRECVTOT(J)-IRCVD(J))
              IBUF=ILEN*KFLDSLB

              IF( LLCOMMDBGL )THEN
                WRITE(NULOUT,'("SLCOMM: RECEIVING ",I6," FROM ",I6,
     &            " ITAG=",I9)')ILEN,ISENDPROC,ITAG
                CALL FLUSH(NULOUT)
              ENDIF
              CALL MPE_RECV(ZSENDBUF,IBUF,MREALT,NPRCIDS(ISENDPROC),
     &                      ITAG,0,0,0,IRLEN,IRSEND,IRTYPE,IERR)

              IF( IERR.LT.0 )THEN
                WRITE(NULOUT,'("SLCOMM: ERROR in MPE_RECV, ISENDPROC=",
     &            I4," IBUF=",I9," IRLEN=",I9," IERR=",I6)')
     &            ISENDPROC,IBUF,IRLEN,IERR
                CALL ABOR1('SLCOMM: ERROR in MPE_RECV')
              ENDIF

              IF (IBUF.NE.IRLEN) THEN
                WRITE(NULOUT,'("SLCOMM: RECV MESSAGE LENGTH ERROR, ",
     &            "ISENDPROC=",I4," IBUF=",I9," IRLEN=",I9)')
     &            ISENDPROC,IBUF,IRLEN
                CALL ABOR1('SLCOMM: RECV MESSAGE LENGTH ERROR')
              ENDIF

!             Extract communication buffer data and place in right position 
!             of PB1A.
!             Polar mimics are handled by the routine slextpol.F

              IBEG=KRECVPTR(J)+IRCVD(J)
              IEND=IBEG+ILEN-1

              IF (IEND.GT.KSLRPT) CALL ABOR1('SLCOMM: IEND > KSLRPT')

              DO JNUM=IBEG,IEND
                IPT=KSLRECVPOS(JNUM)
                DO JFLD=1,KFLDSLB
                  PB1A(IPT,JFLD)=ZSENDBUF((JNUM-IBEG)*KFLDSLB+JFLD)
                ENDDO
              ENDDO

              IRCVD(J)=IRCVD(J)+ILEN

              IF( LLCOMMDBGL )THEN
                WRITE(NULOUT,'("SLCOMM: RECEIVED ",I9," FROM ",I4)')
     &            IRCVD(J),ISENDPROC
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

      IF( NPROC.GT.1.AND..NOT.LFAST )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1('SLCOMM: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE SLCOMM
