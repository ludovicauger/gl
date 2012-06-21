      SUBROUTINE SLCOMM(KFLDSLB,PB1A)
!****-------------------------------------------------------------------
!**** *SLCOMM* - Semi-Lagrangian communication
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!           This routine is called to perform the inter-processor 
!     communication required for the semi-lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *SLCOMM

!        Explicit arguments :  KFLDSLB - number of fields in SL buffer
!        --------------------  PB1A - semi-lagrangian buffer

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!     The method used is to send and receive data in blocks of a fixed
!     number of grid columns each of size KFLDSLB words. In this method
!     we will only send the next block to a particular processor if 
!     there is no outstanding block to receive from that processor. 
!     We adopt this approach to both minimize the message buffer 
!     requirements for semi lagrangian communication and also to perform
!     dynamic communication. Dynamic communication simply means that we
!     only continue communicating with those processors that are in 
!     slcomm and are sending us data. By probing for messages we avoid 
!     waiting for any processor on a receive.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-06-04
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,NSLSTA   ,NSLOFF   ,NSLSTLAT ,
     &            NSLSTLON ,NRLSTLAT ,NRLSTLON ,NSENDNUM ,NRECVNUM ,
     &            NSLCOMM  ,NASLB1   ,NFRSTLOFF,NCOMBFLEN,NSLPROCS ,
     &            NSLMPBUFSZ
      USE YOMTAG   , ONLY : MTAGSLAG
      USE YOMMPI   , ONLY : MREALT
      USE YOMDIM   , ONLY : NDGLG
      USE YOMGEM   , ONLY : NLOENG

      IMPLICIT LOGICAL (L)

      REAL PB1A(NASLB1,KFLDSLB,1)
      REAL ZSENDBUF(NSLMPBUFSZ)

      LOGICAL LLWAITRECV(NSLPROCS)
      INTEGER ISENT    (NSLPROCS)
      INTEGER IRCVD    (NSLPROCS)
      INTEGER ISENDTOT (NSLPROCS)
      INTEGER IRECVTOT (NSLPROCS)


! Mark all processors as having no outstanding receives,
! nothing sent or received.

      DO J=1,NSLPROCS
        LLWAITRECV(J)=.FALSE.
        ISENT(J)=0
        IRCVD(J)=0
        ISENDTOT(J)=NSENDNUM(NSLCOMM(J)+1)-NSENDNUM(NSLCOMM(J))
        IRECVTOT(J)=NRECVNUM(NSLCOMM(J)+1)-NRECVNUM(NSLCOMM(J))
      ENDDO

! Determine the maximum number of grid columns that can be communicated

      IBLK=NSLMPBUFSZ/KFLDSLB
      IF( IBLK.LE.0 )THEN
        WRITE(NULOUT,'("SLCOMM: IBLK.LE.0, IBLK=",I6," NSLMPBUFSZ=",I8,
     &    " KFLDSLB=",I6," NCOMBFLEN=",I8)')
     &    IBLK,NSLMPBUFSZ,KFLDSLB,NCOMBFLEN
        CALL ABOR1('SLCOMM: IBLK.LE.0, INCREASE NCOMBFLEN')
      ENDIF

      LLDONE=.FALSE.

      LSLCOMMDBGL=.FALSE.

      IF( LSLCOMMDBGL )THEN
        DO J=1,NSLPROCS
          WRITE(NULOUT,'("SLCOMM: J,NSLCOMM(J),ISENDTOT(J),",
     &      "IRECVTOT(J)=",4I6)')J,NSLCOMM(J),ISENDTOT(J),IRECVTOT(J)
          CALL FLUSH(NULOUT)
        ENDDO
      ENDIF


! Loop over the number of processors we need to communicate with

      DO WHILE( .NOT.LLDONE )

        LLDONE=.TRUE.


! Send loop.............................................................

        DO J=1,NSLPROCS

! Check if there is no outstanding receive, and we have data to send

          IF( .NOT.LLWAITRECV(J).AND.ISENDTOT(J)-ISENT(J).GT.0 )THEN

            LLDONE=.FALSE.
            IRECVPROC=NSLCOMM(J)
            ILEN=MIN(IBLK,ISENDTOT(J)-ISENT(J))
            IBEG=NSENDNUM(IRECVPROC)+ISENT(J)
            IEND=IBEG+ILEN-1
            IPOS=0

            DO JNUM=IBEG,IEND

! If the requested point is on a polar mimic latitude, the data is
! extracted from a latitude within the real range 1 to NDGL (ISLAT)

              IF (NSLSTLAT(JNUM).EQ.0) THEN
                ISLAT=1-NFRSTLOFF
              ELSEIF (NSLSTLAT(JNUM).EQ.-1) THEN
                ISLAT=2-NFRSTLOFF
              ELSEIF (NSLSTLAT(JNUM).EQ.NDGLG+1) THEN
                ISLAT=NDGLG-NFRSTLOFF
              ELSEIF (NSLSTLAT(JNUM).EQ.NDGLG+2) THEN
                ISLAT=NDGLG-1-NFRSTLOFF
              ELSE
                ISLAT=NSLSTLAT(JNUM)-NFRSTLOFF
              ENDIF

              ICOPY=NSLOFF(ISLAT)+NSLSTLON(JNUM)-NSLSTA(ISLAT)
              DO JFLD=1,KFLDSLB
                IPOS=IPOS+1
                ZSENDBUF(IPOS)=PB1A(ICOPY+1,JFLD,1)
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
            IF( LSLCOMMDBGL )THEN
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

            IF( LSLCOMMDBGL )THEN
              WRITE(NULOUT,'("SLCOMM: SENT ",I9," TO ",I4)')
     &          ISENT(J),IRECVPROC
              CALL FLUSH(NULOUT)
            ENDIF

          ENDIF
        ENDDO


!  Receive loop.........................................................

        DO J=1,NSLPROCS

! Check if there is data to receive

          IF( IRECVTOT(J)-IRCVD(J).GT.0 )THEN

! There is data to receive, probe for a message

            LLDONE=.FALSE.
            ISENDPROC=NSLCOMM(J)
            ITAG=MTAGSLAG+IRCVD(J)/IBLK+1
            LLWAIT=.FALSE.

            CALL MPE_PROBE(NPRCIDS(ISENDPROC),ITAG,0,LLWAIT,
     &       LLEXIST,IERR)

            IF( IERR.LT.0 )THEN
              CALL ABOR1('SLCOMM: ERROR IN MPE_PROBE')
            ENDIF

            IF( LSLCOMMDBGL )THEN
              WRITE(NULOUT,'("SLCOMM: PROBED ",I4," MSG EXISTS=",L1)')
     &          ISENDPROC,LLEXIST
              CALL FLUSH(NULOUT)
            ENDIF


! If a message exists, receive it, otherwise flag an outstanding receive
! situation exists so that we will avoid sending next block in above
! send loop

            IF( LLEXIST )THEN

              ILEN=MIN(IBLK,IRECVTOT(J)-IRCVD(J))
              IBUF=ILEN*KFLDSLB

              IF( LSLCOMMDBGL )THEN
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

! Extract communication buffer data and place in right position of PB1A.
! Polar mimics are handled by the routine slextpol.F

              IBEG=NRECVNUM(ISENDPROC)+IRCVD(J)
              IEND=IBEG+ILEN-1

              DO JNUM=IBEG,IEND
                IRLATG=NRLSTLAT(JNUM)
                IRLAT=IRLATG-NFRSTLOFF
                IPT=MOD(NRLSTLON(JNUM)-NSLSTA(IRLAT)+NLOENG(IRLATG),
     &                  NLOENG(IRLATG))+NSLOFF(IRLAT)+1
                DO JFLD=1,KFLDSLB
                  PB1A(IPT,JFLD,1)=ZSENDBUF((JNUM-IBEG)*KFLDSLB+JFLD)
                ENDDO
              ENDDO

              IRCVD(J)=IRCVD(J)+ILEN

              IF( LSLCOMMDBGL )THEN
                WRITE(NULOUT,'("SLCOMM: RECEIVED ",I9," FROM ",I4)')
     &            IRCVD(J),ISENDPROC
                CALL FLUSH(NULOUT)
              ENDIF

              LLWAITRECV(J)=.FALSE.

            ELSE

! Expecting data but none found, set outstanding receive flag

              LLWAITRECV(J)=.TRUE.

            ENDIF

          ELSE

! No data to receive

            LLWAITRECV(J)=.FALSE.
          ENDIF
        ENDDO

      ENDDO

! Perform barrier synchronisation to guarantee all processors have
! completed communication

      IF( NPROC.GT.1 )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1('SLCOMM: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE SLCOMM
