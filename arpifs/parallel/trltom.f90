      SUBROUTINE TRLTOM(PFBUF,KFBUFL,KLENL,KLENM,KSTA,KFIELD)

!**** *trltom * - transposition in Fourierspace

!     Purpose.
!     --------
!              Transpose Fourier coefficients from partitioning
!              over latitudes to partitioning over wave numbers
!              This is done between inverse Legendre Transform
!              and inverse FFT.
!              This is the inverse routine of TRMTOL.

!**   Interface.
!     ----------
!        *call* *trltom(...)*

!        Explicit arguments : PFBUF  - Fourier coefficient buffer. It is
!        --------------------          used for both input and output.
!                                      KSTA 
!                             KFBUFL - Dimension of PFBUF
!                             KLENL  - Size of data sent to other PE's
!                             KLENM  - Size of data recieved from other
!                                      PE's
!                             KSTA   - Start address of data sent to/
!                                      received from other PE's
!                             KFIELD - Number of fields communicated

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        Modified : 97-06-18 G. Mozdzynski - control MPI mailbox use
!                                            (NCOMBFLEN) for nphase.eq.1
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,LFAST
      USE YOMMP    , ONLY : NPRCIDS  ,NPHASE   ,MYSETW   ,MYSENDA  ,
     &            MYRECVA  ,MYMSGS   ,MYSENDSETA,MYRECVSETA,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGLM
      USE YOMMPI   , ONLY : MREALT
      USE YOMGT0B  , ONLY : MSTABF   ,NLENGB

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN)  :: KFBUFL,KFIELD
      INTEGER,INTENT(IN)  :: KLENL(1:NPRTRW+1)
      INTEGER,INTENT(IN)  :: KLENM(1:NPRTRW+1)
      INTEGER,INTENT(IN)  :: KSTA (1:NPRTRW+1)
      REAL   ,INTENT(INOUT)  :: PFBUF(:)
! === END OF INTERFACE BLOCK ===
      INTEGER INFS(NPRTRW)
      REAL ZCOMBUF(KFBUFL)

      LOGICAL LWAITRECV(NPRTRW-1)
      INTEGER ISENT    (NPRTRW-1)
      INTEGER IRCVD    (NPRTRW-1)
      INTEGER ISENDTOT (NPRTRW-1)
      INTEGER IRECVTOT (NPRTRW-1)


!     ------------------------------------------------------------------


      IBUFLEN=KFBUFL

      IF( NPHASE .EQ. 1 )THEN

!     transposition for nphase .eq. 1
!     -------------------------------


! Set maximum transfer length

        IF( NPRTRW.GT.1 )THEN
          ICOMBFLENP=NCOMBFLEN/(3*NPRTRW-4)
        ENDIF

! Mark all processors as having no outstanding receives,
! nothing sent or received.

        DO J=1,NPRTRW-1
          ISENDSET=MYSENDSETA(J)
          LWAITRECV(J)=.FALSE.
          ISENT(J)=0
          IRCVD(J)=0
          ISENDTOT(J)=KLENL(ISENDSET)*KFIELD
          IRECVTOT(J)=KLENM(ISENDSET)*KFIELD
        ENDDO
        LDONE=.FALSE.

! Avoid conflict of different send and receive KSTA locations by
! taking a copy of all of PFBUF, and using ZCOMBUF for sends and
! PFBUF for receives

        ZCOMBUF(:)=PFBUF(:)


! Loop over the number of processors we need to communicate with

        DO WHILE( .NOT.LDONE )

          LDONE=.TRUE.


! Send loop.............................................................


          DO J=1,NPRTRW-1

! Check if there is no outstanding receive, and we have data to send

            IF( .NOT.LWAITRECV(J).AND.ISENDTOT(J)-ISENT(J).GT.0 )THEN

              LDONE=.FALSE.

              ISEND=MYSENDA(J)
              ISENDSET=MYSENDSETA(J)
              ILEN=MIN(ICOMBFLENP,ISENDTOT(J)-ISENT(J))
              ISTA=KSTA(MSTABF(ISENDSET))*KFIELD+ISENT(J)+1
              ITAG=MTAGLM+ISENT(J)/ICOMBFLENP+1

              CALL MPE_SEND(ZCOMBUF(ISTA),ILEN,MREALT,NPRCIDS(ISEND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1('TRLTOM : ERROR IN MPE_SEND')
              ENDIF

              ISENT(J)=ISENT(J)+ILEN

            ENDIF

          ENDDO


!  Receive loop.........................................................


          DO J=1,NPRTRW-1

! Check if there is data to receive

            IF( IRECVTOT(J)-IRCVD(J).GT.0 )THEN

! There is data to receive, probe for a message

              LDONE=.FALSE.

              IRECV=MYSENDA(J)
              ITAG=MTAGLM+IRCVD(J)/ICOMBFLENP+1
              LWAIT=.FALSE.

              CALL MPE_PROBE(NPRCIDS(IRECV),ITAG,0,LWAIT,LEXIST,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1('TRLTOM: ERROR IN MPE_PROBE')
              ENDIF


! If a message exists, receive it, otherwise flag an outstanding receive
! situation exists so that we will avoid sending next block in above
! send loop

              IF( LEXIST )THEN

                IRECVSET=MYRECVSETA(J)
                ILEN=MIN(ICOMBFLENP,IRECVTOT(J)-IRCVD(J))
                ISTA=KSTA(MSTABF(IRECVSET))*KFIELD+IRCVD(J)+1

                CALL MPE_RECV(PFBUF(ISTA),IBUFLEN,MREALT,NPRCIDS(IRECV),
     &                        ITAG,0,0,0,ILREC,IRECD,ITREC,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1('TRLTOM : ERROR IN MPE_RECV')
                ENDIF
                IF( ILREC.NE.ILEN )THEN
                  CALL ABOR1('TRLTOM:RECEIVED MESSAGE LENGTH ERROR')
                ENDIF

                IRCVD(J)=IRCVD(J)+ILEN
                LWAITRECV(J)=.FALSE.

              ELSE

! Expecting data but none found, set outstanding receive flag

                LWAITRECV(J)=.TRUE.

              ENDIF

            ELSE

! No data to receive

              LWAITRECV(J)=.FALSE.

            ENDIF

          ENDDO

        ENDDO


      ELSE

!     recursive transposition ( for .nphase .ge. 2 )
!     ----------------------------------------------

!     definition of the  two clusters of processors
!     ---------------------------------------------
        IFIRST=1
        ILAST=NPRTRW
        IFIRS1=1
        ILAST1=NPRTRW
        ILEN=NPRTRW/2
        ILENOL=NPRTRW
        IF( MYSETW .GE. IFIRST+ILEN )THEN
          IFIRST=IFIRST+ILEN
          ILAST1=ILAST-ILEN
        ELSE
          ILAST=ILAST-ILEN
          IFIRS1=IFIRST+ILEN
        ENDIF

        DO JROCA=1,NPRTRW
          INFS(JROCA)=MYSETW
        ENDDO

!     recursive phases of the transposition
!     -------------------------------------

        DO JHASE=1,NPHASE-1

!    copy data to be sent into ZCOMBUF
!    -------------------------------

          IFIRSK1=MOD(IFIRS1-1,ILENOL)+1
          IFIRSK2=IFIRSK1
          IK1=2 ** (JHASE-1)
          IPOSB=0
          DO JK=1,IK1
            DO J=IFIRS1,ILAST1
              IP=IFIRSK1 + J - IFIRS1
              IPOS=NLENGB(J,INFS(IP))*KFIELD
              ISTA=KSTA(MSTABF(IP))*KFIELD
              DO J1=1,IPOS
                ZCOMBUF(IPOSB+J1)=PFBUF(ISTA+J1)
              ENDDO
              IPOSB=IPOSB + IPOS
            ENDDO
            IFIRSK1=IFIRSK1 + ILENOL
          ENDDO

!        exchange messages
!        -----------------
          IF( KFIELD.GT.0 )THEN
            CALL MPE_SEND(ZCOMBUF,IPOSB,MREALT,
     &                    NPRCIDS(MYSENDA(JHASE)),
     &                    MTAGLM,0,0,0,IERR)
            IF( IERR.LT.0 ) CALL ABOR1(' TRLTOM : ERROR IN MPE_SEND')
            CALL MPE_RECV(ZCOMBUF,IBUFLEN,MREALT,
     &                    NPRCIDS(MYRECVA(JHASE)),
     &                    MTAGLM,0,0,0,ILREC,IRECD,ITAG,IERR)
            IF( IERR.LT.0 ) CALL ABOR1(' TRLTOM : ERROR IN MPE_RECV')
          ENDIF

!    copy received data into PFBUF
!    ------------------------------
          IFIRSK1=IFIRSK2
          IPOSB=0
          DO JK=1,IK1
            DO J=IFIRST,ILAST
              IP=IFIRSK1 + J - IFIRST
              IPOS=NLENGB(J,MYMSGS(JK+IK1-1))*KFIELD
              INFS(IP)=MYMSGS(JK+IK1-1)
              ISTAR=KSTA(MSTABF(IP))*KFIELD
              DO J1=1,IPOS
                PFBUF(ISTAR+J1)=ZCOMBUF(IPOSB+J1)
              ENDDO
              IPOSB=IPOSB + IPOS
            ENDDO
            IFIRSK1=IFIRSK1 + ILENOL
          ENDDO

!    check received message length
!    -----------------------------

          IF( KFIELD.GT.0 .AND. ILREC.NE.IPOSB )THEN
            CALL ABOR1(' TRLTOM:RECEIVED MESSAGE LENGTH DOES NOT MATCH')
          ENDIF

!     refinement of the clusters of processors
!     ----------------------------------------

          ILENOL=ILEN
          IF( JHASE .LT. NPHASE-1 )THEN
            ILEN=ILEN / 2
            IF( MYSETW .GE. IFIRST+ILEN )THEN
              IFIRS1=IFIRST
              IFIRST=IFIRST + ILEN
              ILAST1=ILAST - ILEN
            ELSE
              ILAST1=ILAST
              ILAST=ILAST - ILEN
              IFIRS1=IFIRST + ILEN
            ENDIF
          ENDIF

        ENDDO


!     complete the transposition inside clusters
!     ------------------------------------------

        IK1=2 ** (NPHASE-1)
        IK2=IK1

        DO J=0,ILAST-IFIRST-1

          ISEND=MYSENDA(NPHASE+J)
          IREC=MYRECVA(NPHASE+J)
          ISENDSET=MYSENDSETA(NPHASE+J)
          IRECSET=MYRECVSETA(NPHASE+J)

!     copy data to be sent into ZCOMBUF
!     -------------------------------

          IP=MOD(ISENDSET-1,ILENOL)+1
          IP1=IP
          IPOSB=0
          DO JK=1,IK1
            IPOS=NLENGB(ISENDSET,INFS(IP))*KFIELD
            ISTA=KSTA(MSTABF(IP))*KFIELD
            DO J1=1,IPOS
              ZCOMBUF(IPOSB+J1)=PFBUF(ISTA+J1)
            ENDDO
            IPOSB=IPOSB + IPOS
            IP=IP + ILENOL
          ENDDO

!        exchange messages
!        -----------------

          IF( KFIELD.GT.0 )THEN
            CALL MPE_SEND(ZCOMBUF,IPOSB,MREALT,NPRCIDS(ISEND),
     &                    MTAGLM,0,0,0,IERR)
            IF( IERR.LT.0 ) CALL ABOR1(' TRLTOM : ERROR IN MPE_SEND')
            CALL MPE_RECV(ZCOMBUF,IBUFLEN,MREALT,NPRCIDS(IREC),
     &                    MTAGLM,0,0,0,ILREC,IRECD,ITAG,IERR)
            IF( IERR.LT.0 ) CALL ABOR1(' TRLTOM : ERROR IN MPE_RECV')
          ENDIF

!        copy received data into PFBUF
!        ------------------------------

          IP=MOD(IRECSET-1,ILENOL)+1
          IPOSB=0
          DO JK=1,IK1
            IPOS=NLENGB(MYSETW,MYMSGS(JK+IK2-1))*KFIELD
            ISTAR=KSTA(MSTABF(IP1))*KFIELD
            DO J1=1,IPOS
              PFBUF(ISTAR+J1)=ZCOMBUF(IPOSB+J1)
            ENDDO
            IPOSB=IPOSB + IPOS
            IP=IP + ILENOL
            IP1=IP1 + ILENOL
          ENDDO
          IK2=IK2 + IK1

!    check that received message has correct length
!    ----------------------------------------------

          IF( KFIELD.GT.0 .AND. ILREC.NE.IPOSB )THEN
            CALL ABOR1(' TRLTOM:RECEIVED MESSAGE LENGTH DOES NOT MATCH')
          ENDIF

        ENDDO

      ENDIF


! Perform barrier synchronisation to guarantee all processors have
! completed communication

      IF( NPROC.GT.1.AND..NOT.LFAST )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1('TRLTOM: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE TRLTOM
