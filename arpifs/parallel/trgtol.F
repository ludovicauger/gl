      SUBROUTINE TRGTOL(PGLAT,PGCOL,KLATFLDS,KCOLFLDS,KBUFLEN,KVAR,
     &                  KFIELD,KFLEN)

!**** *TRGTOL * - transposition of grid point data from column
!                 structure to latitudinal. Reorganize data between
!                 grid point calculations and direct Fourier Transform

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *call* *trgtol(...)

!        Explicit arguments :
!        --------------------
!           PGLAT    -  Latitudinal data ready for direct FFT (output)
!           PGCOL    -  Blocked grid point data    (input)
!           KLATFLDS -  Latitude range for Fourier data   (input)
!           KCOLFLDS -  Number of grid point fields  (input)
!           KBUFLEN  -  Length of communication buffer (input)  
!           KVAR     -  Number of field types to be transposed   (input)
!           KFIELD   -  Field range for each field type   (input)
!           KFLEN    -  dimension     (input)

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
!        Original: 95-10-01 
!        D.Dent  : 97-08-04   Reorganisation to allow
!                             NPRTRV to differ from NPRGPEW 
!                : 98-06-17   add mailbox control logic (from TRLTOM)
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NPROMA   ,NPROMAG  ,NGPBLKS
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRTRNS  ,
     &                      NPRTRV   ,LFAST
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,MYSETW   ,
     &            NULTPP   ,NPTRLS   ,NSTA     ,NONL     ,NPTRFRSTLAT,
     &            NGPSET   ,NFRSTLAT ,NLSTLAT  ,NGPTRSEND,NGPTRRECV,
     &            NPTRFLOFF,LSPLIT   ,NCOMBFLEN,MYSENDA  ,MYRECVA
      USE YOMTAG   , ONLY : MTAGGL
      USE YOMMPI   , ONLY : MREALT
      USE YOMSC2   , ONLY : NSTABUF

      IMPLICIT LOGICAL (L)


      REAL,INTENT(OUT)   :: PGLAT(NPROMAG,KLATFLDS)
      REAL,INTENT(IN)    :: PGCOL(NPROMA,KCOLFLDS,NGPBLKS)
      INTEGER,INTENT(IN) :: KFIELD(2,KFLEN,NPRTRV), KVAR(NPRTRV), KFLEN
      INTEGER,INTENT(IN) :: KLATFLDS,KCOLFLDS,KBUFLEN

      REAL ZCOMBUF(KBUFLEN)

      LOGICAL LWAITRECV(NPROC)
      INTEGER ISENT    (NPROC)
      INTEGER IRCVD    (NPROC)
      INTEGER ISENDTOT (NPROC)
      INTEGER IRECVTOT (NPROC)

!     ------------------------------------------------------------------

!*       0.    Some initializations
!              --------------------



! Set maximum transfer length

!   disabled for this routine
!     IF( NPROC.GT.1 )THEN
!       ICOMBFLENP=NCOMBFLEN/(3*NPROC-4)
!     ELSE
!       ICOMBFLENP=NCOMBFLEN
!     ENDIF

      LDONE=.FALSE.

!*   Mark all processors as having no outstanding receives

      DO IPE=1,NPROC

        CALL PE2SET(IPE,IPROCA,IPROCB,JPRTRNS,JROCV)
        LWAITRECV(IPE)=.FALSE.
        ISEND=IPE
        ISENDSET=JROCV
        ISENT(IPE)=0
        IRCVD(IPE)=0

        IPOS=0
        DO JVAR=1,KVAR(ISENDSET)
          IPOS=IPOS+KFIELD(2,JVAR,ISENDSET)-KFIELD(1,JVAR,ISENDSET)+1
        ENDDO
        ISENDTOT(IPE)=NGPTRRECV(JPRTRNS)*IPOS
        IF(ISENDTOT(IPE).GT.KBUFLEN) THEN
          WRITE(NULOUT,*) 'TRGTOL SEND BUFFER TOO SMALL ',
     &                MYPROC,KBUFLEN,ISENDTOT(IPE)
          CALL ABOR1('TRGTOL SEND BUFFER TOO SMALL ')
        ENDIF
        IRECVSET = IPROCA
        IFIRSTLAT=MAX(NPTRLS(MYSETW),NFRSTLAT(IRECVSET))
        ILASTLAT =MIN(NPTRLS(MYSETW)+NULTPP(MYSETW)-1,
     &                  NLSTLAT(IRECVSET))
        IPOS=0
        DO JFLD=1,KLATFLDS
!           loop over Fourier latitudes on this processor
!           which overlap with grid-point latitudes of the receiving processor

          IPT=0
          DO JGL=IFIRSTLAT,ILASTLAT
!             IGL identifies latitudes to be sent
            IGL=NPTRFRSTLAT(IRECVSET)+JGL-NFRSTLAT(IRECVSET)
            IPOS=IPOS+NONL(IGL,IPROCB)
          ENDDO
        ENDDO
        IRECVTOT(IPE)=IPOS
        IF(IRECVTOT(IPE).GT.KBUFLEN) THEN
          WRITE(NULOUT,*) 'TRGTOL RECV BUFFER TOO SMALL ',
     &                MYPROC,KBUFLEN,IRECVTOT(IPE)
          CALL ABOR1('TRGTOL RECV BUFFER TOO SMALL ')
        ENDIF
      ENDDO
    
! loop over the number of processors we need to communicate with

      DO WHILE( .NOT.LDONE )

        LDONE=.TRUE.

! Send loop.............................................................

!          reorganise data which stays on this processor last
!          so that the contents of ZCOMBUF are preserved for the RECV loop
        J=MYPROC
        DO JLOOP=1,NPROC
          J=J+1
          IF(J.GT.NPROC) THEN
            J=J-NPROC
          ENDIF

! Check if there is no outstanding receive, and we have data to send

          IF(.NOT.LWAITRECV(J).AND.ISENDTOT(J)-ISENT(J).GT.0 )THEN
            CALL PE2SET(J,IPROCA,IPROCB,JPRTRNS,JROCV)
            ISEND=J
            ISENDSET=JROCV
!           ILEN=MIN(ICOMBFLENP,ISENDTOT(J)-ISENT(J))
!           ITAG=MTAGGL+ISENT(J)/ICOMBFLENP+1
            ITAG=MTAGGL+ISEND
            IPOS=0
            DO JVAR=1,KVAR(ISENDSET)
              DO JFLD=KFIELD(1,JVAR,ISENDSET),KFIELD(2,JVAR,ISENDSET)
                DO JBLK=1,NGPBLKS
                  IFIRST=NGPTRSEND(1,JBLK,JPRTRNS)
                  IF(IFIRST.GT.0) THEN
                    ILAST=NGPTRSEND(2,JBLK,JPRTRNS)
                    DO JK=IFIRST,ILAST
                      IPOS=IPOS+1
                      ZCOMBUF(IPOS)=PGCOL(JK,JFLD,JBLK)
                    ENDDO
                  ENDIF
                ENDDO
              ENDDO
            ENDDO
            ILEN=IPOS
 
            IF(NPRCIDS(ISEND).NE.MYPROC) THEN
              LDONE=.FALSE.
              CALL MPE_SEND(ZCOMBUF,ILEN,MREALT,NPRCIDS(ISEND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1('TRGTOL : ERROR IN MPE_SEND')
              ENDIF
            ENDIF
            ISENT(J)=ISENT(J)+ILEN


          ENDIF
        ENDDO

!  Receive loop.........................................................
!       start with data on own processor
        J=MYPROC-1
        DO JLOOP=1,NPROC
          J=J+1
          IF(J.GT.NPROC) THEN
            J=J-NPROC
          ENDIF
          CALL PE2SET(J,IPROCA,IPROCB,JPRTRNS,IROCV)
          IRECVSET = IPROCA

! Check if there is data to receive

          IF( IRECVTOT(J)-IRCVD(J).GT.0 )THEN

! There is data to receive, probe for a message

            IRECV=J
!           ITAG=MTAGGL+IRCVD(J)/ICOMBFLENP+1
            ITAG=MTAGGL+MYPROC
            LWAIT=.FALSE.

            LRECV=NPRCIDS(IRECV).NE.MYPROC
            IF(LRECV) THEN

              LDONE=.FALSE.
              CALL MPE_PROBE(NPRCIDS(IRECV),ITAG,0,LWAIT,LEXIST,IERR)
              IF( IERR.LT.0 )CALL ABOR1('TRGTOL: ERROR IN MPE_PROBE')
            ELSE
!              data must be transposed even if no message is necessary
              LEXIST=.TRUE.
            ENDIF

! If a message exists, receive it, otherwise flag an outstanding receive
! situation exists so that we will avoid sending next block in above
! send loop

            IF( LEXIST )THEN

!*   receive message

              IF(LRECV) THEN  
                CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,
     &             NPRCIDS(IRECV),ITAG,0,0,0,ILRECV,IRECVD,IRCVTG,IERR)
                IF( IERR.LT.0 ) CALL ABOR1('TRGTOL: ERROR IN MPE_RECV')
              ENDIF

!*   store data in Fourier array

              IPOS=0
              DO JFLD=1,KLATFLDS
!               loop over Fourier latitudes on this processor
!               which overlap with grid-point latitudes of the receiving processor
                IFIRSTLAT=MAX(NPTRLS(MYSETW),NFRSTLAT(IRECVSET))
                ILASTLAT =MIN(NPTRLS(MYSETW)+NULTPP(MYSETW)-1,
     &                        NLSTLAT(IRECVSET))

                DO JGL=IFIRSTLAT,ILASTLAT
!                   IGL identifies latitudes to be sent
                  IGL=NPTRFRSTLAT(IRECVSET)+JGL-NFRSTLAT(IRECVSET)
                  IGLL=JGL-NPTRLS(MYSETW)+1
                  DO JL=NSTA(IGL,IPROCB)+NSTABUF(IGLL),
     &              NSTA(IGL,IPROCB)+NSTABUF(IGLL)+NONL(IGL,IPROCB)-1
                    IPOS=IPOS+1
                    PGLAT(JL,JFLD)=ZCOMBUF(IPOS)
                  ENDDO
                ENDDO
              ENDDO
              IF(NPRCIDS(IRECV).NE.MYPROC.AND.ILRECV.NE.IPOS) THEN
                WRITE(NULOUT,*) MYPROC,MYSETV,' receiving ',ILRECV,
     &                     'expected',IPOS
                CALL ABOR1(
     &                  'TRGTOL: RECEIVED MESSAGE OF INCORRECT LENGTH')
              ENDIF
              IRCVD(J)=IRCVD(J)+IPOS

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


! Perform barrier synchronisation to guarantee all processors have
! completed communication

      IF( NPROC.GT.1.AND.(LSPLIT.OR.NPRTRV.GT.1).AND..NOT.LFAST)THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1('TRGTOL: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF


      RETURN
      END SUBROUTINE TRGTOL
