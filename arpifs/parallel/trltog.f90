      SUBROUTINE TRLTOG(PGLAT,PGCOL,KLATFLDS,KCOLFLDS,KBUFLEN,KVAR,
     &                  KFIELD,KFLEN)

!**** *trltog * - transposition of grid point data from latitudinal
!                 to column structure. This takes place between inverse
!                 FFT and grid point calculations. 
!                 TRLTOG is the inverse of TRGTOL

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *call* *trltog(...)

!        Explicit arguments :
!        --------------------
!           PGLAT    -  Latitudinal data ready for direct FFT (input)
!           PGCOL    -  Blocked grid point data    (output)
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
!        Original  : 95-10-01
!        D.Dent    : 97-08-04 Reorganisation to allow NPRTRV
!                             to differ from NPRGPEW
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NPROMA   ,NPROMAG  ,NGPBLKS
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRTRNS  ,
     &                      NPRTRV   ,LFAST
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETW   ,NULTPP   ,
     &            NPTRLS   ,NSTA     ,NONL     ,NPTRFRSTLAT,NGPSET ,
     &            NFRSTLAT ,NLSTLAT  ,NGPTRSEND,NGPTRRECV,
     &            LSNDS    ,LRCVS    ,LSNDN    ,LRCVN    ,NPTRFLOFF,
     &            LSPLIT
      USE YOMTAG   , ONLY : MTAGLG
      USE YOMMPI   , ONLY : MREALT
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)


      REAL,INTENT(IN)     :: PGLAT(NPROMAG,KLATFLDS)
      REAL,INTENT(OUT)    :: PGCOL(NPROMA,KCOLFLDS,NGPBLKS)
      INTEGER,INTENT(IN)  :: KLATFLDS,KCOLFLDS,KBUFLEN,KFLEN
      INTEGER,INTENT(IN)  :: KFIELD(2,KFLEN,NPRTRV), KVAR(NPRTRV)

      REAL ZCOMBUF(KBUFLEN)

      LOGICAL LWAITRECV(NPROC)
      INTEGER ISENT    (NPROC)
      INTEGER IRCVD    (NPROC)
      INTEGER ISENDTOT (NPROC)
      INTEGER IRECVTOT (NPROC)

!     ------------------------------------------------------------------

!*       0.    Some initializations
!              --------------------


      LDONE=.FALSE.

!*   Mark all processors as having no outstanding receives

      DO IPE=1,NPROC

        CALL PE2SET(IPE,IPROCA,IPROCB,JPRTRNS,JROCV)
        LWAITRECV(IPE)=.FALSE.
        IRECVSET = JROCV
        ISEND=IPE
        ISENDSET=IPROCA
        ISENT(IPE)=0
        IRCVD(IPE)=0

!             count up expected number of fields
        IFLD = 0
        DO JVAR=1,KVAR(IRECVSET)
          IFLD=IFLD+
     &         KFIELD(2,JVAR,IRECVSET)-KFIELD(1,JVAR,IRECVSET)+1
        ENDDO
        IRECVTOT(IPE)=IFLD*NGPTRRECV(JPRTRNS)
        IF(IRECVTOT(IPE).GT.KBUFLEN) THEN
          WRITE(NULOUT,*) 'TRGTOL RECV BUFFER TOO SMALL ',
     &                MYPROC,KBUFLEN,IRECVTOT(IPE)
          CALL ABOR1('TRLTOG RECV BUFFER TOO SMALL ')
        ENDIF

        IPOS=0
!             loop over Fourier latitudes on this processor
!             which overlap with grid-point latitudes of the receiving processor
        IFIRSTLAT=MAX(NPTRLS(MYSETW),NFRSTLAT(ISENDSET))
        ILASTLAT =MIN(NPTRLS(MYSETW)+NULTPP(MYSETW)-1,
     &                NLSTLAT(ISENDSET))

        IPT=0
        DO JGL=IFIRSTLAT,ILASTLAT
!           IGL identifies latitudes to be sent
          IGL=NPTRFRSTLAT(ISENDSET)+JGL-NFRSTLAT(ISENDSET)
          IPOS=IPOS+NONL(IGL,IPROCB)
        ENDDO
        ISENDTOT(IPE)=IPOS*KLATFLDS
        IF( IPOS.GT.KBUFLEN )
     &        CALL ABOR1('TRLTOG: MESSAGE LONGER THAN KBUFLEN')
      ENDDO

! loop over the number of processors we need to communicate with

      DO WHILE( .NOT.LDONE )

        LDONE=.TRUE.

! Send loop.............................................................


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
            ISENDSET=IPROCA
            ITAG=MTAGLG+ISEND

!*   read data in Fourier array

            IPOS=0
            DO JFLD=1,KLATFLDS
!               loop over Fourier latitudes on this processor
!               which overlap with grid-point latitudes of the receiving processor
              IFIRSTLAT=MAX(NPTRLS(MYSETW),NFRSTLAT(ISENDSET))
              ILASTLAT =MIN(NPTRLS(MYSETW)+NULTPP(MYSETW)-1,
     &                      NLSTLAT(ISENDSET))

              DO JGL=IFIRSTLAT,ILASTLAT
!                 IGL identifies latitudes to be sent
                IGL=NPTRFRSTLAT(ISENDSET)+JGL-NFRSTLAT(ISENDSET)
                IGLL=JGL-NPTRLS(MYSETW)+1
                DO JL=NSTA(IGL,IPROCB)+NSTABUF(IGLL),
     &            NSTA(IGL,IPROCB)+NSTABUF(IGLL)+NONL(IGL,IPROCB)-1
                  IPOS=IPOS+1
                  ZCOMBUF(IPOS)=PGLAT(JL,JFLD)
                ENDDO
              ENDDO
            ENDDO

            IF(NPRCIDS(ISEND).NE.MYPROC
     &                    .AND.NGPSET(J,1).GT.0) THEN
              IF( IPOS.GT.0 )THEN
                CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,
     &                      NPRCIDS(ISEND),ITAG,0,0,0,IERR)
                IF(IERR.LT.0) CALL ABOR1(' TRLTOG : ERROR IN MPE_SEND')
              ENDIF
            ENDIF
            ISENT(J)=ISENT(J)+IPOS
          ENDIF
        ENDDO

!  Receive loop.........................................................
!       start with data on own processor
!       It is necessary to reorganise the data which stays on this processor
!       before it is destroyed in ZCOMBUF by data received
        J=MYPROC-1
        DO JLOOP=1,NPROC
          J=J+1
          IF(J.GT.NPROC) THEN
            J=J-NPROC
          ENDIF
          CALL PE2SET(J,IPROCA,IPROCB,JPRTRNS,IROCV)
          IRECVSET = IROCV

! Check if there is data to receive

          IF( IRECVTOT(J)-IRCVD(J).GT.0 )THEN

! There is data to receive, probe for a message

            IRECV=J
            ITAG=MTAGLG+MYPROC
            LWAIT=.FALSE.

            IFLD = 0
            DO JVAR=1,KVAR(IRECVSET)
              IFLD=IFLD+
     &             KFIELD(2,JVAR,IRECVSET)-KFIELD(1,JVAR,IRECVSET)+1
            ENDDO
            LRECV=(IFLD.GT.0 .AND.NGPTRRECV(JPRTRNS).GT.0).AND.
     &             NPRCIDS(IRECV).NE.MYPROC
            IF(LRECV) THEN
              LDONE=.FALSE.
              CALL MPE_PROBE(NPRCIDS(IRECV),ITAG,0,LWAIT,LEXIST,IERR)
              IF( IERR.LT.0 )CALL ABOR1('TRLTOG: ERROR IN MPE_PROBE')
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
                IF(IERR.LT.0) CALL ABOR1(' TRLTOG : ERROR IN MPE_RECV')

              ENDIF

!*   copy data from buffer to column structure

              IPOS=0
              DO JVAR=1,KVAR(IRECVSET)
                DO JFLD=KFIELD(1,JVAR,IRECVSET),KFIELD(2,JVAR,IRECVSET)
                  DO JBLK=1,NGPBLKS
                    IFIRST=NGPTRSEND(1,JBLK,JPRTRNS)
                    IF(IFIRST.GT.0) THEN
                      ILAST=NGPTRSEND(2,JBLK,JPRTRNS)
                      DO JK=IFIRST,ILAST
                        IPOS=IPOS+1
                        PGCOL(JK,JFLD,JBLK)=ZCOMBUF(IPOS)
                      ENDDO
                    ENDIF
                  ENDDO
                ENDDO
              ENDDO

              IF( LRECV.AND.ILRECV.NE.IPOS )THEN
                WRITE(NULOUT,*) MYPROC,' receiving ',
     &                          ILRECV,'expected ',IPOS
                CALL ABOR1(
     &                  'TRLTOG: RECEIVED MESSAGE OF INCORRECT LENGTH')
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
          CALL ABOR1('TRLTOG: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF


      RETURN
      END SUBROUTINE TRLTOG
