      SUBROUTINE SLRSET(CDSL,KSLWIDE,KASLB1,KSLRPTSUR,KSLSPTSUR,
     & KSLSTA,KSLONL,KSLOFF,
     & KSLPROCS,KSLMPBUFSZ,KSLRPT,KSLSPT,
     & KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM)


      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NPROCG   ,NSTA     ,
     &            NONL     ,NPTRFRSTLAT,NFRSTLAT,NLSTLAT ,
     &            NFRSTLOFF,
     &            MYFRSTACTLAT,MYLSTACTLAT,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGSLAG
      USE YOMMPI   , ONLY : MINTET
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRINTLEV,
     &            LOUTPUT  ,LMPDIAG  ,LALLOPR  ,LELAM
      USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGENG   ,
     &            NDGSAL   ,NDGENL   ,NDGUXG   ,NDGUXL   ,NDLON
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOENG

#ifdef DOC

!**** *SLRSET * - Routine to initialize parallel environment
!                 necessary for horizontal interpolations. 
!                 Works with a lateral band of KSLWIDE latitudes in the halo. 

!                 For distributed memory computations are DM-local.
!                 This routine is called only if distributed memory.
!                 Called only if NPROC>1.

!     Purpose.
!     --------
!     initialise communication tables and test for horizontal 
!     interpolations.

!**   Interface.
!     ----------
!        *CALL* *SLRSET *

!        Explicit arguments :
!        --------------------
!         INPUT:
!          CDSL        - two letter code, ex:
!                        'SL': initialisation of environment based on NSLWIDE.
!                        'FP': initialisation of environment based on NFPWIDE.
!          KSLWIDE     - number of rows the model lagged part runs behind.
!          KASLB1      - local inner dimension of interpolation buffer.
!          KSLRPTSUR   - integer > or = KSLRPT already computed in SUSC2.
!          KSLSPTSUR   - integer > or = KSLSPT already computed in SUSC2.
!          KSLSTA      - interpolation buffer start position of grid columns.
!          KSLONL      - interpolation buffer number of grid column on latitudes
!          KSLOFF      - interpolation buffer offset to start of each row in.
!
!         OUTPUT:
!          KSLPROCS    - number of processors to communicate with.
!          KSLMPBUFSZ  - communications buffer size.
!          KSLRPT      - dimension for KSLRECVPOS.
!                        The number of columns received from other PE's when
!                        computing the halo for interpolations.
!          KSLSPT      - dimension for KSLSENDPOS.
!                        The number of columns sent to other PE's when
!                        computing the halo for interpolations.
!          KSLSENDPOS  - the addresses within the interpolation buffer
!                        of point sent from this PE.
!          KSLRECVPOS  - the addresses within the interpolation buffer
!                        of point received on this PE.
!          KSENDPTR    - pointer to the first point for each of the PE's
!                        that has to receive interpolation halo-data from
!                        this. Used for addressing KSLSENDPOS().
!          KRECVPTR    - pointer to the first point for each of the PE's
!                        that are sending interpolation halo-data to this PE.
!                        Used for addressing KSLRECVPOS().
!          KSLCOMM     - list of the processors this processor has to
!                        communicate with.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      MPE_SEND, MPE_RECV.
!      Is called by SLCSET.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.
!        Documentation about distributed memory.

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        K. YESSAD (JAN 1998), after routine SLRSET of Lars ISAKSEN
!         and routine SUFPRSET. 
!        K. YESSAD (JUNE 1998): adaptation to ALADIN; 
!         merge of SLRSET and ESLRSET.

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     DUMMY:
      CHARACTER*2,INTENT(IN) :: CDSL
      INTEGER, INTENT(IN) :: KSLWIDE
      INTEGER, INTENT(IN) :: KASLB1
      INTEGER, INTENT(IN) :: KSLRPTSUR,KSLSPTSUR
      INTEGER, INTENT(IN) :: KSLSTA(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
      INTEGER, INTENT(IN) :: KSLONL(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
      INTEGER, INTENT(IN) :: KSLOFF(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
      INTEGER, INTENT(OUT) :: KSLPROCS
      INTEGER, INTENT(OUT) :: KSLMPBUFSZ
      INTEGER, INTENT(OUT) :: KSLRPT,KSLSPT
      INTEGER, INTENT(OUT) :: KSLSENDPOS(KSLSPTSUR)
      INTEGER, INTENT(OUT) :: KSLRECVPOS(KSLRPTSUR)
      INTEGER, INTENT(OUT) :: KSENDPTR(NPROC+1)
      INTEGER, INTENT(OUT) :: KRECVPTR(NPROC+1)
      INTEGER, INTENT(OUT) :: KSLCOMM(NPROC)
!     LOCAL:
      INTEGER IRTPRO(KASLB1), ISTPRO(KASLB1)
      INTEGER IXTPRO(KASLB1), IXTLAT(KASLB1), IXTLON(KASLB1)
      INTEGER ISLBUF(KASLB1), IPPROC(NDLON)
      INTEGER IPCNT(NPROC)
      INTEGER ICOMBUF(2*KASLB1)
      INTEGER IRLSTLON(KASLB1),IRLSTLAT(KASLB1)
      INTEGER ISLSTLON(2*KASLB1),ISLSTLAT(2*KASLB1)
      INTEGER ISENDNUM(NPROC+1),IRECVNUM(NPROC+1)

!     ------------------------------------------------------------------

!        1. PRELIMINARY INITIALISATIONS.
!        -------------------------------

!     Test NPROC > 1; if NPROC=1 most of the following computations are
!      useless and may abort due to the use of unitialised variables, 
!      the remaining (scalar) useful variables are computed in SLCSET.

      IF (NPROC.EQ.1) CALL ABOR1(' SLRSET: NPROC MUST BE > 1 ')

!     Quantities depending on LELAM.

      IF (LELAM .AND. (CDSL.EQ.'SL')) THEN
        IDGENL=NDGUXL
        IDGENG=NDGUXG
      ELSE
        IDGENL=NDGENL
        IDGENG=NDGENG
      ENDIF  

!     Set receive list length to zero, and process list to -1.

      IRLOAD=0
      ISLOAD=0

      DO JN=1,KASLB1
        ISLBUF(JN)=-1
      ENDDO

!     Determine a-set range of interest, beware of split polar mimics,
!     which might increase the search range.

      IFL=MAX(MAX(NDGSAG,MYFRSTACTLAT-KSLWIDE)-NFRSTLOFF,-KSLWIDE)
      ILL=MIN(MIN(IDGENG,MYLSTACTLAT +KSLWIDE)-NFRSTLOFF,IDGENL+KSLWIDE)
      IF (IFL+NFRSTLOFF.LT.NDGSAG .OR. IFL+NFRSTLOFF.GT.IDGENG) THEN
        CALL ABOR1(' SLRSET: IFL IS OUT OF BOUNDS ')
      ENDIF
      IF (ILL+NFRSTLOFF.LT.NDGSAG .OR. ILL+NFRSTLOFF.GT.IDGENG) THEN
        CALL ABOR1(' SLRSET: ILL IS OUT OF BOUNDS ')
      ENDIF

      IFRSTASET=NPROCG(IFL+NFRSTLOFF)
      IF (IFRSTASET.GT.1) THEN
        IF (IFL+NFRSTLOFF.LE.NLSTLAT(IFRSTASET-1)) IFRSTASET=IFRSTASET-1
      ENDIF
      ILSTASET=NPROCG(ILL+NFRSTLOFF)
      IF (ILSTASET.LT.NPRGPNS) THEN
        IF (ILL+NFRSTLOFF.GE.NFRSTLAT(ILSTASET+1)) ILSTASET=ILSTASET+1
      ENDIF
      IF (IFRSTASET.LT.0 .OR. IFRSTASET.GT.NPROC) THEN
        CALL ABOR1(' SLRSET: IFRSTASET OUT OF BOUNDS ')
      ENDIF
      IF (ILSTASET.LT.0 .OR. ILSTASET.GT.NPROC) THEN
        CALL ABOR1(' SLRSET: ILSTASET OUT OF BOUNDS ')
      ENDIF

!     Set blocks to loop over. Computes ISLBUF.

      DO JASET=IFRSTASET,ILSTASET

!       Determine maximum and minimum extent of data to consider
!       choice between halo and block sizes.

        IFRSTL=MAX(IFL,NFRSTLAT(JASET)-NFRSTLOFF)
        ILSTL =MIN(ILL,NLSTLAT (JASET)-NFRSTLOFF)

        DO JGLLOC=IFL,ILL

          IGLGLO=JGLLOC+NFRSTLOFF

!         Correct for extra-polar latitudes.

          LLNOR=(IGLGLO.GE.NDGSAG).AND.(IGLGLO.LE.0).AND.(.NOT.LELAM)
          LLSUD=
     &     (IGLGLO.GE.NDGLG+1).AND.(IGLGLO.LE.IDGENG).AND.(.NOT.LELAM)
          IF (LLNOR) THEN
            ILAT=1-IGLGLO-NFRSTLOFF
          ELSEIF (LLSUD) THEN
            ILAT=2*NDGLG+1-IGLGLO-NFRSTLOFF
          ELSE
            ILAT=JGLLOC
          ENDIF

!         Check within current range.

          IF (IFRSTL.LE.ILAT.AND.ILAT.LE.ILSTL) THEN
            IF (KSLONL(JGLLOC).NE.0) THEN
              ILATG=NPTRFRSTLAT(JASET)+ILAT+NFRSTLOFF-NFRSTLAT(JASET)
              DO JLON=1,NDLON
                IPPROC(JLON)=0
              ENDDO
              DO JROCB=1,NPRGPEW
                CALL SET2PE(IPROC,JASET,JROCB,0,0)
                IGS=NSTA(ILATG,JROCB)
                IGF=IGS+NONL(ILATG,JROCB)-1
                DO JLA=IGS,IGF
                  IPPROC(JLA)=IPROC
                ENDDO
              ENDDO

!             Now set ISLBUF to contain processor numbers

              IDS=KSLSTA(JGLLOC)
              IDF=KSLONL(JGLLOC)+IDS-1
              ISTA=KSLOFF(JGLLOC)
              DO JLA=IDS,IDF
                IPASA=MOD(JLA-1+NLOENG(IGLGLO),NLOENG(IGLGLO))+1
                IF (IPPROC(IPASA).GT.0) THEN
                  ISLBUF(JLA-IDS+ISTA+1)=IPPROC(IPASA)
                ENDIF
              ENDDO
            ENDIF
          ENDIF

        ENDDO

      ENDDO

!     Computes arrays IXTPRO, IXTLAT, IXTLON.

      DO JGLLOC=IFL,ILL
        IGLGLO=JGLLOC+NFRSTLOFF
        IDS=KSLSTA(JGLLOC)
        IDF=KSLONL(JGLLOC)+IDS-1
        IF (KSLONL(JGLLOC).NE.0) THEN
          ISTA=KSLOFF(JGLLOC)
          DO JD=IDS,IDF
            ISPROC=ISLBUF(JD-IDS+ISTA+1)
            IF (ISPROC.NE.MYPROC) THEN
              IDR=MOD(JD-1+NLOENG(IGLGLO),NLOENG(IGLGLO))+1
              IRLOAD=IRLOAD+1
              IF( IRLOAD.GT.KASLB1 )THEN
                CALL ABOR1(' SLRSET IXT ARRAYS TOO SMALL')
              ENDIF
              IXTPRO(IRLOAD)=ISPROC
              IXTLAT(IRLOAD)=IGLGLO
              IXTLON(IRLOAD)=IDR
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!        2. COMPUTES IPCNT, IRTPRO, IRLSTLAT AND IRLSTLON.
!        -------------------------------------------------

!     Send receive list (lat,lon) to sending processors, but first
!     get receive list into ascending processor order.

      DO JROC=1,NPROC
        IPCNT(JROC)=0
      ENDDO

      DO JVAL=1,IRLOAD
        IPCNT(IXTPRO(JVAL))=IPCNT(IXTPRO(JVAL))+1
      ENDDO

      DO JROC=1,NPROC
        IF (IPCNT(JROC).GT.KASLB1) THEN
          CALL ABOR1(' SLRSET: KASLB1 HAS AN INSUFFICIENT VALUE ')
        ENDIF
      ENDDO

      IOFF=0
      DO JROC=1,NPROC
        IF (IPCNT(JROC).NE.0) THEN
          DO JVAL=1,IRLOAD
            IF (IXTPRO(JVAL).EQ.JROC) THEN
              IOFF=IOFF+1
              IF( IOFF.GT.KASLB1 )THEN
                CALL ABOR1(' SLRSET IRT/IRLST ARRAYS TOO SMALL')
              ENDIF
              IRTPRO  (IOFF)=IXTPRO(JVAL)
              IRLSTLAT(IOFF)=IXTLAT(JVAL)
              IRLSTLON(IOFF)=IXTLON(JVAL)
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!     Optional prints

      IF (LOUTPUT.AND.LMPDIAG) THEN
        WRITE(NULOUT,*) ' BUFFER SIZE IRLOAD: ',IRLOAD
        DO JVAL=1,IRLOAD
          WRITE(NULOUT,FMT='(1X,A8,I4,1X,I4,1X,I4,1X,I4)')
     &     ' RTABLE ',JVAL,IRTPRO(JVAL),
     &     IRLSTLAT(JVAL),IRLSTLON(JVAL)
        ENDDO
        CALL FLUSH(NULOUT)
      ENDIF

!     ------------------------------------------------------------------

!        3. COMPUTES ISLOAD, ISTPRO, ISLSTLAT AND ISLSTLON.
!        --------------------------------------------------


!     Now send recv list to processors my processor wants halo data from,
!     for other processors send a one word message to indicate no halo
!     data required.

      IOFF=0
      DO JROC=1,NPROC
        IF (IPCNT(JROC).NE.0) THEN
          IPOS=0
          DO JR=1,IPCNT(JROC)
            IOFF=IOFF+1
            IPOS=IPOS+1
            ICOMBUF(IPOS)=IRLSTLAT(IOFF)
            IPOS=IPOS+1
            ICOMBUF(IPOS)=IRLSTLON(IOFF)
          ENDDO
          ITAG=MTAGSLAG
          CALL MPE_SEND(ICOMBUF,IPOS,MINTET,NPRCIDS(JROC),
     &     ITAG,0,0,0,IERR)
          IF (IERR.LT.0) THEN
            CALL ABOR1(' SLRSET: ERROR IN MPE_SEND MY RECV INFO')
          ENDIF
        ELSE
          ITAG=MTAGSLAG
          ILEN=1
          ICOMBUF(1)=-999999999
          CALL MPE_SEND(ICOMBUF,ILEN,MINTET,NPRCIDS(JROC),
     &     ITAG,0,0,0,IERR)
          IF (IERR.LT.0) THEN
            CALL ABOR1(' SLRSET: ERROR IN MPE_SEND NULL INFO')
          ENDIF
        ENDIF
      ENDDO

!     Now receive send list.

      DO JROC=1,NPROC
        ITAG=MTAGSLAG
        ILEN=KASLB1*2
        CALL MPE_RECV(ICOMBUF,ILEN,MINTET,NPRCIDS(JROC),
     &   ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
        IF (IERR.LT.0) THEN
          CALL ABOR1(' SLRSET: ERROR IN MPE_RECV MY SEND INFO')
        ENDIF
        IF ( ILRECV.GT.1 ) THEN
          IF ( MOD(ILRECV,2).NE.0 ) THEN
            CALL ABOR1
     &       (' SLRSET: MESSAGE LENGTH NOT A MULTIPLE OF 2')
          ENDIF
          IF ( ILRECV.GT.2*KASLB1 ) THEN
            CALL ABOR1
     &       (' SLRSET: MESSAGE LENGTH TOO BIG (KASLB1 INSUFFICIENT) ')
          ENDIF
          IPOS=0
          DO JS=1,ILRECV/2
            ISLOAD=ISLOAD+1
            IF ( ISLOAD.GT.2*KASLB1 ) THEN
              CALL ABOR1(' SLRSET: IST/ISLST ARRAYS TOO SMALL')
            ENDIF
            ISTPRO(ISLOAD)=JROC
            IPOS=IPOS+1
            ISLSTLAT(ISLOAD)=ICOMBUF(IPOS)
            IPOS=IPOS+1
            ISLSTLON(ISLOAD)=ICOMBUF(IPOS)
          ENDDO
        ENDIF
      ENDDO

!     Optional prints

      IF (LOUTPUT.AND.LMPDIAG) THEN
        WRITE(NULOUT,*) ' BUFFER SIZE ISLOAD: ',ISLOAD
        DO JVAL=1,ISLOAD
          WRITE(NULOUT,FMT='(1X,A8,I4,1X,I4,1X,I4,1X,I4)')
     &     ' STABLE ',JVAL,ISTPRO(JVAL),
     &     ISLSTLAT(JVAL),ISLSTLON(JVAL)
        ENDDO
        CALL FLUSH(NULOUT)
      ENDIF

!     ------------------------------------------------------------------

!        4. COMPUTES ISENDNUM AND IRECVNUM; FINAL PRINTS.
!        ----------------------------------------------------

!     Sort into table pointers.

      DO JROC=1,NPROC+1
        ISENDNUM(JROC)=0
        IRECVNUM(JROC)=0
      ENDDO

      DO JVAL=1,ISLOAD
        ISENDNUM(ISTPRO(JVAL))=ISENDNUM(ISTPRO(JVAL))+1
      ENDDO

      DO JVAL=1,IRLOAD
        IRECVNUM(IRTPRO(JVAL))=IRECVNUM(IRTPRO(JVAL))+1
      ENDDO

      IRPT=1
      ISPT=1
      ISEMAX=-1
      ISEMIN=ISLOAD
      IREMAX=-1
      IREMIN=IRLOAD
      IRNC=0
      ISNC=0

      DO JROC=1,NPROC
        IF (LOUTPUT.AND.LMPDIAG) WRITE(NULOUT,*) ' PROCESSOR ',MYPROC,
     &      JROC,' SENDS ',ISENDNUM(JROC),' RECVS ',IRECVNUM(JROC)

        IF (IRECVNUM(JROC).GT.0) THEN
          IRNC=IRNC+1
          IF (IRECVNUM(JROC).GT.IREMAX) IREMAX=IRECVNUM(JROC)
          IF (IRECVNUM(JROC).LT.IREMIN) IREMIN=IRECVNUM(JROC)
        ENDIF
        IF (ISENDNUM(JROC).GT.0) THEN
          ISNC=ISNC+1
          IF (ISENDNUM(JROC).GT.ISEMAX) ISEMAX=ISENDNUM(JROC)
          IF (ISENDNUM(JROC).LT.ISEMIN) ISEMIN=ISENDNUM(JROC)
        ENDIF
        IRSET=IRPT
        IRPT=IRPT+IRECVNUM(JROC)
        IRECVNUM(JROC)=IRSET
        ISSET=ISPT
        ISPT=ISPT+ISENDNUM(JROC)
        ISENDNUM(JROC)=ISSET
      ENDDO
      IRECVNUM(NPROC+1)=IRPT
      ISENDNUM(NPROC+1)=ISPT
      KSLRPT=IRPT-1
      KSLSPT=ISPT-1

      IF (LOUTPUT.AND.LMPDIAG) THEN
        WRITE(NULOUT,*) ' MINFO TOTAL SEND SIZE ',ISPT
        WRITE(NULOUT,*) ' MINFO TOTAL RECV SIZE ',IRPT
        WRITE(NULOUT,*) ' MINFO SEND ',ISNC,' MAX/MIN ',ISEMAX,ISEMIN
        WRITE(NULOUT,*) ' MINFO RECV ',IRNC,' MAX/MIN ',IREMAX,IREMIN

        DO JROC=1,NPROC+1
          WRITE(NULOUT,*) ' PROCESSOR POINTER ',MYPROC,JROC,' SENDS ',
     &     ISENDNUM(JROC),' RECVS ',IRECVNUM(JROC)
        ENDDO
        CALL FLUSH(NULOUT)
      ENDIF

!     ------------------------------------------------------------------

!        5. COMPUTES KSLPROCS AND QUANTITIES DEPENDING ON KSLPROCS.
!        ----------------------------------------------------------

!     Determine how many processors we need to communicate with.
!     Initialise KSLCOMM data structure to contain the list of processors
!     we need to communicate with (either send or receive).

      ISLPROCS=0
      DO JROC=1,NPROC
        IF( IRECVNUM(JROC+1)-IRECVNUM(JROC).GT.0 .OR.
     &      ISENDNUM(JROC+1)-ISENDNUM(JROC).GT.0 )THEN
          ISLPROCS=ISLPROCS+1
          KSLCOMM(ISLPROCS)=JROC
          KRECVPTR(ISLPROCS+1)=IRECVNUM(JROC+1)
          KRECVPTR(ISLPROCS)=IRECVNUM(JROC)
          KSENDPTR(ISLPROCS+1)=ISENDNUM(JROC+1)
          KSENDPTR(ISLPROCS)=ISENDNUM(JROC)
        ENDIF
      ENDDO
      KSLPROCS=ISLPROCS

!     If the requested point is on a polar mimic latitude, the data is
!     extracted from a latitude within the real range 1 to NDGLG (ISLAT).
 
      DO JNUM=1,KSENDPTR(KSLPROCS+1)-1
        IGLGLO=ISLSTLAT(JNUM)
        LLNOR=(IGLGLO.GE.NDGSAG).AND.(IGLGLO.LE.0).AND.(.NOT.LELAM)
        LLSUD=
     &   (IGLGLO.GE.NDGLG+1).AND.(IGLGLO.LE.IDGENG).AND.(.NOT.LELAM)
        IF (LLNOR) THEN
          ISLAT=1-IGLGLO-NFRSTLOFF
        ELSEIF (LLSUD) THEN
          ISLAT=2*NDGLG+1-IGLGLO-NFRSTLOFF
        ELSE
          ISLAT=IGLGLO-NFRSTLOFF
        ENDIF
        KSLSENDPOS(JNUM)=KSLOFF(ISLAT)+ISLSTLON(JNUM)-KSLSTA(ISLAT)+1
      ENDDO

      DO JNUM=1,KRECVPTR(KSLPROCS+1)-1
        IRLATG=IRLSTLAT(JNUM)
        IRLAT=IRLATG-NFRSTLOFF
        KSLRECVPOS(JNUM)= MOD(IRLSTLON(JNUM)-KSLSTA(IRLAT)+
     &                  NLOENG(IRLATG),NLOENG(IRLATG))+KSLOFF(IRLAT)+1
      ENDDO

!     Find out the maximum of KSLPROCS over all processors on master
!     processor and update on all processors.

      IF( MYPROC.EQ.1 )THEN
        ISLPROCSMX=KSLPROCS
        ITAG=MTAGSLAG+1
        ILEN=1
        DO JROC=2,NPROC
          CALL MPE_RECV(ICOMBUF,ILEN,MINTET,NPRCIDS(JROC),
     &                  ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
          IF (IERR.LT.0) THEN
            CALL ABOR1(' SLRSET: ERROR IN MPE_RECV KSLPROCS MASTER')
          ENDIF
          ISLPROCSMX=MAX(ISLPROCSMX,ICOMBUF(1))
        ENDDO
        ITAG=MTAGSLAG+2
        ICOMBUF(1)=ISLPROCSMX
        DO JROC=2,NPROC
          CALL MPE_SEND(ICOMBUF,ILEN,MINTET,NPRCIDS(JROC),
     &                  ITAG,0,0,0,IERR)
          IF (IERR.LT.0) THEN
            CALL ABOR1(' SLRSET: ERROR IN MPE_SEND KSLPROCS MASTER')
          ENDIF
        ENDDO
      ELSE
        ITAG=MTAGSLAG+1
        ILEN=1
        ICOMBUF(1)=KSLPROCS
        CALL MPE_SEND(ICOMBUF,ILEN,MINTET,NPRCIDS(1),
     &                ITAG,0,0,0,IERR)
        IF (IERR.LT.0) THEN
          CALL ABOR1(' SLRSET: ERROR IN MPE_SEND KSLPROCS SLAVE')
        ENDIF
        ITAG=MTAGSLAG+2
        CALL MPE_RECV(ICOMBUF,ILEN,MINTET,NPRCIDS(1),
     &                ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
        IF (IERR.LT.0) THEN
          CALL ABOR1(' SLRSET: ERROR IN MPE_RECV KSLPROCS SLAVE')
        ENDIF
        ISLPROCSMX=ICOMBUF(1)
      ENDIF

      IF( ISLPROCSMX.LE.0 )THEN
        CALL ABOR1(' SLRSET: ERROR, ISLPROCSMX.LE.0')
      ENDIF

      KSLMPBUFSZ=NCOMBFLEN/(3*ISLPROCSMX-1)

      IF (LOUTPUT) THEN
        WRITE(NULOUT,'(" SLRSET: N",A2,"PROCS=",I6)') CDSL,KSLPROCS
        WRITE(NULOUT,'(" SLRSET: N",A2,"MPBUFSZ=",I9)') CDSL,KSLMPBUFSZ
        WRITE(NULOUT,'(" SLRSET: N",A2,"RPT=",I9)') CDSL,KSLRPT
        WRITE(NULOUT,'(" SLRSET: N",A2,"SPT=",I9)') CDSL,KSLSPT
        WRITE(NULOUT,'(" SLRSET: N",A2,"COMM=")') CDSL
        WRITE(NULOUT,'(10(1X,I6))') KSLCOMM(1:KSLPROCS)
        IF (LMPDIAG) THEN
          WRITE(NULOUT,'(" SLRSET: N",A2,"SENDPOS=")') CDSL
          WRITE(NULOUT,'(10(1X,I6))') KSLSENDPOS(1:KSLSPT)
          WRITE(NULOUT,'(" SLRSET: N",A2,"RECVPOS=")') CDSL
          WRITE(NULOUT,'(10(1X,I6))') KSLRECVPOS(1:KSLRPT)
        ENDIF
        IF (CDSL.EQ.'SL') THEN
          WRITE(NULOUT,'(" SLRSET: NSENDPTR=")')
          WRITE(NULOUT,'(10(1X,I6))') KSENDPTR(1:KSLPROCS+1)
          WRITE(NULOUT,'(" SLRSET: NRECVPTR=")')
          WRITE(NULOUT,'(10(1X,I6))') KRECVPTR(1:KSLPROCS+1)
        ELSE IF (CDSL.EQ.'FP') THEN
          WRITE(NULOUT,'(" SLRSET: NFPSENDPTR=")')
          WRITE(NULOUT,'(10(1X,I6))') KSENDPTR(1:KSLPROCS+1)
          WRITE(NULOUT,'(" SLRSET: NFPRECVPTR=")')
          WRITE(NULOUT,'(10(1X,I6))') KRECVPTR(1:KSLPROCS+1)
        ENDIF
        IF (LMPDIAG) CALL FLUSH(NULOUT)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SLRSET
