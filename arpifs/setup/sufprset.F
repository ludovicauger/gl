      SUBROUTINE SUFPRSET


      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NPROCL   ,NSTA     ,
     &            NONL     ,NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NFPSTA   ,
     &            NFPONL   ,NFPOFF   ,NFPSTLAT ,NFPSTLON ,NFPRSTLAT,
     &            NFPRSTLON,NFPSENDNUM,NFPRECVNUM,NAFPB1   ,NFRSTLOFF,
     &            MYFRSTACTLAT,MYLSTACTLAT
      USE YOMTAG   , ONLY : MTAGSLAG
      USE YOMMPI   , ONLY : MINTET
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,LOUTPUT  ,
     &            LMPDIAG
      USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGENG   ,
     &            NDGENL   ,NDLON
      USE YOMSC2   , ONLY : NFPWIDE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOENG

#ifdef DOC

!**** *SUFPRSET * - Routine to initialize parallel environment for FULL-POS
!                   necessary for horizontal interpolations. 
!                   Works with a lateral band of NFPWIDE latitudes in the halo. 

!                   Same computations as in SLRSET but quantities are based
!                   on NFPWIDE instead of NSLWIDE.

!                   For distributed memory computations are DM-local.
!                   This routine is called only if distributed memory.
!                   Not yet coded for LRPOLE=.T.

!     Purpose.
!     --------
!     initialise communication tables and test for FULL-POS horizontal 
!     interpolations.

!**   Interface.
!     ----------
!        *CALL* *SUFPRSET *

!        Explicit arguments :
!        --------------------
!         none

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      MPE_SEND, MPE_RECV.
!      Is called by SUFPCSET.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.
!        Documentation about distributed memory.

!     Author.
!     -------
!        K. YESSAD (MARCH 1997), after routine SLRSET. 

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     LOCAL:
      INTEGER IRTPRO(NAFPB1), ISTPRO(NAFPB1)
      INTEGER IXTPRO(NAFPB1), IXTLAT(NAFPB1), IXTLON(NAFPB1)
      INTEGER IFPBUF(NAFPB1), IPPROC(NDLON)
      INTEGER IPCNT(NPROCA*NPROCB)
      INTEGER ICOMBUF(2*NAFPB1)

!     ------------------------------------------------------------------

!        1. PRELIMINARY INITIALISATIONS.
!        -------------------------------

!     Set receive list length to zero, and process list to -1.

      IRLOAD=0
      ISLOAD=0

      DO JN=1,NAFPB1
        IFPBUF(JN)=-1
      ENDDO

!     Determine a-set range of interest, beware of split polar mimics,
!     which might increase the search range.

      IFL=MAX(MAX(NDGSAG,MYFRSTACTLAT-NFPWIDE)-NFRSTLOFF,-NFPWIDE)
      ILL=MIN(MIN(NDGENG,MYLSTACTLAT +NFPWIDE)-NFRSTLOFF,NDGENL+NFPWIDE)

      IFRSTASET=NPROCL(IFL+NFRSTLOFF)
      IF (IFRSTASET.GT.1) THEN
        IF (IFL+NFRSTLOFF.LE.NLSTLAT(IFRSTASET-1)) IFRSTASET=IFRSTASET-1
      ENDIF
      ILSTASET=NPROCL(ILL+NFRSTLOFF)
      IF (ILSTASET.LT.NPROCA) THEN
        IF (ILL+NFRSTLOFF.GE.NFRSTLAT(ILSTASET+1)) ILSTASET=ILSTASET+1
      ENDIF

!     Set blocks to loop over.

      DO JASET=IFRSTASET,ILSTASET

!       Determine maximum and minimum extent of data to consider
!       choice between halo and block sizes.

        IFRSTL=MAX(IFL,NFRSTLAT(JASET)-NFRSTLOFF)
        ILSTL =MIN(ILL,NLSTLAT (JASET)-NFRSTLOFF)

        DO JGLLOC=IFL,ILL

          IGLGLO=JGLLOC+NFRSTLOFF

!         Correct for poles.
!         Only option LRPOLE=.F. is coded.

          IF ((IGLGLO.LE.0).AND.(IGLGLO.GE.1-NDGSUR)) THEN
            ILAT=(1-IGLGLO)-NFRSTLOFF
          ELSEIF ((IGLGLO.GE.NDGLG+1).AND.(IGLGLO.LE.NDGLG+NDGSUR)) THEN
            ILAT=(2*NDGLG+1-IGLGLO)-NFRSTLOFF
          ELSE
            ILAT=JGLLOC
          ENDIF

!         Check within current range.

          IF (IFRSTL.LE.ILAT.AND.ILAT.LE.ILSTL) THEN
            IF (NFPONL(JGLLOC).NE.0) THEN
              ILATG=NPTRFRSTLAT(JASET)+ILAT+NFRSTLOFF-NFRSTLAT(JASET)
              DO JLON=1,NDLON
                IPPROC(JLON)=0
              ENDDO
              DO JROCB=1,NPROCB
                IGS=NSTA(ILATG,JROCB)
                IGF=IGS+NONL(ILATG,JROCB)-1
                DO JLA=IGS,IGF
                  IPPROC(JLA)=(JROCB-1)*NPROCA+JASET
                ENDDO
              ENDDO

!             Now set IFPBUF to contain processor numbers

              IDS=NFPSTA(JGLLOC)
              IDF=NFPONL(JGLLOC)+IDS-1
              ISTA=NFPOFF(JGLLOC)
              DO JLA=IDS,IDF
                IPASA=MOD(JLA-1+NLOENG(IGLGLO),NLOENG(IGLGLO))+1
                IF (IPPROC(IPASA).LT.0.OR.IPPROC(IPASA).GT.NPROC ) THEN
                  CALL ABOR1(' SUFPRSET : IPPROC(IPASA) INVALID')
                ENDIF
                IF (IPPROC(IPASA).GT.0) THEN
                  IFPBUF(JLA-IDS+ISTA+1)=IPPROC(IPASA)
                ENDIF
              ENDDO
            ENDIF
          ENDIF

        ENDDO

      ENDDO

!     Computes arrays IXTPRO, IXTLAT, IXTLON.

      DO JGLLOC=IFL,ILL
        IGLGLO=JGLLOC+NFRSTLOFF
        IDS=NFPSTA(JGLLOC)
        IDF=NFPONL(JGLLOC)+IDS-1
        IF (NFPONL(JGLLOC).NE.0) THEN
          ISTA=NFPOFF(JGLLOC)
          DO JD=IDS,IDF
            ISPROC=IFPBUF(JD-IDS+ISTA+1)
            IF (ISPROC.NE.MYPROC) THEN
              IDR=JD
              IDR=MOD(IDR-1+NLOENG(IGLGLO),NLOENG(IGLGLO))+1
              IRLOAD=IRLOAD+1
              IF( IRLOAD.GT.NAFPB1 )THEN
                CALL ABOR1(' SUFPRSET IXT ARRAYS TOO SMALL')
              ENDIF
              IXTPRO(IRLOAD)=ISPROC
              IF( IGLGLO.LT.NDGSAG.OR.IGLGLO.GT.NDGENG )THEN
                CALL ABOR1
     &           (' SUFPRSET: IGLGLO.LT.NDGSAG.OR.IGLGLO.GT.NDGENG')
              ENDIF
              IXTLAT(IRLOAD)=IGLGLO
              IF( IDR.LT.1.OR.IDR.GT.NLOENG(IGLGLO) )THEN
                CALL ABOR1
     &           (' SUFPRSET: IDR.LT.1.OR.IDR.GT.NLOENG(IGLGLO)')
              ENDIF
              IXTLON(IRLOAD)=IDR
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!        2. COMPUTES NFPRSTLAT AND NFPRSTLON.
!        ------------------------------------

!     Send receive list (lat,lon) to sending processors, but first
!     get receive list into ascending processor order.

      DO JROC=1,NPROCA*NPROCB
        IPCNT(JROC)=0
      ENDDO

      DO JVAL=1,IRLOAD
        IPCNT(IXTPRO(JVAL))=IPCNT(IXTPRO(JVAL))+1
      ENDDO

      IOFF=0
      DO JROC=1,NPROCA*NPROCB
        IF (IPCNT(JROC).NE.0) THEN
          DO JVAL=1,IRLOAD
            IF (IXTPRO(JVAL).EQ.JROC) THEN
              IOFF=IOFF+1
              IF( IOFF.GT.NAFPB1 )THEN
                CALL ABOR1(' SUFPRSET IRT/NRLST ARRAYS TOO SMALL')
              ENDIF
              IRTPRO   (IOFF)=IXTPRO(JVAL)
              NFPRSTLAT(IOFF)=IXTLAT(JVAL)
              NFPRSTLON(IOFF)=IXTLON(JVAL)
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!        3. COMPUTES NFPSTLAT AND NFPSTLON.
!        ----------------------------------

      IF (NPROC.GT.1) THEN

!        Now send recv list to processors my processor wants halo data from,
!        for other processors send a one word message to indicate no halo
!        data required.

        IOFF=0
        DO JROC=1,NPROCA*NPROCB
          IF (IPCNT(JROC).NE.0) THEN
            IPOS=0
            DO JR=1,IPCNT(JROC)
              IOFF=IOFF+1
              IPOS=IPOS+1
              ICOMBUF(IPOS)=NFPRSTLAT(IOFF)
              IPOS=IPOS+1
              ICOMBUF(IPOS)=NFPRSTLON(IOFF)
            ENDDO
            IF ( IPOS.GT.2*NAFPB1 ) THEN
              CALL ABOR1(' SUFPRSET ICOMBUF ARRAY TOO SMALL ON SEND')
            ENDIF
            ITAG=MTAGSLAG
            CALL MPE_SEND(ICOMBUF,IPOS,MINTET,NPRCIDS(JROC),
     &       ITAG,0,0,0,IERR)
            IF (IERR.LT.0) THEN
              CALL ABOR1(' SUFPRSET: ERROR IN MPE_SEND MY RECV INFO')
            ENDIF
          ELSE
            ITAG=MTAGSLAG
            ILEN=1
            ICOMBUF(1)=-999999999
            CALL MPE_SEND(ICOMBUF,ILEN,MINTET,NPRCIDS(JROC),
     &       ITAG,0,0,0,IERR)
            IF (IERR.LT.0) THEN
              CALL ABOR1(' SUFPRSET: ERROR IN MPE_SEND NULL INFO')
            ENDIF
          ENDIF
        ENDDO

!        Now receive send list.

        DO JROC=1,NPROCA*NPROCB
          ITAG=MTAGSLAG
          ILEN=NAFPB1*2
          CALL MPE_RECV(ICOMBUF,ILEN,MINTET,NPRCIDS(JROC),
     &     ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
          IF (IERR.LT.0) THEN
            CALL ABOR1(' SUFPRSET: ERROR IN MPE_RECV MY SEND INFO')
          ENDIF
          IF ( ILRECV.GT.1 ) THEN
            IF ( MOD(ILRECV,2).NE.0 ) THEN
              CALL ABOR1
     &         (' SUFPRSET: MESSAGE LENGTH NOT A MULTIPLE OF 2')
            ENDIF
            IPOS=0
            DO JS=1,ILRECV/2
              ISLOAD=ISLOAD+1
              IF ( ISLOAD.GT.2*NAFPB1 ) THEN
                CALL ABOR1(' SUFPRSET: IST/NFPST ARRAYS TOO SMALL')
              ENDIF
              ISTPRO(ISLOAD)=JROC
              IPOS=IPOS+1
              NFPSTLAT(ISLOAD)=ICOMBUF(IPOS)
              IPOS=IPOS+1
              NFPSTLON(ISLOAD)=ICOMBUF(IPOS)
            ENDDO
            IF ( IPOS.GT.2*NAFPB1 ) THEN
              CALL ABOR1
     &         (' SUFPRSET: ICOMBUF ARRAY TOO SMALL ON RECEIVE')
            ENDIF
          ENDIF
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!        4. COMPUTES NFPSENDNUM AND NFPRECVNUM; FINAL PRINTS.
!        ----------------------------------------------------

!     Optional diagnostic output of message tables.

      IF (LOUTPUT.AND.LMPDIAG) WRITE(NULOUT,*) ' BUFFER SIZES ',ISLOAD,
     &   IRLOAD

!     Sort into table pointers.

      DO JROC=1,NPROCA*NPROCB+1
        NFPSENDNUM(JROC)=0
        NFPRECVNUM(JROC)=0
      ENDDO

      IF (ISLOAD.GT.0) THEN
        DO JVAL=1,ISLOAD
          IF (LOUTPUT.AND.LMPDIAG) 
     &     WRITE(NULOUT,FMT='(1X,A8,I4,1X,I4,1X,I4,1X,I4)')
     &     ' STABLE ',JVAL,ISTPRO(JVAL),
     &     NFPSTLAT(JVAL),NFPSTLON(JVAL)
          NFPSENDNUM(ISTPRO(JVAL))=NFPSENDNUM(ISTPRO(JVAL))+1
        ENDDO
      ENDIF

      IF (IRLOAD.GT.0) THEN
        DO JVAL=1,IRLOAD
          IF (LOUTPUT.AND.LMPDIAG)
     &     WRITE(NULOUT,FMT='(1X,A8,I4,1X,I4,1X,I4,1X,I4)')
     &     ' RTABLE ',JVAL,IRTPRO(JVAL),
     &     NFPRSTLAT(JVAL),NFPRSTLON(JVAL)
          NFPRECVNUM(IRTPRO(JVAL))=NFPRECVNUM(IRTPRO(JVAL))+1
        ENDDO
      ENDIF

      IRPT=1
      ISPT=1
      ISMAX=-1
      ISMIN=ISLOAD
      IRMAX=-1
      IRMIN=IRLOAD
      IRNC=0
      ISNC=0

      DO JROC=1,NPROCA*NPROCB
        IF (LOUTPUT.AND.LMPDIAG) WRITE(NULOUT,*) ' PROCESSOR ',MYPROC,
     &      JROC,' SENDS ',NFPSENDNUM(JROC),' RECVS ',NFPRECVNUM(JROC)

        IF (NFPRECVNUM(JROC).GT.0) THEN
          IRNC=IRNC+1
          IF (NFPRECVNUM(JROC).GT.IRMAX) IRMAX=NFPRECVNUM(JROC)
          IF (NFPRECVNUM(JROC).LT.IRMIN) IRMIN=NFPRECVNUM(JROC)
        ENDIF
        IF (NFPSENDNUM(JROC).GT.0) THEN
          ISNC=ISNC+1
          IF (NFPSENDNUM(JROC).GT.ISMAX) ISMAX=NFPSENDNUM(JROC)
          IF (NFPSENDNUM(JROC).LT.ISMIN) ISMIN=NFPSENDNUM(JROC)
        ENDIF
        IRSET=IRPT
        IRPT=IRPT+NFPRECVNUM(JROC)
        NFPRECVNUM(JROC)=IRSET
        ISSET=ISPT
        ISPT=ISPT+NFPSENDNUM(JROC)
        NFPSENDNUM(JROC)=ISSET
      ENDDO
      NFPRECVNUM(NPROCA*NPROCB+1)=IRPT
      NFPSENDNUM(NPROCA*NPROCB+1)=ISPT

      IF (LOUTPUT.AND.LMPDIAG) THEN
        WRITE(NULOUT,*) ' MINFO TOTAL SEND SIZE ',ISPT
        WRITE(NULOUT,*) ' MINFO TOTAL RECV SIZE ',IRPT
        WRITE(NULOUT,*) ' MINFO SEND ',ISNC,' MAX/MIN ',ISMAX,ISMIN
        WRITE(NULOUT,*) ' MINFO RECV ',IRNC,' MAX/MIN ',IRMAX,IRMIN

        DO JROC=1,NPROCA*NPROCB+1
          WRITE(NULOUT,*) ' PROCESSOR POINTER ',MYPROC,JROC,' SENDS ',
     &     NFPSENDNUM(JROC),' RECVS ',NFPRECVNUM(JROC)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPRSET
