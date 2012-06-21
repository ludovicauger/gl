      SUBROUTINE CAEXCO
!****-------------------------------------------------------------------
!**** *CAEXCO* - exchange obs to have useful obs for next CANARI
!****             computations.
!****-------------------------------------------------------------------
!     Interface.
!     ----------
!        *CALL* *CAEXCO

!     Method.  Build up some global tables. Find out which observations
!     -------  in the global tables are useful for the following
!              computations in my processor.
!              N.B. Does not yet work for NPROCB > 1.

!     Externals.   
!     ---------- 

!     Author.
!     -------
!        Denis Paradis *MF*

!     Modifications.
!     --------------
!        Original   : 97-10-10
!        Radi AJJAJI: 98-06-20 Implementation of Canari/Aladin case.
!****-------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,LALLOPR,LELAM
      USE YOMCST   , ONLY : RPI
      USE YOMANCS  , ONLY : RMDI
      USE YOMDIM   , ONLY : NDGLG    ,NDGENL   ,NDGUN    ,NDGUX    ,
     &                                          NDLUN    ,NDLUX
      USE YEMGEO   , ONLY : ELAT1    ,ELAT2    ,ELON1    ,ELON2 
      USE YOMDIMO  , ONLY : NOBTOT   ,NOBTOTG  ,NOBTOTM
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYLATS
      USE YOMMPI   , ONLY : MINTET   ,MREALT
      USE YOMLEG   , ONLY : RLATIG
      USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1   ,MOBDD2
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMOTP   ,NCMLAT   ,NCMSTD   ,
     &            NCMLON   ,NCMSID   ,NCMSID2  ,NCMSID3  ,NCMSID4  ,
     &            NCMSID5  ,NCMSID6  ,NCMSID7  ,NCMSID8  ,NCMOCH   
      USE YOMGLOBS , ONLY : NOBTOTP  ,
     &            NTSLTOBP ,NSTAGLOBS,RLATOBS  ,RLONOBS  ,NPROCOBS
      USE YOMGLOBS1, ONLY : NOBSUSE  ,RTLAOBS  ,RTLOOBS  ,NADDROBS ,
     &            NLENGOBS
      USE YOMECTAB , ONLY : NTSLPT
      USE YOMTAG   , ONLY : MTAGGLOBSI,MTAGGLOBSR
      USE QACTEX   , ONLY : LAECHK   ,LAEPDS   ,LAEUVT   ,LAEHUM   ,
     &            LAET2M   ,LAEH2M   ,LAEV1M   ,LAESNM   ,LAESST
      USE YOMCMDDR , ONLY : NCD1AL   ,NCD1DR   ,NCD1TO   ,
     &            NCD1RM   ,NCD1NSY  ,NCD1NAI  ,NCD1NSA  ,NCD1NDB  ,
     &            NCD1NTE  ,NCD1NPI  ,NCD1NSM  ,NCD1NT   ,NCD1NPA  ,
     &            NCD1SC   ,NCD1NRR  ,NCD2SAI1 ,NCD2SAT1
      USE YOMGEM   , ONLY : RSTRET
      USE YOMCST   , ONLY : RA
      USE YOMDMOBA , ONLY : ROBLATNW ,ROBLATSE
      USE YOMDIMHA , ONLY : NOBSTOTHA,NOBSLENHA,NOBSMXLHA,NOBSTOTHA2,
     &            NOBSHADDR1,NOBSHADDR2
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,
     &            NRARAD   ,NSTMCD   ,NGTHR1   ,NGTHR2   ,NGTHRB

      IMPLICIT LOGICAL(L)

      LOGICAL LLMYAREACQ(NOBTOTG)   ! Indicating which obs. will be added
      LOGICAL LLMYAREAAN(NOBTOTG)   ! Indicating which obs. will be added
!                                   ! for the analysis
      REAL    , ALLOCATABLE :: ZBUFS(:) ! Real send buffer
      REAL    , ALLOCATABLE :: ZBUFR(:) ! Real recv buffer
      INTEGER , ALLOCATABLE :: IBUFS(:) ! Integer send buffer
      INTEGER , ALLOCATABLE :: IBUFR(:) ! Integer recv buffer
      REAL    , ALLOCATABLE :: ZROBSAR(:),ZZROBSAR(:)
      INTEGER IOBSSEND(NPROC), ILENSEND(NPROC)
      INTEGER IADDSEND(NPROC,NOBTOTM)
      INTEGER IMAXLENSND(NPROC)
      CHARACTER (LEN=8) CLSID

#include "fcobs.h"
#include "qabitu.h"

!**---------------------------------------------------------------------
!**     0.   ALLOCATIONS OF GLOBAL TABLES.
!**          ----------------------------

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT

      ALLOCATE(NOBSUSE(NOBTOTG,NPROC))
      IF(LLP)WRITE(IU,9) 'NOBSUSE',SIZE(NOBSUSE),SHAPE(NOBSUSE)
      ALLOCATE(RTLAOBS(NOBTOTG))
      IF(LLP)WRITE(IU,9) 'RTLAOBS  ',SIZE(RTLAOBS  ),SHAPE(RTLAOBS  )
      ALLOCATE(RTLOOBS(NOBTOTG))
      IF(LLP)WRITE(IU,9) 'RTLOOBS  ',SIZE(RTLOOBS  ),SHAPE(RTLOOBS  )
      ALLOCATE(NADDROBS(NOBTOTG))
      IF(LLP)WRITE(IU,9) 'NADDROBS ',SIZE(NADDROBS ),SHAPE(NADDROBS )
      ALLOCATE(NLENGOBS(NOBTOTG))
      IF(LLP)WRITE(IU,9) 'NLENGOBS ',SIZE(NLENGOBS ),SHAPE(NLENGOBS )
      ALLOCATE(NOBSTOTHA(NPROC))
      IF(LLP)WRITE(IU,9) 'NOBSTOTHA',SIZE(NOBSTOTHA),SHAPE(NOBSTOTHA)

!**---------------------------------------------------------------------
!**     1.   BUILD UP GLOBAL VIEW.
!**          --------------------

!*      1.1  Contribution from my processor

!  RTLAOBS et RTLOOBS ont deja ete initialises dans MKGLOBSTAB
!  (LCANARI=.T.) sous le nom de RLATOBS et RLONOBS respectivement,
!  il faut maintenant reinitialiser RLATOBS et RLONOBS (sphere reelle)

      RTLAOBS = RLATOBS
      RTLOOBS = RLONOBS
      IOFF = NSTAGLOBS(MYPROC,1)
      ICURPNT = NTSLPT(1)
      DO JOBS = 1 , NTSLTOBP(MYPROC,1)
        RLATOBS (IOFF+JOBS) = ROBSAR(ICURPNT+NCMLAT)
        RLONOBS (IOFF+JOBS) = ROBSAR(ICURPNT+NCMLON)
        NADDROBS(IOFF+JOBS) = ICURPNT
        NLENGOBS(IOFF+JOBS) = INTREA(ROBSAR(ICURPNT+NCMRLN))
! mark this obs as belonged by MYPROC (will be treated by MYPROC)
        ISTD = INTREA(ROBSAR(ICURPNT+NCMSTD))
        ISTDNEW = KBIT1OU0(ISTD,0,9)
        ISTD = ISTDNEW
! write the number of the obs (JOBS) in the bits 10 to 27 of NCMSTD field
        CALL MVBITS(JOBS,0,18,ISTD,9)
        ROBSAR(ICURPNT+NCMSTD) = REAINT(ISTD)
        ICURPNT = ICURPNT + INTREA(ROBSAR(ICURPNT+NCMRLN))
      ENDDO

! Some initialisations for the halo
      NOBSTOTHA(:) = 0
      NOBSTOTHA2 = 0
      NOBSLENHA = 0
      NOBSMXLHA = MOBDD1(NCD1RM,1)
      NOBSHADDR1(:) = 0
      NOBSHADDR2(:) = 0
      DO J = 1 , 6
        ISAT = MOBDD2(NCD2SAT1+(J-1)*2,1)
        IF (ISAT.GT.0) THEN
          ISAI = MOBDD2(NCD2SAI1+(J-1)*2,1)
          NOBSHADDR2(J) = ISAI
        ENDIF
      ENDDO

      IF (NPROC.EQ.1) RETURN

!*      1.2  Exchange information to build global view

      ALLOCATE(ZBUFS(2*NOBTOTM))
      ALLOCATE(ZBUFR(2*NOBTOTM))
      ALLOCATE(IBUFS(2*NOBTOTM))
      ALLOCATE(IBUFR(2*NOBTOTM))
      ZBUFS = 0.
      IBUFS = 0
      IOFF = NSTAGLOBS(MYPROC,1)
      DO JOBS = 1 , NTSLTOBP(MYPROC,1)
        ZBUFS(JOBS)        = RLATOBS (IOFF+JOBS)
        ZBUFS(JOBS+NOBTOT) = RLONOBS (IOFF+JOBS)     
        IBUFS(JOBS)        = NADDROBS(IOFF+JOBS)
        IBUFS(JOBS+NOBTOT) = NLENGOBS(IOFF+JOBS)
      ENDDO
      DO JROC = 1 , NPROC-1
        ISEND = MOD(MYPROC+JROC-1,NPROC)+1
        ITAG  = MTAGGLOBSR
        ILEN  = 2*NOBTOT
        CALL MPE_SEND(ZBUFS,ILEN,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,
     &                IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_SEND 1')
        ITAG = MTAGGLOBSI
        CALL MPE_SEND(IBUFS,ILEN,MINTET,NPRCIDS(ISEND),ITAG,0,0,0,
     &                IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_SEND 2')
        IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
        ITAG = MTAGGLOBSR
        IBUFLEN = 2*NOBTOTP(IRECV)
        CALL MPE_RECV(ZBUFR,IBUFLEN,MREALT,NPRCIDS(IRECV),
     &                ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_RECV 1')
        IF (IBUFLEN.NE.ILREC) THEN
          WRITE(NULERR,'(A,2I8)')' CAEXCO: IBUFLEN.NE.ILREC',
     &                           IBUFLEN,ILREC
          CALL ABOR1(' CAEXCO: DIM ERROR IN MPE_RECV 1')
        ENDIF
        ITAG = MTAGGLOBSI
        CALL MPE_RECV(IBUFR,IBUFLEN,MINTET,NPRCIDS(IRECV),
     &                ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_RECV 2')
        IF (IBUFLEN.NE.ILREC) THEN
          WRITE(NULERR,'(A,2I8)')' CAEXCO: IBUFLEN.NE.ILREC',
     &                           IBUFLEN,ILREC
          CALL ABOR1(' CAEXCO: DIM ERROR IN MPE_RECV 2')
        ENDIF
        IOFF = NSTAGLOBS(IRECV,1)
        IOBTOTP = NTSLTOBP(IRECV,1)
        DO JOBS = 1 , IOBTOTP
          RLATOBS (IOFF+JOBS) = ZBUFR(JOBS)
          RLONOBS (IOFF+JOBS) = ZBUFR(JOBS+1*IOBTOTP) 
          NADDROBS(IOFF+JOBS) = IBUFR(JOBS)
          NLENGOBS(IOFF+JOBS) = IBUFR(JOBS+1*IOBTOTP)
        ENDDO
      ENDDO  
      DEALLOCATE(ZBUFS)
      DEALLOCATE(ZBUFR)
      DEALLOCATE(IBUFS)
      DEALLOCATE(IBUFR)

!**---------------------------------------------------------------------
!**     2.   FIND OUT WHICH OBSERVATIONS WILL BE USEFUL.
!**          ------------------------------------------ 

!*      2.1  Case of QUALITY CONTROL: obs are distributed on the
!*           real sphere, we have to build a halo around the obs
!*           area assigned to MYPROC (defined by ROBLATNW and
!*           ROBLATSE, NW lat and SE lat of the area in degree).

      LLMYAREACQ(:) = .FALSE.
      IF (LAECHK) THEN
        IF ( LELAM ) THEN
           ZEXT= (5.*RPI)/180.
           Z2PI=2.*RPI
           IF (ELON1.LT.0. .OR. ELON1.GT.Z2PI) CALL ABOR1('ELON1')
           IF (ELON2.LT.0. .OR. ELON2.GT.Z2PI) CALL ABOR1('ELON2')
           ZELAT1 = ELAT1 - ZEXT
           ZELAT2 = ELAT2 + ZEXT
           ZELON1 = ELON1 - ZEXT
           ZELON2 = ELON2 + ZEXT
           ZLATN = MIN(ROBLATNW(MYPROC)*RPI/180.+ ZEXT ,ELAT2 + ZEXT) 
           ZLATS = MAX(ROBLATSE(MYPROC)*RPI/180.- ZEXT ,ELAT1 + ZEXT) 
        ELSE
           ZLATN = MIN( (ROBLATNW(MYPROC)+10.)*RPI/180. , 0.5*RPI)
           ZLATS = MAX( (ROBLATSE(MYPROC)-10.)*RPI/180. , -0.5*RPI)
        ENDIF
        DO JOBS = 1 , NOBTOTG
          IF(LELAM) THEN
            ZLAT = RLATOBS(JOBS)
            ZLON = RLONOBS(JOBS)
            IF (ZLON.LT.0) ZLON = ZLON + Z2PI
            IF (ZLON.LT.0. .OR. ZLON.GT.Z2PI) CALL ABOR1('ZLON')
            ZTLON = (ZLON-ZELON1)*(ZLON-ZELON2)*(ELON2-ELON1)
          ELSE 
            ZLAT = MAX( -RPI*0.5 , MIN(RPI*0.5,RLATOBS(JOBS)) )
          ENDIF
          IF (.NOT.LELAM.AND.ZLAT.LE.ZLATN.AND.ZLAT.GT.ZLATS) THEN
! !!!!!!!!!!!!!  SI DISPO, POSSIBILITE D'AJOUTER UN TEST SUR TYPE OBS
            LLMYAREACQ(JOBS) = .TRUE.
          ENDIF
          IF (LELAM.AND.ZLAT.LE.ZLATN.AND.ZLAT.GT.ZLATS
     &             .AND.ZTLON.LE.0.) THEN
            LLMYAREACQ(JOBS) = .TRUE.
          ENDIF
        ENDDO
      ENDIF

!*      2.2  Case of OI ANALYSIS: search all obs included in the
!*           grid-point area assigned to MYPROC with a halo around
!*           (transformed grid)

      LLMYAREAAN(:) = .FALSE.
      IF (LAEPDS.OR.LAEUVT.OR.LAEHUM.OR.LAET2M.OR.LAEH2M.OR.LAEV1M
     &    .OR.LAESNM.OR.LAESST) THEN

! local stretch factor computation
        IF (.NOT.LELAM) THEN
           IGLGN = MYLATS(1)
           IGLGS = MYLATS(NDGENL)
           IF (IGLGN.EQ.1) THEN
             ZLATN = RPI * 0.5
             ZSTREN = 0.
           ELSE
             ZLATN = RLATIG(IGLGN)
             ZSTREN = 0.5*(RSTRET*RSTRET+1)/RSTRET +
     &                0.5*(RSTRET*RSTRET-1)*SIN(ZLATN)/RSTRET
           ENDIF
           IF (IGLGS.EQ.NDGLG) THEN
             ZLATS = -RPI * 0.5
             ZSTRES = 0.
           ELSE
             ZLATS = RLATIG(IGLGS+1)
             ZSTRES = 0.5*(RSTRET*RSTRET+1)/RSTRET +
     &                0.5*(RSTRET*RSTRET-1)*SIN(ZLATS)/RSTRET
           ENDIF

! computation of the width (angle on the transf. sphere) of the
! halo in the North and in the South
           ZDISTN = 1500000.*ZSTREN
           ZDLATN = ZDISTN/RA
           ZLATN = MIN( ZLATN+ZDLATN , RPI*0.5 )
           ZDISTS = 1500000.*ZSTRES
           ZDLATS = ZDISTS/RA
           ZLATS = MAX( ZLATS-ZDLATS , -RPI*0.5 )
           DO JOBS = 1 , NOBTOTG
             ZLAT = MAX(-RPI*0.5,MIN(RPI*0.5,RTLAOBS (JOBS)))
! !!!!!!!!!!!!!  SI DISPO, POSSIBILITE D'AJOUTER UN TEST SUR TYPE OBS
             IF (ZLAT.LE.ZLATN.AND.ZLAT.GT.ZLATS) THEN
               LLMYAREAAN(JOBS) = .TRUE.
             ENDIF
           ENDDO

        ELSE
! Cas de la conf E701 (Canari Aladin)
! Ne marche pas si NPROCB>1.
! Solution: faire pareil que dans mkglobstab pour LLMYAREA

           IGLGN = MYLATS(NDGENL)
           IGLGS = MYLATS(1)
           IF(IGLGS.EQ.NDGUN) THEN
             ZLATS = REAL(NDGUN)
             ZSTRES = 0.
           ELSE
             ZLATS = REAL(IGLGS-1)
             ZSTRES = 5. 
           ENDIF
           IF(IGLGN.GE.NDGUX) THEN
             ZLATN = REAL(NDGUX)  
             ZSTREN = 0.
           ELSE
             ZLATN = REAL(IGLGN)
             ZSTREN = 5. 
           ENDIF
           ZLATN=MIN(ZLATN+ZSTREN,REAL(NDGUX)) 
           ZLATS=MAX(ZLATS-ZSTRES,REAL(NDGUN))
           DO JOBS= 1 , NOBTOTG
            ZLAT = RTLAOBS (JOBS)
            ZLON = RTLOOBS (JOBS)
            IF (ZLAT.LE.ZLATN.AND.ZLAT.GT.ZLATS
     &            .AND.ZLAT.NE.RMDI.AND.ZLON.NE.RMDI) THEN
                  LLMYAREAAN(JOBS) = .TRUE.
            ENDIF
           ENDDO
        ENDIF
      ENDIF

!**---------------------------------------------------------------------
!**     3.   EXCHANGE OBSERVATIONS.
!**          ---------------------

!   IOBSSEND(IPROC) is the number of obs which IPROC has to send to MYPROC
!   ILENSEND(IPROC) is the total length of the obs which IPROC has to send
!     to MYPROC
!   IADDSEND(IPROC,iobs) is the address in local ROBSAR of the iobs obs
!     which IPROC has to send to MYPROC
!   NOBSUSE(NOBTOTG,IPROC) is the use of each obs by each proc:
!       (0:no use, 1:belonged to iproc, 2:use by only quality control
!        3:use by only analysis, and 4: use by both QC and An)

      ALLOCATE (IBUFS(NOBTOTG+1))
      ALLOCATE (IBUFR(NOBTOTG+1))
      IOBSSEND = 0
      ILENSEND = 0
      IADDSEND = 0
      NOBSUSE  = 0
      DO JOBS = 1 , NOBTOTG
        IPROC = NPROCOBS(JOBS)
        IF (IPROC.EQ.MYPROC) THEN
          NOBSUSE(JOBS,MYPROC)=1
        ELSEIF (LLMYAREACQ(JOBS).OR.LLMYAREAAN(JOBS)) THEN
          IOBSSEND(IPROC) = IOBSSEND(IPROC) + 1
          ILENSEND(IPROC) = ILENSEND(IPROC) + NLENGOBS(JOBS)
          IADDSEND(IPROC,IOBSSEND(IPROC)) = NADDROBS(JOBS)
          IF (LLMYAREACQ(JOBS)) THEN
            NOBSUSE(JOBS,MYPROC)=2
            IF (LLMYAREAAN(JOBS)) NOBSUSE(JOBS,MYPROC)=4
          ELSEIF (LLMYAREAAN(JOBS)) THEN
            NOBSUSE(JOBS,MYPROC)=3
          ENDIF
        ENDIF
        IBUFS(JOBS) = NOBSUSE(JOBS,MYPROC)
      ENDDO
      IMAXLENSND(MYPROC) = MAXVAL(ILENSEND(:))

!*      3.1  Send (receive) the max length of all obs to be received
!*           from each other proc, in order to allocate ZROBSAR
!*           and send (receive) the use of each obs by my (other) proc

      IBUFS(NOBTOTG+1) = IMAXLENSND(MYPROC)
      ILEN  = SIZE(IBUFS)
      ITAG  = MTAGGLOBSI
      DO JROC = 1 , NPROC-1
        ISEND = MOD(MYPROC+JROC-1,NPROC)+1
        CALL MPE_SEND(IBUFS,ILEN,MINTET,NPRCIDS(ISEND),
     &                ITAG,0,0,0,IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_SEND 3')
        IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
        CALL MPE_RECV(IBUFR,ILEN,MINTET,NPRCIDS(IRECV),
     &                ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_RECV 3')
        DO JOBS = 1 , NOBTOTG
          NOBSUSE(JOBS,IRECV) = IBUFR(JOBS)
        ENDDO
        IMAXLENSND(IRECV) = IBUFR(NOBTOTG+1)
      ENDDO
      DEALLOCATE(IBUFS)
      DEALLOCATE(IBUFR)
      IMAXLOBS = MAXVAL(IMAXLENSND(:))
      ALLOCATE (ZROBSAR(IMAXLOBS))
      IF(LLP)WRITE(IU,9) 'ZROBSAR  ',SIZE(ZROBSAR  ),SHAPE(ZROBSAR  )

! some initialisations
!     IENDROBSAR = SIZE(ROBSAR)
      IENDROBSAR = MOBDD1(NCD1AL,1)
      NOBSMXLHA = 0

      ALLOCATE (IBUFS(NOBTOTM+1))
      ALLOCATE (IBUFR(NOBTOTM+1))

! loop of obs exchanges
      DO JROC = 1 , NPROC-1

!*      3.2  Send (receive) number of obs to be received (sended)
!*           with their address in local ROBSAR

        ISEND = MOD(MYPROC+JROC-1,NPROC)+1
        LLRECVHALO = .FALSE.
        LLSENDHALO = .FALSE.
        IBUFS = 0
        IBUFS(1) = IOBSSEND(ISEND)
        IF (IBUFS(1).GT.0) LLRECVHALO = .TRUE.
        DO J = 1 , IOBSSEND(ISEND)
          IBUFS(1+J) = IADDSEND(ISEND,J)
        ENDDO
        ILEN = SIZE(IBUFS)
        ITAG = MTAGGLOBSI
        CALL MPE_SEND(IBUFS,ILEN,MINTET,NPRCIDS(ISEND),
     &                ITAG,0,0,0,IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_SEND 4')
        IRECV = MOD(NPROC+MYPROC-JROC-1,NPROC)+1
        CALL MPE_RECV(IBUFR,ILEN,MINTET,NPRCIDS(IRECV),
     &                ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_RECV 4')
        IF (IBUFR(1).GT.0) LLSENDHALO = .TRUE.
        ITEMP = IRECV
        IRECV = ISEND
        ISEND = ITEMP

!*      3.3  Build the tab of obs to be given

        IF (LLSENDHALO) THEN
          IOFF = 0
          DO JOBS = 1 , IBUFR(1)
            ICURPNT = IBUFR(1+JOBS)
            ILENGOB = INTREA(ROBSAR(ICURPNT+NCMRLN))
            DO J = 1 , ILENGOB
              ZROBSAR(IOFF+J) = ROBSAR(ICURPNT+J)
            ENDDO

! mark this obs as in the halo
            ISTD = INTREA(ROBSAR(ICURPNT+NCMSTD))
            ISTDNEW = KBIT1OU0(ISTD,1,9)
            ISTD = ISTDNEW
            ZROBSAR(IOFF+NCMSTD) = REAINT(ISTD)
            IOFF = IOFF + ILENGOB
          ENDDO

!*      3.4  Send and receive observations length to be exchanged

          IIBFS = IOFF
          ILEN = 1
          ITAG = MTAGGLOBSI
          CALL MPE_SEND(IIBFS,ILEN,MINTET,NPRCIDS(ISEND),
     &                  ITAG,0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_SEND 5')
        ENDIF

        IF (LLRECVHALO) THEN
          IIBFR = 0
          ILEN = 1
          ITAG = MTAGGLOBSI
          CALL MPE_RECV(IIBFR,ILEN,MINTET,NPRCIDS(IRECV),
     &                  ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
          IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_RECV 5')
        ENDIF

!*      3.5  Send and receive obs

        ITAG = MTAGGLOBSR
        IF (LLSENDHALO) THEN
          ILEN = IIBFS
          CALL MPE_SEND(ZROBSAR,ILEN,MREALT,NPRCIDS(ISEND),
     &                  ITAG,0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_SEND 6')
        ENDIF
        IF (LLRECVHALO) THEN
!         ZROBSAR = 0.
          ILEN = IIBFR
          CALL MPE_RECV(ZROBSAR,ILEN,MREALT,NPRCIDS(IRECV),
     &                  ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
          IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_RECV 6')

!*      3.6  Add the new obs in ROBSAR

          ALLOCATE (ZZROBSAR(IENDROBSAR))
          ZZROBSAR(:) = ROBSAR(:)
          DEALLOCATE (ROBSAR)
          ALLOCATE (ROBSAR(IENDROBSAR+IIBFR))
          ROBSAR(1:IENDROBSAR) = ZZROBSAR(:)
          DEALLOCATE (ZZROBSAR)

! obs description to update some DDR's parameters
          IADO = 0
          DO JO = 1 , IBUFS(1)
            IOTP = INTREA(ZROBSAR(IADO+NCMOTP))
            IF (IOTP.NE.NSATEM) THEN
              NOBSHADDR1(IOTP) = NOBSHADDR1(IOTP) + 1
            ELSEIF (IOTP.EQ.NSATEM) THEN
              IOCH = INTREA(ZROBSAR(IADO+NCMOCH))
              ITPM = KBITLU(IOCH,1,10)
              IF (ITPM.EQ.NSTMCD) THEN
                NOBSHADDR1(IOTP) = NOBSHADDR1(IOTP) + 1
              ELSEIF ( ITPM.EQ.NGTHR1 .OR. ITPM.EQ.NGTHR2 .OR.
     &                 ITPM.EQ.NGTHRB ) THEN
                NOBSHADDR1(11) = NOBSHADDR1(11) + 1
              ELSE
                CALL ABOR1(' CAEXCO: ERROR IN OBS OCH')
              ENDIF
              CLSID(1:1) = CHAR(INTREA(ZROBSAR(IADO+NCMSID)))
              CLSID(2:2) = CHAR(INTREA(ZROBSAR(IADO+NCMSID2)))
              CLSID(3:3) = CHAR(INTREA(ZROBSAR(IADO+NCMSID3)))
              CLSID(4:4) = CHAR(INTREA(ZROBSAR(IADO+NCMSID4)))
              CLSID(5:5) = CHAR(INTREA(ZROBSAR(IADO+NCMSID5)))
              CLSID(6:6) = CHAR(INTREA(ZROBSAR(IADO+NCMSID6)))
              CLSID(7:7) = CHAR(INTREA(ZROBSAR(IADO+NCMSID7)))
              CLSID(8:8) = CHAR(INTREA(ZROBSAR(IADO+NCMSID8)))
              READ(CLSID,'(I8)') ISID
              LLFOUND = .FALSE.
              DO J = 1 , 6
                IF (LLFOUND) CYCLE
                IF (NOBSHADDR2(J).NE.0) THEN
                  IF (NOBSHADDR2(J).EQ.ISID) THEN
                    NOBSHADDR2(6+J) = NOBSHADDR2(6+J) + 1
                    LLFOUND = .TRUE.
                  ENDIF
                  IF ((J.EQ.6).AND.(.NOT.LLFOUND)) THEN
                    CALL ABOR1(' CAEXCO: ERROR IN OBS SID')
                  ENDIF
                ELSE
                  NOBSHADDR2(J) = ISID
                  NOBSHADDR2(6+J) = NOBSHADDR2(6+J) + 1
                  LLFOUND = .TRUE.
                ENDIF
              ENDDO
            ELSE
              CALL ABOR1(' CAEXCO: ERROR IN OBS TYP')
            ENDIF
            IRLN = INTREA(ZROBSAR(IADO+NCMRLN))
            NOBSMXLHA = MAX(IRLN,NOBSMXLHA)
! write the number of the obs (INUM) in the bits 10 to 27 of NCMSTD field
            ISTD = INTREA(ZROBSAR(IADO+NCMSTD))
            INUM = NOBTOTP(MYPROC)+NOBSTOTHA(MYPROC)+JO
            CALL MVBITS(INUM,0,18,ISTD,9)
            ZROBSAR(IADO+NCMSTD) = REAINT(ISTD)
            IADO = IADO + IRLN
          ENDDO

! copy the halo's obs in ROBSAR
          DO J = 1 , IIBFR
            ROBSAR(IENDROBSAR+J) = ZROBSAR(J)
          ENDDO
          IENDROBSAR = IENDROBSAR + IIBFR

! memorize some halo's parameters
          NOBSTOTHA(MYPROC) = NOBSTOTHA(MYPROC) + IBUFS(1)
          NOBSLENHA = NOBSLENHA + IIBFR

        ENDIF

! end of the loop of obs exchanges
      ENDDO

      DEALLOCATE(IBUFS)
      DEALLOCATE(IBUFR)
      DEALLOCATE(ZROBSAR)

! update MOBDD1, MOBDD2, NOBTOT and NOBTOTP(MYPROC)
      NOBTOT = NOBTOT + NOBSTOTHA(MYPROC)
      NOBTOTP(MYPROC) = NOBTOTP(MYPROC) + NOBSTOTHA(MYPROC)
      MOBDD1(NCD1DR,1) = MOBDD1(NCD1DR,1) + NOBSTOTHA(MYPROC)
      MOBDD1(NCD1TO,1) = MOBDD1(NCD1TO,1) + NOBSTOTHA(MYPROC)
      MOBDD1(NCD1AL,1) = MOBDD1(NCD1AL,1) + NOBSLENHA
!     MOBDD1(NCD1RM,1) = MAX(MOBDD1(NCD1RM,1),NOBSMXLHA)
      IMAXLENGTH = MAX(MOBDD1(NCD1RM,1),NOBSMXLHA)
      NOBSMXLHA = MOBDD1(NCD1RM,1)
      MOBDD1(NCD1RM,1)  = IMAXLENGTH
      MOBDD1(NCD1NSY,1) = MOBDD1(NCD1NSY,1) + NOBSHADDR1(NSYNOP)
      MOBDD1(NCD1NAI,1) = MOBDD1(NCD1NAI,1) + NOBSHADDR1(NAIREP)
      MOBDD1(NCD1NSA,1) = MOBDD1(NCD1NSA,1) + NOBSHADDR1(NSATOB)
      MOBDD1(NCD1NDB,1) = MOBDD1(NCD1NDB,1) + NOBSHADDR1(NDRIBU)
      MOBDD1(NCD1NTE,1) = MOBDD1(NCD1NTE,1) + NOBSHADDR1(NTEMP)
      MOBDD1(NCD1NPI,1) = MOBDD1(NCD1NPI,1) + NOBSHADDR1(NPILOT)
      MOBDD1(NCD1NSM,1) = MOBDD1(NCD1NSM,1) + NOBSHADDR1(NSATEM)
      MOBDD1(NCD1NPA,1) = MOBDD1(NCD1NPA,1) + NOBSHADDR1(NPAOB)
      MOBDD1(NCD1SC ,1) = MOBDD1(NCD1SC ,1) + NOBSHADDR1(NSCATT)
      MOBDD1(NCD1NRR,1) = MOBDD1(NCD1NRR,1) + NOBSHADDR1(NRARAD)
      MOBDD1(NCD1NT,1)  = MOBDD1(NCD1NT,1)  + NOBSHADDR1(11)
      DO J = 1 , 6
        IF (NOBSHADDR2(J+6).EQ.0) EXIT
        MOBDD2(NCD2SAI1+(J-1)*2,1) = NOBSHADDR2(J)
        MOBDD2(NCD2SAT1+(J-1)*2,1) = MOBDD2(NCD2SAT1+(J-1)*2,1) +
     &                               NOBSHADDR2(J+6)
      ENDDO

! update NOBTOTP, NOBSTOTHA, NTSLTOBP and NOBTOTM
      ALLOCATE(IBUFS(2))
      ALLOCATE(IBUFR(2))
      DO JROC = 1 , NPROC-1
        IBUFS(1) = NOBTOTP(MYPROC)
        IBUFS(2) = NOBSTOTHA(MYPROC)
        ISEND = MOD(MYPROC+JROC-1,NPROC)+1
        ITAG  = MTAGGLOBSI
        ILEN  = 2
        CALL MPE_SEND(IBUFS,ILEN,MINTET,NPRCIDS(ISEND),ITAG,0,0,0,
     &                IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_SEND 7')
        IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
        ITAG  = MTAGGLOBSI
        IBUFLEN = 2
        CALL MPE_RECV(IBUFR,IBUFLEN,MINTET,NPRCIDS(IRECV),
     &                ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXCO: ERROR IN MPE_RECV 7')
        NOBTOTP(IRECV)   = IBUFR(1)
        NOBSTOTHA(IRECV) = IBUFR(2)
      ENDDO  

      NTSLTOBP(:,1) = NOBTOTP(:)
      NOBTOTM = MAXVAL(NOBTOTP(:))

      DEALLOCATE(IBUFS)
      DEALLOCATE(IBUFR)

!**-----------------------------------------------------------------------
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN     
      END SUBROUTINE CAEXCO
