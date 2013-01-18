SUBROUTINE SLRSET(YDSL,&
 & KDGLG,KDLON,KDGSAG,KDGENG,KDGUXL,KDGUXG,KDGSAL,KDGENL,&
 & KFRSTLOFF,KYFRSTACTLAT,KYLSTACTLAT,&
 & KSTA,KONL,KLOENG,KPTRFRSTLAT,KFRSTLAT,KLSTLAT)

!**** *SLRSET * - Routine to initialize parallel environment
!                 necessary for horizontal interpolations. 
!                 Works with a lateral band of KSLWIDE[N,S] latitudes in the halo. 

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
!          YDSL        - SL_STRUCT definition
!          KDGLG       - number of latitude rows
!          KDLON       - length of a row of latitude near equator
!          KDGSAG      - Global version of NDGSA
!          KDGENG      - Global version of NDGEN
!          KDGUXL      - local last row in C+I zone in distributed memory Aladin
!          KDGUXG      - Global version of NDGUX (to be removed !)
!          KDGSAL      - Local version of NDGSA , always 1
!          KDGENL      - No. of latitude rows for which this process has grid points
!          KSTA        - Position of first grid column for the latitudes on 
!                        a processor
!          KONL        - number of grid columns for the latitudes on a processor
!          KLOENG      - Number of grid points per latitude
!          KPTRFRSTLAT - pointer to the first latitude of each a-set in
!                        NSTA and NONL arrays
!          KFRSTLAT    - first lat of each a-set in grid-point space
!          KLSTLAT     - last lat of each a-set in grid-point space
!          KFRSTLOFF   - offset for first lat of own a-set in grid-point space,
!                        i.e. nfrstloff=nfrstlat(MY_REGION_NS)-1
!          KYFRSTACTLAT- first actual lat on this PE in grid-point space,
!                        it is nfrstlat(MY_REGION_NS)
!          KYLSTACTLAT - last actual lat on this PE in grid-point space,
!                        it is nlstlat(MY_REGION_NS)

!         OUTPUT:
!          YDSL        - SL_STRUCT definition
!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      MPL_SEND, MPL_RECV.
!      Is called by SLCSET.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.
!        Documentation about distributed memory.

!     Author.
!     -------
!      MPP Group *ECMWF*
!      Original : 95-10-01

!     Modifications.
!     --------------
!      G.Mozdzynski: 01-12-18  support radiation grid
!      G.Mozdzynski: 02-10-01  support for radiation on-demand comms
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      G.Mozdzynski  15-May-2005 RDRSET
!      K.Yessad      Jun 2009: Unify RDRSET+PHRSET+SLRSET -> SLRSET
!      G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NGPSET2PE
USE YOMTAG   , ONLY : MTAGSLAG
USE YOMCT0   , ONLY : NPROC    ,N_REGIONS   ,N_REGIONS_NS    ,N_REGIONS_EW ,&
 & LOUTPUT  ,LMPDIAG  ,LELAM
USE YOMLUN   , ONLY : NULOUT  
USE MPL_MODULE , ONLY : MPL_SEND, MPL_RECV
USE EINT_MOD , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGENG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSAL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGENL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGLG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUXL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUXG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KYFRSTACTLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KYLSTACTLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA(KDGSAG:KDGENG+N_REGIONS_NS-1,N_REGIONS_EW) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KONL(KDGSAG:KDGENG+N_REGIONS_NS-1,N_REGIONS_EW) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOENG(KDGSAG:KDGENG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPTRFRSTLAT(N_REGIONS_NS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLAT(N_REGIONS_NS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLSTLAT(N_REGIONS_NS) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM),ALLOCATABLE :: IRTPRO(:), ISTPRO(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IXTPRO(:), IXTLAT(:), IXTLON(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IRLSTLON(:),IRLSTLAT(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: ISLSTLON(:),ISLSTLAT(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: ICOMBUF(:)
INTEGER(KIND=JPIM) :: ISLBUF(YDSL%NASLB1), IPPROC(KDLON)
INTEGER(KIND=JPIM) :: IPCNTR(NPROC),IPCNTS(NPROC)
INTEGER(KIND=JPIM) :: ISENDNUM(NPROC+1),IRECVNUM(NPROC+1)

INTEGER(KIND=JPIM) :: IDF, IDGENG, IDGENL, IDR, IDS, IFL,&
 & IFRSTASET, IFRSTL, IGF, IGLGLO, IGS, ILAT, &
 & ILATG, ILEN, ILL, ILSTASET, ILSTL, &
 & IOFF, IPASA, IPOS, IPROC, &
 & IREMAX, IREMIN, IRLAT, IRLATG, IRLOAD, IRNC, &
 & IRPT, IRSET, ISEMAX, ISEMIN, ISLAT, ISLOAD, &
 & ISLPROCS, ISLPROCSMX, ISNC, ISPROC, ISPT, &
 & ISSET, ISTA, ITAG, JASET, JD, JGLLOC, JLA, &
 & JLON, JN, JNUM, JR, JROC, JROCB, JS, JVAL, JLOOP, &
 & ICOMBUFLEN

LOGICAL :: LLNOR, LLSUD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLRSET',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!        1. PRELIMINARY INITIALISATIONS.
!        -------------------------------

!     Test NPROC > 1; if NPROC=1 most of the following computations are
!      not needed and may abort due to the use of uninitialised variables, 
!      the remaining (scalar) useful variables are computed in SLCSET.

IF (NPROC == 1) CALL ABOR1(' SLRSET: NPROC MUST BE > 1 ')

!     Quantities depending on LELAM.

IF (LELAM .AND. (YDSL%CVER == 'SL')) THEN
  IDGENL=KDGUXL
  IDGENG=KDGUXG
ELSE
  IDGENL=KDGENL
  IDGENG=KDGENG
ENDIF

!     Compute send and receive lists


DO JN=1,YDSL%NASLB1
  ISLBUF(JN)=-1
ENDDO

!     Determine a-set range of interest, beware of split polar mimics,
!     which might increase the search range.

IFL=MAX(MAX(KDGSAG,KYFRSTACTLAT-YDSL%NSLWIDEN)-KFRSTLOFF,-YDSL%NSLWIDEN)
ILL=MIN(MIN(IDGENG,KYLSTACTLAT +YDSL%NSLWIDES)-KFRSTLOFF,IDGENL+YDSL%NSLWIDES)
IF (IFL+KFRSTLOFF < KDGSAG .OR. IFL+KFRSTLOFF > IDGENG) THEN
  CALL ABOR1(' SLRSET: IFL IS OUT OF BOUNDS ')
ENDIF
IF (ILL+KFRSTLOFF < KDGSAG .OR. ILL+KFRSTLOFF > IDGENG) THEN
  CALL ABOR1(' SLRSET: ILL IS OUT OF BOUNDS ')
ENDIF

IFRSTASET = 1
DO JASET=1,N_REGIONS_NS
  ILATG = IFL+KFRSTLOFF
  IF(ILATG >= KFRSTLAT(JASET) .AND. ILATG <= KLSTLAT(JASET)) THEN
    IFRSTASET = JASET
    EXIT
  ENDIF
ENDDO
ILSTASET = N_REGIONS_NS
DO JASET=N_REGIONS_NS,1,-1
  ILATG = ILL+KFRSTLOFF
  IF(ILATG >= KFRSTLAT(JASET) .AND. ILATG <= KLSTLAT(JASET)) THEN
    ILSTASET = JASET
    EXIT
  ENDIF
ENDDO

!     Set blocks to loop over. Computes ISLBUF.

DO JASET=IFRSTASET,ILSTASET

!       Determine maximum and minimum extent of data to consider
!       choice between halo and block sizes.

  IFRSTL=MAX(IFL,KFRSTLAT(JASET)-KFRSTLOFF)
  ILSTL =MIN(ILL,KLSTLAT (JASET)-KFRSTLOFF)

  DO JGLLOC=IFL,ILL

    IGLGLO=JGLLOC+KFRSTLOFF

!         Correct for extra-polar latitudes.

    LLNOR=(IGLGLO >= KDGSAG).AND.(IGLGLO <= 0).AND.(.NOT.LELAM)
    LLSUD=(IGLGLO >= KDGLG+1).AND.(IGLGLO <= IDGENG).AND.(.NOT.LELAM)
    IF (LLNOR) THEN
      ILAT=1-IGLGLO-KFRSTLOFF
    ELSEIF (LLSUD) THEN
      ILAT=2*KDGLG+1-IGLGLO-KFRSTLOFF
    ELSE
      ILAT=JGLLOC
    ENDIF

!         Check within current range.

    IF (IFRSTL <= ILAT.AND.ILAT <= ILSTL) THEN
      IF (YDSL%NSLONL(JGLLOC) /= 0) THEN
        ILATG=KPTRFRSTLAT(JASET)+ILAT+KFRSTLOFF-KFRSTLAT(JASET)
        DO JLON=1,KDLON
          IPPROC(JLON)=0
        ENDDO
        DO JROCB=1,N_REGIONS(JASET)
          IPROC=NGPSET2PE(JASET,JROCB)
          IGS=KSTA(ILATG,JROCB)
          IGF=IGS+KONL(ILATG,JROCB)-1
          DO JLA=IGS,IGF
            IPPROC(JLA)=IPROC
          ENDDO
        ENDDO

!             Now set ISLBUF to contain processor numbers

        IDS=YDSL%NSLSTA(JGLLOC)
        IDF=YDSL%NSLONL(JGLLOC)+IDS-1
        ISTA=YDSL%NSLOFF(JGLLOC)
        DO JLA=IDS,IDF
          IPASA=MOD(JLA-1+KLOENG(IGLGLO),KLOENG(IGLGLO))+1
          IF (IPPROC(IPASA) > 0) THEN
            ISLBUF(JLA-IDS+ISTA+1)=IPPROC(IPASA)
          ENDIF
        ENDDO
      ENDIF
    ENDIF

  ENDDO

ENDDO

!     Computes arrays IXTPRO, IXTLAT, IXTLON.
!     JLOOP=1 to compute exact size of arrays
!     JLOOP=2 to allocate and assign values to arrays

DO JLOOP=1,2
  IF( JLOOP == 1 )THEN
    IRLOAD=0
  ELSE
    ALLOCATE(IXTPRO(IRLOAD))
    ALLOCATE(IXTLAT(IRLOAD))
    ALLOCATE(IXTLON(IRLOAD))
    IRLOAD=0
  ENDIF
  DO JGLLOC=IFL,ILL
    IGLGLO=JGLLOC+KFRSTLOFF
    IDS=YDSL%NSLSTA(JGLLOC)
    IDF=YDSL%NSLONL(JGLLOC)+IDS-1
    IF (YDSL%NSLONL(JGLLOC) /= 0) THEN
      ISTA=YDSL%NSLOFF(JGLLOC)
      DO JD=IDS,IDF
        ISPROC=ISLBUF(JD-IDS+ISTA+1)
        IF (ISPROC /= MYPROC) THEN
          IDR=MOD(JD-1+KLOENG(IGLGLO),KLOENG(IGLGLO))+1
          IRLOAD=IRLOAD+1
          IF( JLOOP==2 )THEN
            IXTPRO(IRLOAD)=ISPROC
            IXTLAT(IRLOAD)=IGLGLO
            IXTLON(IRLOAD)=IDR
          ENDIF
        ENDIF
      ENDDO
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!        2. COMPUTES IPCNTR, IRTPRO, IRLSTLAT AND IRLSTLON.
!        -------------------------------------------------

!     Send receive list (lat,lon) to sending processors, but first
!     get receive list into ascending processor order.

DO JROC=1,NPROC
  IPCNTR(JROC)=0
ENDDO

DO JVAL=1,IRLOAD
  IPCNTR(IXTPRO(JVAL))=IPCNTR(IXTPRO(JVAL))+1
ENDDO

DO JROC=1,NPROC
  IF (IPCNTR(JROC) > YDSL%NASLB1) THEN
    WRITE(0,'("SLRSET: ",2A," IPCNTR(JROC)=",I12," YDSL%NASLB1=",I12)')&
     &  YDSL%CVER,IPCNTR(JROC),YDSL%NASLB1
    CALL ABOR1(' SLRSET: INTERNAL ERROR, IPCNTR(JROC) > YDSL%NASLB1')
  ENDIF
ENDDO

IOFF=0
DO JLOOP=1,2
  IF( JLOOP == 1 )THEN
    IOFF=0
  ELSE
    ALLOCATE(IRTPRO(IOFF))
    ALLOCATE(IRLSTLAT(IOFF))
    ALLOCATE(IRLSTLON(IOFF))
    IOFF=0
  ENDIF
  DO JROC=1,NPROC
    IF (IPCNTR(JROC) /= 0) THEN
      DO JVAL=1,IRLOAD
        IF (IXTPRO(JVAL) == JROC) THEN
          IOFF=IOFF+1
          IF( JLOOP==2 )THEN
            IRTPRO  (IOFF)=IXTPRO(JVAL)
            IRLSTLAT(IOFF)=IXTLAT(JVAL)
            IRLSTLON(IOFF)=IXTLON(JVAL)
          ENDIF
        ENDIF
      ENDDO
    ENDIF
  ENDDO
ENDDO

!     Optional prints

IF (LOUTPUT.AND.LMPDIAG) THEN
  WRITE(NULOUT,*) ' SLRSET: ',YDSL%CVER,' IRLOAD: ',IRLOAD
! DO JVAL=1,IRLOAD
!   WRITE(NULOUT,FMT='(1X,A8,I4,1X,I4,1X,I4,1X,I4)')&
!    &' RTABLE ',JVAL,IRTPRO(JVAL),&
!    &IRLSTLAT(JVAL),IRLSTLON(JVAL)
! ENDDO
  CALL FLUSH(NULOUT)
ENDIF

!     ------------------------------------------------------------------

!        3. COMPUTES ISLOAD, ISTPRO, ISLSTLAT AND ISLSTLON.
!        --------------------------------------------------

!     Now send recv list to processors my processor wants halo data from

ITAG=MTAGSLAG
DO JROC=1,NPROC
  CALL MPL_SEND(IPCNTR(JROC),KDEST=NPRCIDS(JROC),KTAG=ITAG, &
    & CDSTRING='SLRSET: IPCNTR')
ENDDO
DO JROC=1,NPROC
  CALL MPL_RECV(IPCNTS(JROC),KSOURCE=NPRCIDS(JROC),KTAG=ITAG,&
    & CDSTRING='SLRSET: IPCNTS')  
ENDDO

ITAG=MTAGSLAG+1
ICOMBUFLEN=MAXVAL(IPCNTR(:))*2
ALLOCATE(ICOMBUF(ICOMBUFLEN))
IOFF=0
DO JROC=1,NPROC
  IF ( IPCNTR(JROC) /= 0 )THEN
    IPOS=0
    DO JR=1,IPCNTR(JROC)
      IOFF=IOFF+1
      IPOS=IPOS+1
      ICOMBUF(IPOS)=IRLSTLAT(IOFF)
      IPOS=IPOS+1
      ICOMBUF(IPOS)=IRLSTLON(IOFF)
    ENDDO
    CALL MPL_SEND(ICOMBUF(1:IPOS),KDEST=NPRCIDS(JROC),KTAG=ITAG, &
     & CDSTRING='SLRSET: IRLSTLAT, IRLSTLON')  
  ENDIF
ENDDO
DEALLOCATE(ICOMBUF)

!     Now receive send list.

ICOMBUFLEN=MAXVAL(IPCNTS(:))*2
ALLOCATE(ICOMBUF(ICOMBUFLEN))
ISLOAD=SUM(IPCNTS(:))*2
ALLOCATE(ISTPRO(ISLOAD))
ALLOCATE(ISLSTLAT(ISLOAD))
ALLOCATE(ISLSTLON(ISLOAD))

ISLOAD=0
DO JROC=1,NPROC
  IF( IPCNTS(JROC) /= 0 )THEN
    ILEN=IPCNTS(JROC)*2
    CALL MPL_RECV(ICOMBUF(1:ILEN),KSOURCE=NPRCIDS(JROC),KTAG=ITAG,&
     & CDSTRING='SLRSET: ISLSTLAT, ISLSTLON')  
    IPOS=0
    DO JS=1,IPCNTS(JROC)
      ISLOAD=ISLOAD+1
      ISTPRO(ISLOAD)=JROC
      IPOS=IPOS+1
      ISLSTLAT(ISLOAD)=ICOMBUF(IPOS)
      IPOS=IPOS+1
      ISLSTLON(ISLOAD)=ICOMBUF(IPOS)
    ENDDO
  ENDIF
ENDDO
DEALLOCATE(ICOMBUF)

!     Optional prints

IF (LOUTPUT.AND.LMPDIAG) THEN
  WRITE(NULOUT,*) ' SLRSET: ',YDSL%CVER,' ISLOAD: ',ISLOAD
! DO JVAL=1,ISLOAD
!   WRITE(NULOUT,FMT='(1X,A8,I4,1X,I4,1X,I4,1X,I4)')&
!    &' STABLE ',JVAL,ISTPRO(JVAL),&
!    &ISLSTLAT(JVAL),ISLSTLON(JVAL)
! ENDDO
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
  IF (LOUTPUT.AND.LMPDIAG) WRITE(NULOUT,*) ' PROCESSOR ',MYPROC,&
   & JROC,' SENDS ',ISENDNUM(JROC),' RECVS ',IRECVNUM(JROC)  

  IF (IRECVNUM(JROC) > 0) THEN
    IRNC=IRNC+1
    IF (IRECVNUM(JROC) > IREMAX) IREMAX=IRECVNUM(JROC)
    IF (IRECVNUM(JROC) < IREMIN) IREMIN=IRECVNUM(JROC)
  ENDIF
  IF (ISENDNUM(JROC) > 0) THEN
    ISNC=ISNC+1
    IF (ISENDNUM(JROC) > ISEMAX) ISEMAX=ISENDNUM(JROC)
    IF (ISENDNUM(JROC) < ISEMIN) ISEMIN=ISENDNUM(JROC)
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
YDSL%NSLRPT=IRPT-1
YDSL%NSLSPT=ISPT-1

IF (LOUTPUT.AND.LMPDIAG) THEN
  WRITE(NULOUT,*) ' SLRSET: ',YDSL%CVER,' MINFO TOTAL SEND SIZE ',ISPT
  WRITE(NULOUT,*) ' SLRSET: ',YDSL%CVER,'MINFO TOTAL RECV SIZE ',IRPT
  WRITE(NULOUT,*) ' SLRSET: ',YDSL%CVER,'MINFO SEND ',ISNC,' MAX/MIN ',ISEMAX,ISEMIN
  WRITE(NULOUT,*) ' SLRSET: ',YDSL%CVER,'MINFO RECV ',IRNC,' MAX/MIN ',IREMAX,IREMIN

  DO JROC=1,NPROC+1
    WRITE(NULOUT,*) ' PROCESSOR POINTER ',MYPROC,JROC,' SENDS ',&
     & ISENDNUM(JROC),' RECVS ',IRECVNUM(JROC)  
  ENDDO
  CALL FLUSH(NULOUT)
ENDIF

!     ------------------------------------------------------------------

!        5. COMPUTES NSLPROCS AND QUANTITIES DEPENDING ON NSLPROCS.
!        ----------------------------------------------------------

!     Determine how many processors we need to communicate with.
!     Initialise NSLCOMM data structure to contain the list of processors
!     we need to communicate with (either send or receive).

DO JLOOP=1,2
  IF( JLOOP == 1 )THEN
    ISLPROCS=0
  ELSE
    YDSL%NSLPROCS=ISLPROCS
    ALLOCATE(YDSL%NSLCOMM(YDSL%NSLPROCS))
    ALLOCATE(YDSL%NSLRECVPTR(YDSL%NSLPROCS+1))
    ALLOCATE(YDSL%NSLSENDPTR(YDSL%NSLPROCS+1))
    ISLPROCS=0
  ENDIF
  DO JROC=1,NPROC
    IF( IRECVNUM(JROC+1)-IRECVNUM(JROC) > 0.OR.&
       & ISENDNUM(JROC+1)-ISENDNUM(JROC) > 0 )THEN  
      ISLPROCS=ISLPROCS+1
      IF( JLOOP == 2 )THEN
        YDSL%NSLCOMM(ISLPROCS)=JROC
        YDSL%NSLRECVPTR(ISLPROCS+1)=IRECVNUM(JROC+1)
        YDSL%NSLRECVPTR(ISLPROCS)=IRECVNUM(JROC)
        YDSL%NSLSENDPTR(ISLPROCS+1)=ISENDNUM(JROC+1)
        YDSL%NSLSENDPTR(ISLPROCS)=ISENDNUM(JROC)
      ENDIF
    ENDIF
  ENDDO
ENDDO

!     If the requested point is on a polar mimic latitude, the data is
!     extracted from a latitude within the real range 1 to KDGLG (ISLAT).

ALLOCATE(YDSL%NSLSENDPOS(YDSL%NSLSENDPTR(YDSL%NSLPROCS+1)-1))
DO JNUM=1,YDSL%NSLSENDPTR(YDSL%NSLPROCS+1)-1
  IGLGLO=ISLSTLAT(JNUM)
  LLNOR=(IGLGLO >= KDGSAG).AND.(IGLGLO <= 0).AND.(.NOT.LELAM)
  LLSUD=(IGLGLO >= KDGLG+1).AND.(IGLGLO <= IDGENG).AND.(.NOT.LELAM)
  IF (LLNOR) THEN
    ISLAT=1-IGLGLO-KFRSTLOFF
  ELSEIF (LLSUD) THEN
    ISLAT=2*KDGLG+1-IGLGLO-KFRSTLOFF
  ELSE
    ISLAT=IGLGLO-KFRSTLOFF
  ENDIF
  YDSL%NSLSENDPOS(JNUM)=YDSL%NSLOFF(ISLAT)+ISLSTLON(JNUM)-YDSL%NSLSTA(ISLAT)+1
ENDDO

ALLOCATE(YDSL%NSLRECVPOS(YDSL%NSLRECVPTR(YDSL%NSLPROCS+1)-1))
DO JNUM=1,YDSL%NSLRECVPTR(YDSL%NSLPROCS+1)-1
  IRLATG=IRLSTLAT(JNUM)
  IRLAT=IRLATG-KFRSTLOFF
  YDSL%NSLRECVPOS(JNUM)= MOD(IRLSTLON(JNUM)-YDSL%NSLSTA(IRLAT)+&
   & KLOENG(IRLATG),KLOENG(IRLATG))+YDSL%NSLOFF(IRLAT)+1  
ENDDO

!     Find out the maximum of NSLPROCS over all processors on master
!     processor and update on all processors.

IF( MYPROC == 1 )THEN
  ITAG=MTAGSLAG+2
  ISLPROCSMX=YDSL%NSLPROCS
  DO JROC=2,NPROC
    CALL MPL_RECV(ISLPROCS,KSOURCE=NPRCIDS(JROC),KTAG=ITAG,&
     & CDSTRING='SLRSET:ISLPROCS')  
    ISLPROCSMX=MAX(ISLPROCSMX,ISLPROCS)
  ENDDO
  ITAG=MTAGSLAG+3
  DO JROC=2,NPROC
    CALL MPL_SEND(ISLPROCSMX,KDEST=NPRCIDS(JROC),KTAG=ITAG, &
     & CDSTRING='SLRSET:ISLPROCSMX')  
  ENDDO
ELSE
  ITAG=MTAGSLAG+2
  CALL MPL_SEND(YDSL%NSLPROCS,KDEST=NPRCIDS(1),KTAG=ITAG, &
   & CDSTRING='SLRSET:ISLPROCS')  
  ITAG=MTAGSLAG+3
  CALL MPL_RECV(ISLPROCSMX,KSOURCE=NPRCIDS(1),KTAG=ITAG,&
   & CDSTRING='SLRSET:ISLPROCSMX')  
ENDIF

IF( ISLPROCSMX <= 0 )THEN
  CALL ABOR1(' SLRSET: ERROR, ISLPROCSMX <= 0')
ENDIF


IF (LOUTPUT) THEN
  WRITE(NULOUT,'(" SLRSET: N",A2,"PROCS=",I6)') YDSL%CVER,YDSL%NSLPROCS
  WRITE(NULOUT,'(" SLRSET: N",A2,"RPT=",I9)') YDSL%CVER,YDSL%NSLRPT
  WRITE(NULOUT,'(" SLRSET: N",A2,"SPT=",I9)') YDSL%CVER,YDSL%NSLSPT
  WRITE(NULOUT,'(" SLRSET: N",A2,"COMM=")') YDSL%CVER
  WRITE(NULOUT,'(10(1X,I6))') YDSL%NSLCOMM(1:YDSL%NSLPROCS)
  IF (LMPDIAG) THEN
    WRITE(NULOUT,'(" SLRSET: N",A2,"SENDPOS=")') YDSL%CVER
    WRITE(NULOUT,'(10(1X,I6))') YDSL%NSLSENDPOS(1:YDSL%NSLSPT)
    WRITE(NULOUT,'(" SLRSET: N",A2,"RECVPOS=")') YDSL%CVER
    WRITE(NULOUT,'(10(1X,I6))') YDSL%NSLRECVPOS(1:YDSL%NSLRPT)
    WRITE(NULOUT,'(" SLRSET: NSLSENDPTR=")')
    WRITE(NULOUT,'(10(1X,I6))') YDSL%NSLSENDPTR(1:YDSL%NSLPROCS+1)
    WRITE(NULOUT,'(" SLRSET: NSLRECVPTR=")')
    WRITE(NULOUT,'(10(1X,I6))') YDSL%NSLRECVPTR(1:YDSL%NSLPROCS+1)
  ENDIF
  IF (LMPDIAG) CALL FLUSH(NULOUT)
ENDIF

DEALLOCATE(IXTPRO)
DEALLOCATE(IXTLAT)
DEALLOCATE(IXTLON)
DEALLOCATE(IRTPRO)
DEALLOCATE(IRLSTLAT)
DEALLOCATE(IRLSTLON)
DEALLOCATE(ISTPRO)
DEALLOCATE(ISLSTLAT)
DEALLOCATE(ISLSTLON)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SLRSET',1,ZHOOK_HANDLE)
END SUBROUTINE SLRSET
