      SUBROUTINE SUMP

!**** *SUMP * - Routine to initialize parallel environment

!     Purpose.
!     --------
!           Initialize yommp common block variables

!**   Interface.
!     ----------
!        *CALL* *SUMP *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!              COMMON YOMMP

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original   : 95-10-01
!        L. Isaksen : 96-02-20  NSPEC2MX added
!        K. YESSAD (APRIL 1997): add NPROCGP.
!        Modified : ??-??-?? J.Latour ?? tidied up by M.Hamrud
!        Modified : ??-??-?? J.Latour optimised computation of NPROCGP
!        Modified : 98-10-06 R. El Khatib move SUPROCGP etc to SUPROCFP
!        Modified : 98-12-09 C.Fischer remove doubly used array nbsetlev 
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : LSPLIT   ,MYPROC   ,
     &            MYSETA   ,MYSETB   ,MYSETW   ,MYSETV   ,MYSETM   ,
     &            MYSETN   ,NPHASE   ,NLAGA    ,NVALAG   ,NCOSTLAG ,
     &            NLAGB    ,NLAGBDY  ,NUMPP    ,NPROCM   ,
     &            NPTRMS   ,NALLMS   ,NLATLS   ,NLATLE   ,
     &            NULTPP   ,NPTRLS   ,NPTRSV   ,NPTRCV   ,NPTRTV   ,
     &            NPTRSVF  ,NPTRMF   ,NSPSTAF  ,NUMLL    ,NPTRLL   ,
     &            NUMVMO   ,NUMVMOJB ,MYLEVS   ,NPROCL   ,NPROCG   ,
     &            MYSENDG  ,MYRECVG  ,MYMSGS   ,
     &            MYSENDA  ,MYRECVA  ,MYSENDSETA,MYRECVSETA,
     &            MYSENDV  ,MYRECVV  ,MYSENDSETV,MYRECVSETV,
     &            MYSENDN  ,MYRECVN  ,MYSENDSETN,MYRECVSETN,
     &            NSTA     ,NONL     ,NPTRFRSTLAT,NPTRLSTLAT,
     &            NPTRLAT  ,NGPSET   ,NFRSTLAT ,NLSTLAT  ,NBSETLEV ,
     &            LSPLITLAT,MYLATS   ,NVMODIST ,NGPTRSEND,NGPTRRECV,
     &            NPTRFRSTLATF       ,NPTRLSTLATF,
     &            NFRSTLATF,NLSTLATF ,LBIDIR   ,NSPEC2V  ,
     &            NCPEC2V  ,NTPEC2V  ,NSPEC2VF ,NBSETSP  ,NFRSTLOFF,
     &            MYFRSTACTLAT,MYLSTACTLAT,NPTRFLOFF,NUMXPP
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YOMDIM   , ONLY : NDLUNL   ,NDLUXL   ,NDGL     ,NDGLG    ,
     &            NDGLL    ,NDGNH    ,NDGSAG   ,NDGSAL   ,NDGENG   ,
     &            NDGENL   ,NFLEVL   ,NFLEVG   ,NPROMA   ,NSMAX    ,
     &            NSPEC    ,NSPEC2   ,NSPEC2MX ,NSPOLEGL ,NCMAX    ,
     &            NDGUNL   ,NDGUXL   ,NDGUNG   ,NDGUXG   ,NDLUNG   ,
     &            NDLUXG   ,NCPEC    ,NCPEC2   ,NXMAX    ,NTMAX    ,
     &            NTPEC2   ,NUMP     ,NUMCP    ,NUMTP    ,NGPBLKS  ,
     &            NDGLLF   ,NXPEC    ,NUMXP
      USE YOMLAP   , ONLY : NASM0    ,NACM0    ,NATM0    ,MYMS
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,NHTYP    ,NGPTOT   ,
     &            NGPTOTG  ,NGPTOTMX ,NBDYSZG  ,RMUCEN   ,RLOCEN   ,
     &            RSTRET   ,RNLGINC
      USE YOMCT0   , ONLY : NCONF    ,NPROC    ,NPROCNPH ,NPRINTLEV,
     &            NPRGPNS  ,NPRGPEW  ,NPRTRW   ,NPRTRNS  ,NPRTRV   ,
     &            NPRTRN   ,LMESSP   ,LOUTPUT  ,LALLOPR
      USE YOMNMIA  , ONLY : NVMOD    ,NVMODPP  ,NVMODJB  ,NVMODJBPP
      USE YOMINI   , ONLY : NEINI

      IMPLICIT LOGICAL (L)
#include "namgem.h"

      INTERFACE
#include "sumplat.h"
      END INTERFACE

      INTEGER IC(NPRTRW), IIC(NPRTRV), IMYMS(NCMAX+1), IDUM1(0:NCMAX)
      INTEGER INUMTPP(NPRTRW), INUMCPP(NPRTRW)
      INTEGER IDUM2(0:NCMAX), IDUM3(NPRTRW+1), IDUM4(NCMAX+1)
      INTEGER, ALLOCATABLE :: INVMODIST(:,:)
      INTEGER INUMSVF(NPRTRV+1)
      INTEGER IGPTOTL(NPRTRW,NPRTRV)
      INTEGER IPTRLAT(NDGL)
      LOGICAL LLSPLITLAT(NDGL)

!      -----------------------------------------------------------------

!  Allocate pointer arrays used in this routine

      CALL SUALMP1


!*       1.    Initialize partitioning of wave numbers to PEs
!              ----------------------------------------------

      DO JA=1,NPRTRW
        IC(JA) = 0
      ENDDO
      CALL SUWAVEDI(NXMAX,NXMAX,
     &    NPRTRW,MYSETW,IDUM1,IDUMI1,IDUM2,NUMXPP,
     &    NXPEC,IDUMI4,IDUMI5,IDUM3,IDUM4)
      CALL SUWAVEDI(NSMAX,NTMAX,
     &    NPRTRW,MYSETW,NASM0,NSPOLEGL,IDUM2,NUMPP,
     &    NSPEC,NSPEC2,NSPEC2MX,NPOSSP,IDUM4)
      CALL SUWAVEDI(NTMAX,NTMAX,
     &    NPRTRW,MYSETW,NATM0,IDUMI1,IDUM2,INUMTPP,
     &    IDUMI2,NTPEC2,IDUMI3,IDUM3,IDUM4)
      CALL SUWAVEDI(NCMAX,NCMAX,
     &    NPRTRW,MYSETW,NACM0,IDUMI1,NPROCM,INUMCPP,
     &    NCPEC,NCPEC2,IDUMI3,IDUM3,IMYMS)

      NUMP  = NUMPP (MYSETW)
      NUMXP = NUMXPP(MYSETW)
      NUMCP = INUMCPP(MYSETW)
      NUMTP = INUMTPP(MYSETW)

      NPTRMS(1) = 1
      DO JA=2,NPRTRW
        NPTRMS(JA) = NPTRMS(JA-1)+NUMPP(JA-1)
      ENDDO

      DO JM=0,NSMAX
        NALLMS(IC(NPROCM(JM))+NPTRMS(NPROCM(JM))) = JM
        IC(NPROCM(JM))=IC(NPROCM(JM))+1
      ENDDO

      IPOS = 1
      DO JA=1,NPRTRW
        DO JMLOC=1,NUMPP(JA)
          IM = NALLMS(NPTRMS(JA)+JMLOC-1)
          NDIM0G(IM) = IPOS
          IPOS = IPOS+(NSMAX+1-IM)*2
        ENDDO
      ENDDO

!     For calculation of Legendre-polynomials.
!     Calculate start and end of latitude range on northern hemisphere
!     for which each A-set is responsible

      DO JA=1,NPRTRW
        NLATLS(JA) = 999
        NLATLE(JA) = -1
      ENDDO

      ILATPP = NDGNH/NPRTRW
      IRESTL  = NDGNH-NPRTRW*ILATPP
      DO JA=1,NPRTRW
        IF (JA.GT.IRESTL) THEN
          NLATLS(JA) = IRESTL*(ILATPP+1)+(JA-IRESTL-1)*ILATPP+1
          NLATLE(JA) = NLATLS(JA)+ILATPP-1
        ELSE
          NLATLS(JA) = (JA-1)*(ILATPP+1)+1
          NLATLE(JA) = NLATLS(JA)+ILATPP
        ENDIF
      ENDDO

      IF( NPHASE.GT.1 )THEN
        NPROCNPH=NPRTRW
      ELSE
        NPROCNPH=1
      ENDIF

      IF (LOUTPUT) THEN
        WRITE(NULOUT,'(/'' OUTPUT FROM ROUTINE SUMP - PART 1:''/)')
        WRITE(NULOUT,'('' NPROC     NPRGPNS NPRGPEW NPRTRW  NPRTRV '')')
        WRITE(NULOUT,'(1X,I4,4(1X,I7))')
     &               NPROC,NPRGPNS,NPRGPEW,NPRTRW,NPRTRV
        WRITE(NULOUT,'('' MYPROC MYSETA MYSETB MYSETW MYSETV '')')
        WRITE(NULOUT,'(5(1X,I6))') MYPROC,MYSETA,MYSETB,MYSETW,MYSETV
        WRITE(NULOUT,'('' LSPLIT NLAGA NLAGB '')')
        WRITE(NULOUT,'(1X,L4,2(1X,I4))') LSPLIT,NLAGA,NLAGB
        WRITE(NULOUT,'('' NVALAG NCOSTLAG NLAGBDY '')')
        WRITE(NULOUT,'(3(1X,I4))') NVALAG,NCOSTLAG,NLAGBDY
        WRITE(NULOUT,'('' NPHASE LBIDIR '')')
        WRITE(NULOUT,'(1X,I4,1X,L4)') NPHASE, LBIDIR
        WRITE(NULOUT,'('' NUMP NUMTP NUMCP'')')
        WRITE(NULOUT,'(4(1X,I4))') NUMP, NUMTP, NUMCP
        WRITE(NULOUT,'('' NUMPP '')')
        WRITE(NULOUT,'(20(1X,I4))')(NUMPP(JJ),JJ=1,NPRTRW)
        IF (NPRINTLEV.GE.1) THEN
          WRITE(NULOUT,'('' NPROCM '')')
          WRITE(NULOUT,'(20(1X,I4))')(NPROCM(JJ),JJ=0,NSMAX)
        ENDIF
        WRITE(NULOUT,'('' NSPOLEGL '')')
        WRITE(NULOUT,'(1X,I7)') NSPOLEGL
      ENDIF

! Calculate distribution of latitude related data structures

      IDGSA=1
      IDGL=NDGL
      CALL SUMPLAT(IMEDIAP,IRESTM,IDGSA,IDGL,NPRGPNS,MYSETA,
     &             NFRSTLAT,NLSTLAT,NFRSTLOFF,NPTRLAT,
     &             NPTRFRSTLAT,NPTRLSTLAT,NPTRFLOFF,
     &             NULTPP,NPROCG,NPTRLS,LSPLIT,LSPLITLAT)

!       recalculate in case the distribution of latitudes and levels is
!       different in Fourier space (without disturbing the SUMPLAT
!       output belonging to grid-space)

      CALL SUMPLAT(IMEDIAPF,IRESTMF,IDGSA,IDGL,NPRTRNS,MYSETW,
     &             NFRSTLATF,NLSTLATF,IFRSTLOFF,IPTRLAT,
     &             NPTRFRSTLATF,NPTRLSTLATF,IPTRFLOFF,
     &             NULTPP,NPROCL,NPTRLS,LSPLIT,LLSPLITLAT)

      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(UNIT=NULOUT,FMT='(/'' OUTPUT FROM ROUTINE SUMPLAT: ''/)')
        WRITE(UNIT=NULOUT,FMT='('' NULTPP '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NULTPP(1:NPRTRNS)
        WRITE(UNIT=NULOUT,FMT='('' NPROCL '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NPROCL(IDGSA:IDGL)
        WRITE(UNIT=NULOUT,FMT='('' NFRSTLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NFRSTLAT(1:NPRGPNS)
        WRITE(UNIT=NULOUT,FMT='('' NFRSTLATF'')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NFRSTLATF(1:NPRTRNS)
        WRITE(UNIT=NULOUT,FMT='('' NLSTLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NLSTLAT(1:NPRGPNS)
        WRITE(UNIT=NULOUT,FMT='('' NLSTLATF'')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NLSTLATF(1:NPRTRNS)
        WRITE(UNIT=NULOUT,FMT='('' NFRSTLOFF  NPTRFLOFF '')')
        WRITE(UNIT=NULOUT,FMT='(2(1X,I6))') NFRSTLOFF, NPTRFLOFF
        WRITE(UNIT=NULOUT,FMT='('' NPTRLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NPTRLAT(IDGSA:IDGL)
        WRITE(UNIT=NULOUT,FMT='('' LSPLITLAT '')')
        WRITE(UNIT=NULOUT,FMT='(50(1X,L1))') LSPLITLAT(IDGSA:IDGL)
        WRITE(UNIT=NULOUT,FMT='('' NPTRFRSTLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NPTRFRSTLAT(1:NPRGPNS)
        WRITE(UNIT=NULOUT,FMT='('' NPTRLSTLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NPTRLSTLAT(1:NPRGPNS)
        WRITE(UNIT=NULOUT,FMT='(/)')
      ENDIF

!        number of latitudes owned by each A-set member in Fourier    space
      NDGLL  = NULTPP(MYSETW)
      IF (LMESSP) THEN
        NDGSAL = 1
        NDGENL = NLSTLAT(MYSETA)-NFRSTLOFF
      ELSE
        NDGSAL = NDGSAG
        NDGENL = NDGENG
      ENDIF

! Calculation of distribution of grid points to processors
! Splitting of grid in b direction

      CALL SUSTAONL(IMEDIAP,IRESTM)

      IF (LMESSP) THEN
        IF (NFRSTLAT(MYSETA)+NULTPP(MYSETA).LE.NDGUXG) THEN
          NDGUXL=NULTPP(MYSETA)
          NDGUNL  = 1
        ELSE
          NDGUXL=NDGUXG-NFRSTLAT(MYSETA)+1
          NDGUNL  = 1
        ENDIF
      ELSE
        DO JGL=NDGSAG,NDGENG
          NDLUNL(JGL,MYSETB)=NDLUNG
          NDLUXL(JGL,MYSETB)=NDLUXG
        ENDDO
        NDGUNL=NDGUNG
        NDGUXL=NDGUXG
      ENDIF

!     Set up switches to control split latitude communication

      CALL SUSPLITLAT

!     compute number of grid points each processor has in the part of
!     the set which intersects with its set distribution in Fourier
!     ---------------------------- space ----------------------------

      DO JA=1,NPRGPNS
        IGL1=NFRSTLAT(JA)
        IGL2=NLSTLAT(JA)
        DO JB=1,NPRGPEW
          CALL SET2PE(IPE,JA,JB,0,0)
          IGPSET=0
          DO JGL=IGL1,IGL2
            IGL = NPTRFRSTLAT(JA)+JGL-IGL1
            IF(NPROCL(JGL).EQ.MYSETW) THEN
              IGPSET = IGPSET+NONL(IGL,JB)
            ENDIF
          ENDDO
          NGPSET(IPE,1)=IGPSET
        ENDDO
      ENDDO

!     compute first and last actual latitudes of local processor
!     ----------------------------------------------------------

      MYFRSTACTLAT = NFRSTLAT(MYSETA)
      MYLSTACTLAT  = NLSTLAT (MYSETA)
      ILBEG=NFRSTLAT(MYSETA)-NFRSTLOFF
      ILEND=NLSTLAT (MYSETA)-NFRSTLOFF

      DO JGL=ILBEG,ILEND
        IF (NONL(NPTRFLOFF+JGL,MYSETB).EQ.0) THEN
          MYFRSTACTLAT = MYFRSTACTLAT+1
        ELSE
          GOTO 757
        ENDIF
      ENDDO
  757 CONTINUE

      DO JGL=ILEND,ILBEG,-1
        IF (NONL(NPTRFLOFF+JGL,MYSETB).EQ.0) THEN
          MYLSTACTLAT = MYLSTACTLAT-1
        ELSE
          GOTO 857
        ENDIF
      ENDDO
  857 CONTINUE

!     set up communication structure for recursive transposition

      IF (NPRTRW.GT.1) THEN
        CALL SUMPRETR(NPRTRW,MYSETW,NPHASE,MYSENDA,MYRECVA)
      ENDIF

!     set up communication structure for global communication

      DO JROC=1,NPROC-1
        MYSENDG(JROC)=MOD(MYPROC+JROC-1,NPROC)+1
        MYRECVG(JROC)=MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
      ENDDO

! Bi-directional transposition. Make sure it is possible to call it.

      IF (LBIDIR) THEN
        IF(MOD(NPRTRW,2).EQ.1) THEN
          IF (LOUTPUT) THEN
            WRITE(NULOUT,*) ' Bi-directional transposition',
     &      ' requested. it is not implemented for odd number of PEs'
     &      ,' in A-direction'
            WRITE(NULOUT,*) ' lbidir reset to default value .false.'
            LBIDIR=.FALSE.
          ENDIF
        ELSEIF (NPHASE.GT.1) THEN
          WRITE(NULOUT,*) ' Bi-directional transposition',
     &    ' requested. it is not implemented for nphase>1'
          WRITE(NULOUT,*) ' lbidir reset to default value .false.'
          LBIDIR=.FALSE.
        ELSE
          IF (NPRTRW.GT.1) CALL SUBIDIR(NPRTRW,MYSETW,LOUTPUT,NULOUT,
     &      MYSENDA,MYRECVA)
          IF (NPROC.GT.1) CALL SUBIDIR(NPROC,MYPROC,LOUTPUT,NULOUT,
     &      MYSENDG,MYRECVG)
        ENDIF
      ENDIF

! Reset communication tables to represent the a- and b-set of this PE

      DO JA=1,NPRTRW-1
        MYSENDSETA(JA)=MYSENDA(JA)
        MYRECVSETA(JA)=MYRECVA(JA)
        CALL SET2PE(IPE,0,0,MYSENDA(JA),MYSETV)
        MYSENDA(JA)=IPE
        CALL SET2PE(IPE,0,0,MYRECVA(JA),MYSETV)
        MYRECVA(JA)=IPE
      ENDDO

      DO JB=1,NPRTRV-1
        JSEND=MOD(JB-1+MYSETV,NPRTRV)+1
        JRECV=MOD(-JB-1+MYSETV+NPRTRV,NPRTRV)+1
        MYSENDSETV(JB)=JSEND
        MYRECVSETV(JB)=JRECV
        CALL SET2PE(IPE,0,0,MYSETW,JSEND)
        MYSENDV(JB)=IPE
        CALL SET2PE(IPE,0,0,MYSETW,JRECV)
        MYRECVV(JB)=IPE
      ENDDO

      DO JB=1,NPRTRN-1
        JSEND=MOD(JB-1+MYSETN,NPRTRN)+1
        JRECV=MOD(-JB-1+MYSETN+NPRTRN,NPRTRN)+1
        MYSENDSETN(JB)=JSEND
        MYRECVSETN(JB)=JRECV
        CALL SET2PE(IPE,0,0,MYSETM,JSEND)
        MYSENDN(JB)=IPE
        CALL SET2PE(IPE,0,0,MYSETM,JRECV)
        MYRECVN(JB)=IPE
      ENDDO

! Code that handles control of 3D-transposition

!  Partitioning of spectral coefficients in semi-implicit calculations
!  Be careful : NSPEC2 varies between A-processor sets, so NPTRSV() 
!  differs on different A-processor sets.

      INSEF=NSPEC2/NPRTRV
      IRESTF=NSPEC2-INSEF*NPRTRV
      NPTRSV(1)=1
      DO JB=2,NPRTRV+1
        IF(JB-1.LE.IRESTF) THEN
          NPTRSV(JB)=NPTRSV(JB-1)+INSEF+1
        ELSE
          NPTRSV(JB)=NPTRSV(JB-1)+INSEF
        ENDIF
      ENDDO

      INSEF=NCPEC2/NPRTRV
      IRESTF=NCPEC2-INSEF*NPRTRV
      NPTRCV(1)=1
      DO JB=2,NPRTRV+1
        IF(JB-1.LE.IRESTF) THEN
          NPTRCV(JB)=NPTRCV(JB-1)+INSEF+1
        ELSE
          NPTRCV(JB)=NPTRCV(JB-1)+INSEF
        ENDIF
      ENDDO

      INSEF=NTPEC2/NPRTRV
      IRESTF=NTPEC2-INSEF*NPRTRV
      NPTRTV(1)=1
      DO JB=2,NPRTRV+1
        IF(JB-1.LE.IRESTF) THEN
          NPTRTV(JB)=NPTRTV(JB-1)+INSEF+1
        ELSE
          NPTRTV(JB)=NPTRTV(JB-1)+INSEF
        ENDIF
      ENDDO

!  Partitioning of spectral coefficients in semi-implicit calculations
!  for the case where complete m-columns are required.

      IITER=0
      DO
        LLBAL=.TRUE.
        IBSET=MIN(NPRTRV,NUMP)
        LLBAL=IITER.NE.0
        DO JB=MIN(2,NPRTRV),IBSET
          IF( NPTRMF(JB).EQ.-999 ) LLBAL=.FALSE.
        ENDDO
        IF( LLBAL ) EXIT
        IITER=IITER+1
        NPTRMF(:)=-999
        INUMSVF(:)=0
        IBSET=MIN(NPRTRV,NUMP)
        NPTRMF(1)=1
        NPTRMF(IBSET+1:NPRTRV+1)=NUMP+1
        ISPEC2REM=NSPEC2
        IAVE=(ISPEC2REM-1)/IBSET+1-IITER
        DO JMLOC=NUMP,1,-1
          IM=IMYMS(JMLOC)
          INM=2*(NSMAX-IM+1)
          IF (INUMSVF(IBSET).LT.IAVE) THEN
            INUMSVF(IBSET)=INUMSVF(IBSET)+INM
          ELSE
            NPTRMF(IBSET)=JMLOC+1
            ISPEC2REM=ISPEC2REM-INUMSVF(IBSET)
            IBSET=IBSET-1
            IF (IBSET.EQ.0) THEN
              CALL ABOR1('SUMP : PROBLEM PARTITIONING SPECTRAL SPACE')
            ENDIF
            IAVE=(ISPEC2REM-1)/IBSET+1-IITER
            INUMSVF(IBSET)=INUMSVF(IBSET)+INM
          ENDIF
        ENDDO
      ENDDO

      NPTRSVF(1)=1
      DO JB=2,NPRTRV+1
        NPTRSVF(JB)=NPTRSVF(JB-1)+INUMSVF(JB-1)
      ENDDO

      NSPSTAF(:)=-999
      III=1
      DO JMLOC=NPTRMF(MYSETV),NPTRMF(MYSETV+1)-1
        NSPSTAF(IMYMS(JMLOC))=III
        III=III+2*(NSMAX-IMYMS(JMLOC)+1)
      ENDDO

      IPRUSED=MIN(NFLEVG+1,NPRTRV)
      NPTRLL(1)=1
      DO JB=2,IPRUSED+1
        NPTRLL(JB)=NPTRLL(JB-1)+NUMLL(JB-1)
      ENDDO

      NBSETSP = IPRUSED

      ILEV = 0
      DO JB=1,NPRTRV
        DO JLEV=1,NUMLL(JB)
          ILEV = ILEV + 1
          NBSETLEV(ILEV) = JB
        ENDDO
      ENDDO

      DO JLEV=1,NFLEVL
        MYLEVS(JLEV) = NPTRLL(MYSETV)+JLEV-1
      ENDDO

!  Define distribution of vertical normal modes

!  Temporary allocation of over-dimensioned array for the
!  distribution of vertical normal modes. Both NMI and Jb are 
!  considered. The same distribution is used for NMI and Jb, 
!  so only one table (NVMODIST) is needed, together with the
!  counters NVMODJBPP and NVMODPP.


      LLDONMI=NEINI.NE.0.AND.NEINI.NE.2
      LLVAR=NCONF/100.NE.0.AND.NCONF/100.NE.2
      IF (LLDONMI) THEN
        INVMODMX=MAX(NVMOD,NVMODJB)
        ALLOCATE (INVMODIST(INVMODMX,NPRTRV))
        IF (LALLOPR) WRITE(NULOUT,9990) 'INVMODIST',SIZE(INVMODIST),
     &    SHAPE(INVMODIST)

        NUMVMO(:)=0
        IF (LLVAR) NUMVMOJB(:)=0
        NVMODPP = 0
        NVMODJBPP = 0

        INVMODIST(:,:)=-999
        IIC(:)  = 1
        IND = 1
        IK  = 0
        DO JNMODE=1,INVMODMX
          IK = IK + IND
          IF (IK.GT.NPRTRV) THEN
            IK = NPRTRV
            IND = -1
          ELSEIF (IK.LT.1) THEN
            IK = 1
            IND = 1
          ENDIF
          IF (JNMODE.LE.NVMOD) NUMVMO(IK)=NUMVMO(IK)+1
          IF (LLVAR.AND.JNMODE.LE.NVMODJB) NUMVMOJB(IK)=NUMVMOJB(IK)+1
          INVMODIST(IIC(IK),IK) = JNMODE
          IIC(IK) = IIC(IK)+1
        ENDDO
        IF (LLVAR) NVMODJBPP = NUMVMOJB(MYSETV)
        NVMODPP = NUMVMO(MYSETV)
      ENDIF


! Define local definitions for this processor set

      NSPEC2V=NPTRSV(MYSETV+1)-NPTRSV(MYSETV)
      NCPEC2V=NPTRCV(MYSETV+1)-NPTRCV(MYSETV)
      NTPEC2V=NPTRTV(MYSETV+1)-NPTRTV(MYSETV)
      NSPEC2VF=NPTRSVF(MYSETV+1)-NPTRSVF(MYSETV)

      NGPTOT=0
      DO JGL=1,MIN(NDGENL,NDGLG)
        NGPTOT=NGPTOT+NONL(NPTRFLOFF+JGL,MYSETB)
      ENDDO

! Calculate total number of grid point on the globe, and maximum number 
! of grid point over the range of the individual processors
      NGPTOTG=0
      DO JGL=1,NDGLG
        NGPTOTG=NGPTOTG+NLOENG(JGL)
      ENDDO
      IF (LMESSP) THEN
        NBDYSZG=NGPTOTG
      ENDIF

!  IGPTOTL is the number of grid points in each individual processor

      DO JA=1,NPRGPNS
        DO JB=1,NPRGPEW
          IGPTOT=0
          DO JGL=NPTRFRSTLAT(JA),NPTRLSTLAT(JA)
            IGPTOT=IGPTOT+NONL(JGL,JB)
          ENDDO
          IGPTOTL(JA,JB)=IGPTOT
        ENDDO
      ENDDO
      NGPTOTMX=MAXVAL(IGPTOTL)

!  Calculate number of NPROMA-blocks of grid point data

      NGPBLKS=(NGPTOT-1)/NPROMA+1

!  Allocate more pointer arrays that depends on distributed dimensions

      CALL SUALMP2

      MYMS(:)=-999
      DO JMLOC=1,NUMCP
        MYMS(JMLOC)=IMYMS(JMLOC)
      ENDDO

      IF (LMESSP) THEN
        ISTAL=NDGSAL
        IENDL=NDGENL
        DO JLT=ISTAL,IENDL
          MYLATS(JLT) = NFRSTLAT(MYSETA)+JLT-NDGSAL
        ENDDO
      ELSE
        ISTAL=NDGSAG
        IENDL=NDGENG
        DO JLT=ISTAL,IENDL
          MYLATS(JLT)=JLT
        ENDDO
      ENDIF

!     Compute tables to assist GP to/from Fourier space transpositions

      IF(LMESSP) THEN
        NGPTRSEND(:,:,:)=0
        IBLOCK=1
        IROF=1
        IBFIRST=1
        IPROCLAST=NPROCL(NFRSTLOFF+1)
        DO JGL=1,NDGENL
!           find processor which deals with this latitude in Fourier distribution
          IPROC=NPROCL(NFRSTLOFF+JGL)
          IF(IPROC.GT.NPRTRNS) THEN
            WRITE(NULOUT,'(A,I8)')
     &        ' SUMP ERROR : exceeding processor limit ',NPRTRNS
            CALL ABOR1(' SUMP ERROR : exceeding processor limit ')
          ENDIF

!           for each latitude on this processor, find first and last points
!           for each NPROMA chunk, for each destination processor
          IF(IPROC.NE.IPROCLAST) THEN
            IF(IROF.GT.1) THEN
              NGPTRSEND(1,IBLOCK,IPROCLAST)=IBFIRST
              NGPTRSEND(2,IBLOCK,IPROCLAST)=IROF-1
            ENDIF
            IF(IROF.LE.NPROMA) IBFIRST=IROF
            IPROCLAST=IPROC
          ENDIF
          IFIRST=NSTA(NPTRFLOFF+JGL,MYSETB)
          ILAST =IFIRST + NONL(NPTRFLOFF+JGL,MYSETB) -1
          DO IBL=IFIRST,ILAST
            IF(IROF.EQ.NPROMA) THEN
              IBLAST=IROF
              NGPTRSEND(1,IBLOCK,IPROC)=IBFIRST
              NGPTRSEND(2,IBLOCK,IPROC)=IBLAST
              IF(IBLOCK.LT.NGPBLKS) IBLOCK=IBLOCK+1
              IROF=0
              IBFIRST=1
            ENDIF
            IROF=IROF+1
          ENDDO
        ENDDO
        IF(IROF.NE.1.AND.IROF.NE.IBFIRST) THEN
!           non-empty residual block after last latitude line
          IBLAST=IROF-1
          NGPTRSEND(1,IBLOCK,IPROC)=IBFIRST
          NGPTRSEND(2,IBLOCK,IPROC)=IBLAST
        ENDIF
!         sum up over blocks
        NGPTRRECV(:)=0
        DO JPRTRNS=1,NPRTRNS
          DO JBLKS=1,NGPBLKS
            IF(NGPTRSEND(1,JBLKS,JPRTRNS).GT.0) THEN
              NGPTRRECV(JPRTRNS)=NGPTRRECV(JPRTRNS)+
     &           NGPTRSEND(2,JBLKS,JPRTRNS)-NGPTRSEND(1,JBLKS,JPRTRNS)+1
            ENDIF
          ENDDO
        ENDDO

      ENDIF


      IF (LLDONMI) THEN
        IF (LLVAR) THEN
          INVMODMXPP=MAX(MAXVAL(NUMVMO),MAXVAL(NUMVMOJB))
        ELSE
          INVMODMXPP=MAXVAL(NUMVMO)
        ENDIF
        NVMODIST(1:INVMODMXPP,:)=INVMODIST(1:INVMODMXPP,:)
        DEALLOCATE(INVMODIST)
        IF (LALLOPR) WRITE(NULOUT,9991) 'INVMODIST'
 9991   FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')
      ENDIF

      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(NULOUT,'(/'' OUTPUT FROM ROUTINE SUMP - PART 2:''/)')
        WRITE(NULOUT,'('' MYMS '')')
        WRITE(NULOUT,'(30(1X,I3))')(MYMS(JJ),JJ=1,NUMP)
        WRITE(NULOUT,'('' NALLMS '')')
        WRITE(NULOUT,'(30(1X,I3))')(NALLMS(JJ),JJ=1,NSMAX+1)
        WRITE(NULOUT,'('' NPTRMS '')')
        WRITE(NULOUT,'(20(1X,I4))')(NPTRMS(JJ),JJ=1,NPRTRW)
        WRITE(NULOUT,'('' NPOSSP '')')
        WRITE(NULOUT,'(20(1X,I4))')(NPOSSP(JJ),JJ=1,NPRTRW)
        WRITE(NULOUT,'('' NASM0 '')')
        WRITE(NULOUT,'(16(1X,I6))')(NASM0(JJ),JJ=0,NSMAX)
        WRITE(NULOUT,'('' NACM0 '')')
        WRITE(NULOUT,'(16(1X,I6))')(NACM0(JJ),JJ=0,NCMAX)
        WRITE(NULOUT,'('' NATM0 '')')
        WRITE(NULOUT,'(16(1X,I6))')(NATM0(JJ),JJ=0,NTMAX)
        WRITE(NULOUT,'('' NDIM0G '')')
        WRITE(NULOUT,'(16(1X,I6))')(NDIM0G(JJ),JJ=0,NSMAX)
        WRITE(NULOUT,'('' NSPEC, NSPEC2, NSPEC2MX, NSPEC2V, NSPEC2VF'')
     &     ')
        WRITE(NULOUT,'(5(1X,I6))')NSPEC, NSPEC2, NSPEC2MX, NSPEC2V,
     &     NSPEC2VF
        WRITE(NULOUT,'('' NTPEC2, NTPEC2V, NCPEC, NCPEC2, NCPEC2V'')')
        WRITE(NULOUT,'(5(1X,I6))')NTPEC2, NTPEC2V, NCPEC,NCPEC2, NCPEC2V
        WRITE(NULOUT,'('' NLATLS '')')
        WRITE(NULOUT,'(20(1X,I4))')(NLATLS(JJ),JJ=1,NPRTRW)
        WRITE(NULOUT,'('' NLATLE '')')
        WRITE(NULOUT,'(20(1X,I4))')(NLATLE(JJ),JJ=1,NPRTRW)
        WRITE(NULOUT,'('' NDGLL,NDGSAL,NDGENL '')')
        WRITE(NULOUT,'(1X,3I4)') NDGLL, NDGSAL, NDGENL
        WRITE(NULOUT,'('' NDGLG,NDGSAG,NDGENG '')')
        WRITE(NULOUT,'(1X,3I4)') NDGLG, NDGSAG, NDGENG
        WRITE(NULOUT,'('' MYFRSTACTLAT, MYLSTACTLAT '')')
        WRITE(NULOUT,'(1X,2I4)') MYFRSTACTLAT, MYLSTACTLAT
        WRITE(NULOUT,'('' NPTRLS '')')
        WRITE(NULOUT,'(20(1X,I4))')(NPTRLS(JJ),JJ=1,NPRTRW)
        WRITE(NULOUT,'('' NGPBLKS ='',I8)') NGPBLKS
        IF (NPRGPNS.GT.1) THEN
          WRITE(NULOUT,'('' MYSENDA '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYSENDA(JJ),JJ=1,NPRTRNS-1)
          WRITE(NULOUT,'('' MYRECVA '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYRECVA(JJ),JJ=1,NPRTRNS-1)
          WRITE(NULOUT,'('' MYSENDSETA '')')
          WRITE(NULOUT,'(20(1X,I4))')(MYSENDSETA(JJ),JJ=1,NPRTRNS-1)
          WRITE(NULOUT,'('' MYRECVSETA '')')
          WRITE(NULOUT,'(20(1X,I4))')(MYRECVSETA(JJ),JJ=1,NPRTRNS-1)
          WRITE(NULOUT,'('' MYMSGS '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYMSGS(JJ),JJ=1,NPRTRNS-1)
        ENDIF
        IF(LMESSP) THEN
          WRITE(NULOUT,'('' NGPTRSEND '')')
          WRITE(NULOUT,'('' Processor Group='',i4,'' Block='',i4,2I8)')
     &          ((IP,IBL,NGPTRSEND(1,IBL,IP),NGPTRSEND(2,IBL,IP),
     &          IBL=1,NGPBLKS),IP=1,NPRTRNS)
          WRITE(NULOUT,'('' NGPTRRECV '')')
          WRITE(NULOUT,'(20(1X,I6))')(NGPTRRECV(IP),IP=1,NPRTRNS)
        ENDIF
        IF (NPRTRV.GT.1) THEN
          WRITE(NULOUT,'('' MYSENDV '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYSENDV(JJ),JJ=1,NPRTRV-1)
          WRITE(NULOUT,'('' MYRECVV '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYRECVV(JJ),JJ=1,NPRTRV-1)
          WRITE(NULOUT,'('' MYSENDSETV '')')
          WRITE(NULOUT,'(20(1X,I4))')(MYSENDSETV(JJ),JJ=1,NPRTRV-1)
          WRITE(NULOUT,'('' MYRECVSETV '')')
          WRITE(NULOUT,'(20(1X,I4))')(MYRECVSETV(JJ),JJ=1,NPRTRV-1)
        ENDIF
        IF (NPRTRN.GT.1) THEN
          WRITE(NULOUT,'('' MYSENDN '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYSENDN(JJ),JJ=1,NPRTRN-1)
          WRITE(NULOUT,'('' MYRECVN '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYRECVN(JJ),JJ=1,NPRTRN-1)
          WRITE(NULOUT,'('' MYSENDSETN '')')
          WRITE(NULOUT,'(20(1X,I4))')(MYSENDSETN(JJ),JJ=1,NPRTRN-1)
          WRITE(NULOUT,'('' MYRECVSETN '')')
          WRITE(NULOUT,'(20(1X,I4))')(MYRECVSETN(JJ),JJ=1,NPRTRN-1)
        ENDIF
        IF(LMESSP) THEN
          WRITE(NULOUT,'('' MYSENDG '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYSENDG(JJ),JJ=1,NPROC-1)
          WRITE(NULOUT,'('' MYRECVG '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYRECVG(JJ),JJ=1,NPROC-1)
          WRITE(NULOUT,'('' NGPSET '')')
          WRITE(NULOUT,'(16(1X,I6))')(NGPSET(IP,1),IP=1,NPROC)
          WRITE(NULOUT,'('' NPTRSV '')')
          WRITE(NULOUT,'(16(1X,I6))')(NPTRCV(JJ),JJ=1,NPRTRV+1)
          WRITE(NULOUT,'('' NPTRCV '')')
          WRITE(NULOUT,'(16(1X,I6))')(NPTRSV(JJ),JJ=1,NPRTRV+1)
          WRITE(NULOUT,'('' NPTRTV '')')
          WRITE(NULOUT,'(16(1X,I6))')(NPTRTV(JJ),JJ=1,NPRTRV+1)
          WRITE(NULOUT,'('' NPTRSVF '')')
          WRITE(NULOUT,'(16(1X,I6))')(NPTRSVF(JJ),JJ=1,NPRTRV+1)
          WRITE(NULOUT,'('' NPTRMF '')')
          WRITE(NULOUT,'(16(1X,I6))')(NPTRMF(JJ),JJ=1,NPRTRV+1)
          WRITE(NULOUT,'('' NSPSTAF-VALUES FOR THE M-WAVES USED '')')
          WRITE(NULOUT,'(6(1x,''('',I4,I6,'')''))') (MYMS(JMLOC),
     &     NSPSTAF(MYMS(JMLOC)),JMLOC=NPTRMF(MYSETV),NPTRMF(MYSETV+1)-1)
          WRITE(NULOUT,'('' MYLEVS '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYLEVS(JJ),JJ=1,NFLEVL)
          WRITE(NULOUT,'('' NUMLL '')')
          WRITE(NULOUT,'(20(1X,I4))')(NUMLL(JJ),JJ=1,NPRTRV+1)
        ENDIF
        IF (LLDONMI) THEN
          WRITE(NULOUT,'('' NUMVMO '')')
          WRITE(NULOUT,'(20(1X,I4))')(NUMVMO(JJ),JJ=1,NPRTRV)
          IF (LLVAR) THEN
            WRITE(NULOUT,'('' NUMVMOJB '')')
            WRITE(NULOUT,'(20(1X,I4))')(NUMVMOJB(JJ),JJ=1,NPRTRV)
            WRITE(NULOUT,'('' NVMODJBPP '')')
            WRITE(NULOUT,'(1X,I6)')NVMODJBPP
          ENDIF
          WRITE(NULOUT,'('' NVMODPP NBSETSP '')')
          WRITE(NULOUT,'(1X,2I6)')NVMODPP, NBSETSP
          DO JBSET=1,NPRTRV
            WRITE(NULOUT,'('' NVMODIST FOR B-SET NUMBER '',I3)') JBSET
            IF (LLVAR) THEN
              IIMX=MAX(NUMVMO(JBSET),NUMVMOJB(JBSET))
            ELSE
              IIMX=NUMVMO(JBSET)
            ENDIF
            WRITE(NULOUT,'(20(1X,I4))')(NVMODIST(1:IIMX,JBSET))
          ENDDO
        ENDIF
        WRITE(NULOUT,'('' NPTRLL '')')
        WRITE(NULOUT,'(20(1X,I4))')(NPTRLL(JJ),JJ=1,NPRTRV+1)
        WRITE(NULOUT,'('' NBSETLEV '')')
        WRITE(NULOUT,'(20(1X,I4))')(NBSETLEV(JJ),JJ=1,NFLEVG)
        WRITE(NULOUT,'('' MYLATS '')')
        WRITE(NULOUT,'(20(1X,I4))') (MYLATS(JJ),JJ=ISTAL,IENDL)
      ENDIF
      IF (LOUTPUT) THEN
        WRITE(UNIT=NULOUT,FMT='('' NGPTOT NGPTOTMX NGPTOTG '')')
        WRITE(UNIT=NULOUT,FMT='(3(1X,I6))') NGPTOT, NGPTOTMX, NGPTOTG
      ENDIF

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUMP
