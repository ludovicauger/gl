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
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : LSPLIT   ,MYPROC   ,MYSETA   ,MYSETB   ,
     &            NPHASE   ,NLAGA    ,NVALAG   ,NCOSTLAG ,NLAGB    ,
     &            NLAGBDY  ,MYSETAF  ,NUMPP    ,NPROCM   ,NUMPROCGP,
     &            NPTRMS   ,NALLMS   ,NLATLS   ,NLATLE   ,NULTPP   ,
     &            NULTPPF  ,NPTRLS   ,NPTRLSF  ,NPTRSV   ,NPTRCV   ,
     &            NPTRTV   ,NPTRSVF  ,NPTRMF   ,NSPSTAF  ,NUMLL    ,
     &            NPTRLL   ,NUMVMO   ,NUMVMOJB ,MYLEVS   ,NPROCL   ,
     &            NPROCLF  ,MYSENDA  ,MYRECVA  ,MYSENDG  ,MYRECVG  ,
     &            MYMSGS   ,MYSENDB  ,MYRECVB  ,MYSENDSETA,MYRECVSETA,
     &            MYSENDSETB,MYRECVSETB,NONL     ,NPTRFRSTLAT,
     &            NPTRFRSTLATF,NPTRLSTLAT,NPTRLSTLATF,NGPSET   ,
     &            NFRSTLAT ,NFRSTLATF,NLSTLAT  ,NLSTLATF ,NBSETLEV ,
     &            LSPLITLAT,MYLATS   ,NVMODIST ,LBIDIR   ,NSPEC2V  ,
     &            NCPEC2V  ,NTPEC2V  ,NSPEC2VF ,NBSETSP  ,NFRSTLOFF,
     &            MYFRSTACTLAT,MYLSTACTLAT,NPTRFLOFF,NFRSTLOFFF,
     &            NPTRFLOFFF, NUMXPP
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
     &            RSTRET   ,TEQREF   ,RNLGINC
      USE YOMCT0   , ONLY : NCONF    ,NPROC    ,NPROCA   ,NPROCB   ,
     &            NPROCNPH ,NPRINTLEV,NPRGPNS  ,NPRGPEW  ,NPRTRW   ,
     &            NPRTRNS  ,NPRTRV   ,LFPOS    ,LMESSP   ,
     &            LOUTPUT  ,LALLOPR
      USE YOMNMIA  , ONLY : NVMOD    ,NVMODPP  ,NVMODJB  ,NVMODJBPP
      USE YOMINI   , ONLY : NEINI

      IMPLICIT LOGICAL (L)
#include "namgem.h"

      INTERFACE
#include "sumplat.h"
      END INTERFACE

      INTEGER IC(NPROCA), IIC(NPRTRV), IMYMS(NCMAX+1), IDUM1(0:NCMAX)
      INTEGER INUMTPP(NPROCA), INUMCPP(NPROCA)
      INTEGER IDUM2(0:NCMAX), IDUM3(NPROCA+1), IDUM4(NCMAX+1)
      INTEGER, ALLOCATABLE :: INVMODIST(:,:)
      INTEGER INUMSVF(NPRTRV+1)
      INTEGER IGPTOTL(NPROCA,NPROCB)
      LOGICAL,POINTER :: LLSPLITLAT(:)

!      -----------------------------------------------------------------

!  Allocate pointer arrays used in this routine

      CALL SUALMP1


!*       1.    Initialize partitioning of wave numbers to PEs
!              ----------------------------------------------

      DO JA=1,NPROCA
        IC(JA) = 0
      ENDDO
      CALL SUWAVEDI(NXMAX,NXMAX,
     &    NPROCA,MYSETA,IDUM1,IDUMI1,IDUM2,NUMXPP,
     &    NXPEC,IDUMI4,IDUMI5,IDUM3,IDUM4)
      CALL SUWAVEDI(NSMAX,NTMAX,
     &    NPROCA,MYSETA,NASM0,NSPOLEGL,IDUM2,NUMPP,
     &    NSPEC,NSPEC2,NSPEC2MX,NPOSSP,IDUM4)
      CALL SUWAVEDI(NTMAX,NTMAX,
     &    NPROCA,MYSETA,NATM0,IDUMI1,IDUM2,INUMTPP,
     &    IDUMI2,NTPEC2,IDUMI3,IDUM3,IDUM4)
      CALL SUWAVEDI(NCMAX,NCMAX,
     &    NPROCA,MYSETA,NACM0,IDUMI1,NPROCM,INUMCPP,
     &    NCPEC,NCPEC2,IDUMI3,IDUM3,IMYMS)

      NUMP = NUMPP(MYSETA)
      NUMXP = NUMXPP(MYSETA)
      NUMCP = INUMCPP(MYSETA)
      NUMTP = INUMTPP(MYSETA)

      NPTRMS(1) = 1
      DO JA=2,NPROCA
        NPTRMS(JA) = NPTRMS(JA-1)+NUMPP(JA-1)
      ENDDO

      DO JM=0,NSMAX
        NALLMS(IC(NPROCM(JM))+NPTRMS(NPROCM(JM))) = JM
        IC(NPROCM(JM))=IC(NPROCM(JM))+1
      ENDDO

      IPOS = 1
      DO JA=1,NPROCA
        DO JMLOC=1,NUMPP(JA)
          IM = NALLMS(NPTRMS(JA)+JMLOC-1)
          NDIM0G(IM) = IPOS
          IPOS = IPOS+(NSMAX+1-IM)*2
        ENDDO
      ENDDO

!     For calculation of Legendre-polynomials.
!     Calculate start and end of latitude range on northern hemisphere
!     for which each A-set is responsible

      DO JA=1,NPROCA
        NLATLS(JA) = 999
        NLATLE(JA) = -1
      ENDDO

      ILATPP = NDGNH/NPROCA
      IRESTL  = NDGNH-NPROCA*ILATPP
      DO JA=1,NPROCA
        IF (JA.GT.IRESTL) THEN
          NLATLS(JA) = IRESTL*(ILATPP+1)+(JA-IRESTL-1)*ILATPP+1
          NLATLE(JA) = NLATLS(JA)+ILATPP-1
        ELSE
          NLATLS(JA) = (JA-1)*(ILATPP+1)+1
          NLATLE(JA) = NLATLS(JA)+ILATPP
        ENDIF
      ENDDO

      IF( NPHASE.GT.1 )THEN
        NPROCNPH=NPROCA
      ELSE
        NPROCNPH=1
      ENDIF

      IF (LOUTPUT) THEN
        WRITE(NULOUT,'('' OUTPUT FROM ROUTINE SUMP - PART 1'')')
        WRITE(NULOUT,'('' NPROC     NPRGPNS NPRGPEW NPRTRW  NPRTRV '')')
        WRITE(NULOUT,'(1X,I4,4(1X,I7))')
     &   NPROC,NPRGPNS,NPRGPEW,NPRTRW,NPRTRV
        WRITE(NULOUT,'('' MYPROC MYSETA MYSETB '')')
        WRITE(NULOUT,'(3(1X,I4))') MYPROC, MYSETA, MYSETB
        WRITE(NULOUT,'('' LSPLIT NLAGA NLAGB '')')
        WRITE(NULOUT,'(1X,L4,2(1X,I4))') LSPLIT,NLAGA,NLAGB
        WRITE(NULOUT,'('' NVALAG NCOSTLAG NLAGBDY '')')
        WRITE(NULOUT,'(3(1X,I4))') NVALAG,NCOSTLAG,NLAGBDY
        WRITE(NULOUT,'('' NPHASE LBIDIR '')')
        WRITE(NULOUT,'(1X,I4,1X,L4)') NPHASE, LBIDIR
        WRITE(NULOUT,'('' NUMP NUMTP NUMCP'')')
        WRITE(NULOUT,'(4(1X,I4))') NUMP, NUMTP, NUMCP
        WRITE(NULOUT,'('' NUMPP '')')
        WRITE(NULOUT,'(20(1X,I4))')(NUMPP(JJ),JJ=1,NPROCA)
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
     &             NFRSTLAT,NLSTLAT,NFRSTLOFF,
     &             NPTRFRSTLAT,NPTRLSTLAT,NPTRFLOFF,
     &             NULTPP,NPROCL,NPTRLS,LSPLIT,LSPLITLAT)

!       recalculate in case the distribution of latitudes and levels is
!       different in Fourier space

      ALLOCATE (LLSPLITLAT(NDGL))
      CALL SUMPLAT(IMEDIAP,IRESTM,IDGSA,IDGL,NPRTRNS,MYSETAF,
     &             NFRSTLATF,NLSTLATF,NFRSTLOFFF,
     &             NPTRFRSTLATF,NPTRLSTLATF,NPTRFLOFFF,
     &             NULTPPF,NPROCLF,NPTRLSF,.FALSE.,LLSPLITLAT)
      DEALLOCATE (LLSPLITLAT)

!        number of latitudes owned by each A-set member in Grid-point space
      NDGLL  = NULTPP(MYSETA)
!        number of latitudes owned by each A-set member in Fourier    space
      NDGLLF = NULTPPF(MYSETAF)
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

      IGL = NPTRLS(MYSETA)-NFRSTLAT(MYSETA)
      DO JB=1,NPROCB
        NGPSET(JB) = 0
        DO JGL=IGL+1,NDGLL+IGL
          NGPSET(JB) = NGPSET(JB)+NONL(NPTRFLOFF+JGL,JB)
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

      IF (NPROCA.GT.1) THEN
        CALL SUMPRETR(NPROCA,MYSETA,NPHASE,MYSENDA,MYRECVA)
      ENDIF

!     set up communication structure for global communication

      DO JROC=1,NPROC-1
        MYSENDG(JROC)=MOD(MYPROC+JROC-1,NPROC)+1
        MYRECVG(JROC)=MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
      ENDDO

! Bi-directional transposition. Make sure it is possible to call it.

      IF (LBIDIR) THEN
        IF(MOD(NPROCA,2).EQ.1) THEN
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
          IF (NPROCA.GT.1) CALL SUBIDIR(NPROCA,MYSETA,LOUTPUT,NULOUT,
     &      MYSENDA,MYRECVA)
          IF (NPROC.GT.1) CALL SUBIDIR(NPROC,MYPROC,LOUTPUT,NULOUT,
     &      MYSENDG,MYRECVG)
        ENDIF
      ENDIF

! Reset communication tables to represent the a- and b-set of this PE

      IPROFFSET=(MYSETB-1)*NPROCA
      DO JA=1,NPROCA-1
        MYSENDSETA(JA)=MYSENDA(JA)
        MYRECVSETA(JA)=MYRECVA(JA)
        MYSENDA(JA)=MYSENDA(JA)+IPROFFSET
        MYRECVA(JA)=MYRECVA(JA)+IPROFFSET
      ENDDO

      DO JB=1,NPRTRV-1
        JSEND=MOD(JB-1+MYSETB,NPRTRV)+1
        JRECV=MOD(-JB-1+MYSETB+NPRTRV,NPRTRV)+1
        MYSENDSETB(JB)=JSEND
        MYRECVSETB(JB)=JRECV
        MYSENDB(JB)=MYSETA+(JSEND-1)*NPROCA
        MYRECVB(JB)=MYSETA+(JRECV-1)*NPROCA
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

      NPTRMF(:)=-999
      INUMSVF(:)=0
      IBSET=MIN(NPRTRV,NUMP)
      NPTRMF(1)=1
      NPTRMF(IBSET+1:NPRTRV+1)=NUMP+1
      ISPEC2REM=NSPEC2
      IAVE=(ISPEC2REM-1)/IBSET+1
      DO JMLOC=NUMP,1,-1
        IM=IMYMS(JMLOC)
        INM=2*(NSMAX-IM+1)
        IF (INUMSVF(IBSET).LT.IAVE) THEN
          INUMSVF(IBSET)=INUMSVF(IBSET)+INM
        ELSE
          NPTRMF(IBSET)=JMLOC+1
          ISPEC2REM=ISPEC2REM-INUMSVF(IBSET)
          IBSET=IBSET-1
          IAVE=(ISPEC2REM-1)/IBSET+1
          IF (IBSET.EQ.0) CALL ABOR1('SUMP : IBSET=0 !! ')
          INUMSVF(IBSET)=INUMSVF(IBSET)+INM
        ENDIF
      ENDDO
      NPTRSVF(1)=1
      DO JB=2,NPRTRV+1
        NPTRSVF(JB)=NPTRSVF(JB-1)+INUMSVF(JB-1)
      ENDDO
      DO JB=MIN(NPRTRV,NUMP),2,-1
        IF (NPTRMF(JB).EQ.-999) THEN
          NPTRMF(JB)=NPTRMF(JB+1)
        ENDIF
      ENDDO


      NSPSTAF(:)=-999
      III=1
      DO JMLOC=NPTRMF(MYSETB),NPTRMF(MYSETB+1)-1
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
        MYLEVS(JLEV) = NPTRLL(MYSETB)+JLEV-1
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
        IF (LLVAR) NVMODJBPP = NUMVMOJB(MYSETB)
        NVMODPP = NUMVMO(MYSETB)
      ENDIF


! Define local definitions for this processor set

      NSPEC2V=NPTRSV(MYSETB+1)-NPTRSV(MYSETB)
      NCPEC2V=NPTRCV(MYSETB+1)-NPTRCV(MYSETB)
      NTPEC2V=NPTRTV(MYSETB+1)-NPTRTV(MYSETB)
      NSPEC2VF=NPTRSVF(MYSETB+1)-NPTRSVF(MYSETB)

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

      DO JA=1,NPROCA
        DO JB=1,NPROCB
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

!     * Compute NUMPROCGP if distributed memory: for each model grid point, 
!       processor which treats this point.

      IF (LMESSP.AND.LFPOS) THEN
        IF (NPROCB.EQ.1) THEN
!         check that sum(IGPTOTL) = NGPTOTG
          IGPTOTT = 0
          DO JA=1,NPROCA
            DO JB=1,NPROCB
              IGPTOTT=IGPTOTT + IGPTOTL(JA,JB)
            ENDDO
          ENDDO
          WRITE(NULOUT,*)'SUMP : IGPTOTL = ',IGPTOTL
          IF (IGPTOTT .NE. NGPTOTG) THEN
            WRITE(NULOUT,*)'SUMP : NGPTOTG = ',NGPTOTG
            WRITE(NULOUT,*)'SUMP : IGPTOTT = ',IGPTOTT
            CALL ABOR1('SUMP : IGPTOTT .NE. NGPTOTG ! ')
          ENDIF
!         Optimised initialization of array NUMPROCGP :
          IMIN=1
          DO JA=1,NPROCA
            DO JB=1,NPROCB
              IPROC=(JB-1)*NPROCA + JA
              IMAX=IMIN + IGPTOTL(JA,JB) - 1
              DO KPROC=IMIN,IMAX
                NUMPROCGP(KPROC)=IPROC
              ENDDO
              IMIN=IMAX+1
            ENDDO
          ENDDO
        ELSE      ! NPROCB test
!         General case when NPROCB > 1
          CALL SUPROCGP
        ENDIF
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
        WRITE(NULOUT,'('' OUTPUT FROM ROUTINE SUMP - PART 2'')')
        WRITE(NULOUT,'('' MYMS '')')
        WRITE(NULOUT,'(30(1X,I3))')(MYMS(JJ),JJ=1,NUMP)
        WRITE(NULOUT,'('' NALLMS '')')
        WRITE(NULOUT,'(30(1X,I3))')(NALLMS(JJ),JJ=1,NSMAX+1)
        WRITE(NULOUT,'('' NPTRMS '')')
        WRITE(NULOUT,'(20(1X,I4))')(NPTRMS(JJ),JJ=1,NPROCA)
        WRITE(NULOUT,'('' NPOSSP '')')
        WRITE(NULOUT,'(20(1X,I4))')(NPOSSP(JJ),JJ=1,NPROCA)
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
        WRITE(NULOUT,'(20(1X,I4))')(NLATLS(JJ),JJ=1,NPROCA)
        WRITE(NULOUT,'('' NLATLE '')')
        WRITE(NULOUT,'(20(1X,I4))')(NLATLE(JJ),JJ=1,NPROCA)
        WRITE(NULOUT,'('' NDGLL,NDGSAL,NDGENL '')')
        WRITE(NULOUT,'(1X,3I4)') NDGLL, NDGSAL, NDGENL
        WRITE(NULOUT,'('' NDGLG,NDGSAG,NDGENG '')')
        WRITE(NULOUT,'(1X,3I4)') NDGLG, NDGSAG, NDGENG
        WRITE(NULOUT,'('' MYFRSTACTLAT, MYLSTACTLAT '')')
        WRITE(NULOUT,'(1X,2I4)') MYFRSTACTLAT, MYLSTACTLAT
        WRITE(NULOUT,'('' NPTRLS '')')
        WRITE(NULOUT,'(20(1X,I4))')(NPTRLS(JJ),JJ=1,NPROCA)
        WRITE(NULOUT,'('' NGPBLKS ='',I8)') NGPBLKS
        IF (NPROCA.GT.1) THEN
          WRITE(NULOUT,'('' MYSENDA '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYSENDA(JJ),JJ=1,NPROCA-1)
          WRITE(NULOUT,'('' MYRECVA '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYRECVA(JJ),JJ=1,NPROCA-1)
          WRITE(NULOUT,'('' MYSENDSETA '')')
          WRITE(NULOUT,'(20(1X,I4))')(MYSENDSETA(JJ),JJ=1,NPROCA-1)
          WRITE(NULOUT,'('' MYRECVSETA '')')
          WRITE(NULOUT,'(20(1X,I4))')(MYRECVSETA(JJ),JJ=1,NPROCA-1)
          WRITE(NULOUT,'('' MYMSGS '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYMSGS(JJ),JJ=1,NPROCA-1)
        ENDIF
        IF (NPRTRV.GT.1) THEN
          WRITE(NULOUT,'('' MYSENDB '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYSENDB(JJ),JJ=1,NPRTRV-1)
          WRITE(NULOUT,'('' MYRECVB '')')
          WRITE(NULOUT,'(20(1X,I4))') (MYRECVB(JJ),JJ=1,NPRTRV-1)
          WRITE(NULOUT,'('' MYSENDSETB '')')
          WRITE(NULOUT,'(20(1X,I4))')(MYSENDSETB(JJ),JJ=1,NPRTRV-1)
          WRITE(NULOUT,'('' MYRECVSETB '')')
          WRITE(NULOUT,'(20(1X,I4))')(MYRECVSETB(JJ),JJ=1,NPRTRV-1)
        ENDIF
        WRITE(NULOUT,'('' MYSENDG '')')
        WRITE(NULOUT,'(20(1X,I4))') (MYSENDG(JJ),JJ=1,NPROC-1)
        WRITE(NULOUT,'('' MYRECVG '')')
        WRITE(NULOUT,'(20(1X,I4))') (MYRECVG(JJ),JJ=1,NPROC-1)
        WRITE(NULOUT,'('' NGPSET '')')
        WRITE(NULOUT,'(16(1X,I6))') (NGPSET(JJ),JJ=1,NPROCB)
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
     &   NSPSTAF(MYMS(JMLOC)),JMLOC=NPTRMF(MYSETB),NPTRMF(MYSETB+1)-1)
        WRITE(NULOUT,'('' MYLEVS '')')
        WRITE(NULOUT,'(20(1X,I4))') (MYLEVS(JJ),JJ=1,NFLEVL)
        WRITE(NULOUT,'('' NUMLL '')')
        WRITE(NULOUT,'(20(1X,I4))')(NUMLL(JJ),JJ=1,NPRTRV)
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
