SUBROUTINE SUEMP

!**** *SUEMP * - Routine to initialize parallel environment

!     Purpose.
!     --------
!           Initialize yommp common block variables

!**   Interface.
!     ----------
!        *CALL* *SUEMP *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        METEO-FRANCE Research Department documentation of the ALADIN

!     Author.
!     -------
!      MPP Group *METEO-FRANCE*
!      Original : 95-12-01

!     Modifications.
!     --------------
!      A. Bogatchev : 03-04-15 B-level paralelization after G.R.
!      C. Fischer:03-04-01 Update Setup spectral fields for aladin variables
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 04-08-05 use YEMDIM instead of calling ellips
!      O.Spaniel     Oct-2004 phasing for AL29
!      20-Feb-2005 J. Vivoda  GWADV scheme for PC_FULL (d3,d4)
!      A.Bogatchev: May-2005 rm lsprt from call setup_spec
!      A.Bogatchev: Oct-2006  Generalized IO scheme
!      K. Yessad 07-03-2007: Remove useless (gw)_surf interpol. in NH+LGWADV.
!      Y. Seity 05-04-2009 : Bf for B-level parallelisation
!      K. Yessad (Jan 2010): remove useless variables.
!      I. Santos, I. Martinez Mar-2010 : Elliptic truncation settings
!      A. Bogatchev Sep - 2010 Phasing CY37
!      K. Yessad (Jan 2011): remove NPROMT.
!      F. Vana  14-Mar-2011: NPROMA optimization (fixed and extended)
!      O.Riviere Mars 2011- Add missing call to ini_iostream for LAM
!      B. Bochenek (Apr 2012): call for SUOPTPROMA, cleaning
!      (Aug 2012): removal of NMI, CY38R2 modifications.
!      R. El Khatib LEQ_REGION ignored (always .F.)
!      A. Mary (Mar 2013) : Move YEMLAP initializations to SUELAP
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                              and renamed namelists and functions
!      K. Yessad (July 2013): minor modifications in printings (printing and setup in the same routine).
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      P. Marguinaud (Oct 2014) : Initialize NPSURF to zero
!     End Modifications
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : LOUTPUT, NPRTRW, MYSETW, NPRTRNS, NPRTRV, MYSETV, &
 & MY_REGION_NS, MY_REGION_EW, N_REGIONS_NS, N_REGIONS_EW
USE YOMMP    , ONLY : YRMP
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGEM   , ONLY : YRGEM
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMCT0   , ONLY : LNHDYN, NPRINTLEV, LWRTCFOU, LELAM, NCONF
USE YOMDYNA  , ONLY : LNHX
USE YOMGRIB  , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP, NGRBZ, &
                    & NGRBCLWC, NGRBCIWC, NGRB118, NGRB119
!$ USE OML_MOD   , ONLY : OML_MAX_THREADS
USE IOSTREAM_MIX , ONLY : INI_IOSTREAM
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SETUP_SPEC
USE YEMDIM   , ONLY : YREDIM

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: I, IAVE, IBSET, IENDL, IGL, III, IITER, &
 & ILBEG, ILEND, ILEV, IM, INM, INSEF, IPRUSED, &
 & IRESTF, ISPEC2REM, ISTAL, JB, JGL, JJ, JL, JLEV, JLT, JMLOC, &
 & ILEVPP, IREST, JROCB
LOGICAL :: LLBAL
INTEGER(KIND=JPIM) :: IGLOBAL(YRDIM%NDLON,YRDIM%NDGLG)
INTEGER(KIND=JPIM) :: IMYMS(YRDIM%NMSMAX+1)
INTEGER(KIND=JPIM) :: INUMSVF(NPRTRV+1)
INTEGER(KIND=JPIM) :: IULTPP(NPRTRNS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "etrans_inq.h"

#include "abor1.intfb.h"
#include "sualmp1.intfb.h"
#include "sualmp2.intfb.h"
#include "suempvar.intfb.h"
#include "suezone.intfb.h"
#include "suoptproma.intfb.h"

!     ------------------------------------------------------------------


!     ------------------------------------------------------------------

!*       0.    Preliminary calculations and allocations
!              (identical to content of SUMP).

IF (LHOOK) CALL DR_HOOK('SUEMP',0,ZHOOK_HANDLE)
! * Allocate  arrays used in this routine

CALL SUALMP1

ASSOCIATE( &
 & NISNAX=>YREDIM%NISNAX, &
 & NFLEVLMX=>YRDIMV%NFLEVLMX, NFLEVL=>YRDIMV%NFLEVL, NFLEVG=>YRDIMV%NFLEVG, &
 & NFLSUR=>YRDIMV%NFLSUR, &
 & NDGUXL=>YRDIM%NDGUXL, NDGUNL=>YRDIM%NDGUNL, NDGLG=>YRDIM%NDGLG, &
 & NSMAX=>YRDIM%NSMAX, NDGLL=>YRDIM%NDGLL, NSPEC2=>YRDIM%NSPEC2, &
 & NMSMAX=>YRDIM%NMSMAX, NDGUXG=>YRDIM%NDGUXG, NUMCP=>YRDIM%NUMCP, &
 & NSPEC2MX=>YRDIM%NSPEC2MX, NDGENL=>YRDIM%NDGENL, NPROMA=>YRDIM%NPROMA, &
 & NGPBLKS=>YRDIM%NGPBLKS, NUMP=>YRDIM%NUMP, NSPEC=>YRDIM%NSPEC, &
 & NDLON=>YRDIM%NDLON, NDGSAL=>YRDIM%NDGSAL, &
 & NPTRFLOFF=>YRMP%NPTRFLOFF, NSPSTAF=>YRMP%NSPSTAF, NBSETLEV=>YRMP%NBSETLEV, &
 & NBSETSP=>YRMP%NBSETSP, NPTRFRSTLAT=>YRMP%NPTRFRSTLAT, NPTRLAT=>YRMP%NPTRLAT, &
 & NPSURF=>YRMP%NPSURF, NSPEC2VF=>YRMP%NSPEC2VF, NPTRLL=>YRMP%NPTRLL, &
 & MYFRSTACTLAT=>YRMP%MYFRSTACTLAT, NPTRSV=>YRMP%NPTRSV, &
 & NPTRLSTLAT=>YRMP%NPTRLSTLAT, NONL=>YRMP%NONL, NUMLL=>YRMP%NUMLL, &
 & NFRSTLOFF=>YRMP%NFRSTLOFF, NDIM0G=>YRMP%NDIM0G, NSTA=>YRMP%NSTA, &
 & NPTRLS=>YRMP%NPTRLS, NFRSTLAT=>YRMP%NFRSTLAT, NSPEC2V=>YRMP%NSPEC2V, &
 & NPROCM=>YRMP%NPROCM, LSPLITLAT=>YRMP%LSPLITLAT, NPOSSP=>YRMP%NPOSSP, &
 & NPSP=>YRMP%NPSP, NPTRSVF=>YRMP%NPTRSVF, NPTRMF=>YRMP%NPTRMF, &
 & NSPEC2V_NH=>YRMP%NSPEC2V_NH, NALLMS=>YRMP%NALLMS, &
 & MYLSTACTLAT=>YRMP%MYLSTACTLAT, NSPEC2V_NHX=>YRMP%NSPEC2V_NHX, &
 & NLSTLAT=>YRMP%NLSTLAT, NPTRMS=>YRMP%NPTRMS, NUMPP=>YRMP%NUMPP, &
 & MYLEVS=>YRMP%MYLEVS, MYLATS=>YRMP%MYLATS, NGLOBALINDEX=>YRMP%NGLOBALINDEX, &
 & NGPTOTG=>YRGEM%NGPTOTG, NGPTOTL=>YRGEM%NGPTOTL, NGPTOT=>YRGEM%NGPTOT, &
 & NLOENG=>YRGEM%NLOENG, NGPTOTMX=>YRGEM%NGPTOTMX)

! * Determine number of local levels for Fourier and Legendre calculations
!   This is based on the supplied NFLEVG and NPRTRV

IPRUSED=MIN(NFLEVG+1,NPRTRV)
ILEVPP=NFLEVG/NPRTRV
IREST=NFLEVG-ILEVPP*NPRTRV

DO JROCB=1,NPRTRV
  IF(JROCB <= IREST) THEN
   NUMLL(JROCB)=ILEVPP+1
  ELSE
   NUMLL(JROCB)=ILEVPP
  ENDIF
ENDDO
NUMLL(IPRUSED+1:NPRTRV+1)=0

!     Define local definitions for this processor set

NFLEVL=NUMLL(MYSETV)
NFLEVLMX=NUMLL(1)

NPSURF=0
NPSURF(IPRUSED)=1
NPSP=NPSURF(MYSETV)
NFLSUR=NFLEVL

!     Some printings

WRITE(NULOUT,'('' NUMBER OF LEVELS '')')
WRITE(UNIT=NULOUT,FMT='('' NFLEVL ='',I6,'' NPSP='',I6,'' NFLSUR ='',I6)')&
 & NFLEVL,NPSP,NFLSUR
WRITE(NULOUT,'('' NPSURF '')')
WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(NPSURF(JJ),JJ=1,NPRTRV)

! ------------------------------------------------------------------

!*       1.    Initialize partitioning of wave numbers to PEs
!              ----------------------------------------------
CALL ETRANS_INQ(KUMPP=YRMP%NUMPP,KPOSSP=NPOSSP,KPTRMS=NPTRMS,&
 & KALLMS=NALLMS,KDIM0G=NDIM0G,KMYMS=IMYMS,&
 & KSPEC=NSPEC,KSPEC2=NSPEC2,KSPEC2MX=NSPEC2MX,KNUMP=NUMP,&
 & KPROCM=NPROCM)  

NUMCP = NUMP
! Retrieve distribution of latitude related data structures (grid-point space)

CALL ETRANS_INQ(KFRSTLAT=YRMP%NFRSTLAT,KLSTLAT=NLSTLAT,KFRSTLOFF=NFRSTLOFF,&
 & KPTRLAT=NPTRLAT,KPTRFRSTLAT=NPTRFRSTLAT,KPTRLSTLAT=NPTRLSTLAT,&
 & KPTRFLOFF=NPTRFLOFF,KONL=NONL(1:,:),KSTA=NSTA(1:,:),LDSPLITLAT=LSPLITLAT,&
 & KGPTOT=NGPTOT,KGPTOTG=NGPTOTG,KGPTOTMX=NGPTOTMX,KGPTOTL=NGPTOTL)  

! Fourier space (this should not really have to be known within the IFS)

CALL ETRANS_INQ(KULTPP=IULTPP,KPTRLS=NPTRLS)

IF (LOUTPUT) THEN
  WRITE(NULOUT,'(/'' OUTPUT FROM ROUTINE SUEMP - PART 1:''/)')
  WRITE(NULOUT,'('' NUMP NUMCP'')')
  WRITE(NULOUT,'(4(1X,I4))') NUMP, NUMCP
  WRITE(NULOUT,'('' NUMPP '')')
  WRITE(NULOUT,'(20(1X,I4))')(NUMPP(JJ),JJ=1,NPRTRW)
!$ WRITE(NULOUT,*) "NUMBER OF THREADS",OML_MAX_THREADS()
  IF (NPRINTLEV >= 1) THEN
    WRITE(NULOUT,'('' NPROCM '')')
    WRITE(NULOUT,'(20(1X,I4))')(NPROCM(JJ),JJ=0,NSMAX)
  ENDIF
ENDIF

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' NFRSTLAT '')')
  WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NFRSTLAT(1:N_REGIONS_NS)
  WRITE(UNIT=NULOUT,FMT='('' NLSTLAT '')')
  WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NLSTLAT(1:N_REGIONS_NS)
  WRITE(UNIT=NULOUT,FMT='('' NFRSTLOFF  NPTRFLOFF '')')
  WRITE(UNIT=NULOUT,FMT='(2(1X,I6))') NFRSTLOFF, NPTRFLOFF
  WRITE(UNIT=NULOUT,FMT='('' NPTRLAT '')')
  WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NPTRLAT(1:NDGLG)
  WRITE(UNIT=NULOUT,FMT='('' LSPLITLAT '')')
  WRITE(UNIT=NULOUT,FMT='(50(1X,L1))') LSPLITLAT(1:NDGLG)
  WRITE(UNIT=NULOUT,FMT='('' NPTRFRSTLAT '')')
  WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NPTRFRSTLAT(1:N_REGIONS_NS)
  WRITE(UNIT=NULOUT,FMT='('' NPTRLSTLAT '')')
  WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') NPTRLSTLAT(1:N_REGIONS_NS)
  WRITE(UNIT=NULOUT,FMT='(/)')
ENDIF

! Number of latitudes owned by each A-set member in Fourier space
! SUEZONE computes NDLUNL, NDLUXL, NGPTOT_CAP
NDGLL  = IULTPP(MYSETW)
NDGSAL = 1
NDGENL = NLSTLAT(MY_REGION_NS)-NFRSTLOFF

IF (NLSTLAT(MY_REGION_NS) <= NDGUXG) THEN
  NDGUXL=NDGENL
  NDGUNL  = 1
ELSE
  NDGUXL=NDGUXG-NFRSTLOFF
  NDGUNL  = 1
ENDIF
CALL SUEZONE

! Compute first and last actual latitudes of local processor (grid-point)

MYFRSTACTLAT = NFRSTLAT(MY_REGION_NS)
MYLSTACTLAT  = NLSTLAT (MY_REGION_NS)
ILBEG=NFRSTLAT(MY_REGION_NS)-NFRSTLOFF
ILEND=NLSTLAT (MY_REGION_NS)-NFRSTLOFF

DO JGL=ILBEG,ILEND
  IF (NONL(NPTRFLOFF+JGL,MY_REGION_EW) == 0) THEN
    MYFRSTACTLAT = MYFRSTACTLAT+1
  ELSE
    EXIT
  ENDIF
ENDDO

DO JGL=ILEND,ILBEG,-1
  IF (NONL(NPTRFLOFF+JGL,MY_REGION_EW) == 0) THEN
    MYLSTACTLAT = MYLSTACTLAT-1
  ELSE
    EXIT
  ENDIF
ENDDO

!     Same partitioning but for total efficient wavenumbers (sets-up YEMMP).
!     - only for 3d-var calculations -

IF (NCONF==131) CALL SUEMPVAR

! Code that handles control of 3D-transposition

!  Partitioning of spectral coefficients in semi-implicit calculations
!  Be careful : NSPEC2 varies between A-processor sets, so NPTRSV()
!  differs on different A-processor sets.

INSEF=NSPEC2/(4*NPRTRV)
INSEF=4*INSEF
IRESTF=NSPEC2-INSEF*NPRTRV
NPTRSV(1)=1
DO JB=2,NPRTRV+1
  IF(JB-1 <= IRESTF/4) THEN
    NPTRSV(JB)=NPTRSV(JB-1)+INSEF+4
  ELSE
    NPTRSV(JB)=NPTRSV(JB-1)+INSEF
  ENDIF
ENDDO


!  Partitioning of spectral coefficients in semi-implicit calculations
!  for the case where complete m-columns are required.

IITER=0
DO
  IBSET=MIN(NPRTRV,NUMP)
  LLBAL=IITER /= 0
  ! At the first iteration NPTRMF is not yet initialized => the test is irrelevent
  IF (LLBAL) THEN
    DO JB=MIN(NPRTRV,2),IBSET
      IF( NPTRMF(JB) == -999 ) LLBAL=.FALSE.
    ENDDO
  ENDIF
  IF( LLBAL ) EXIT
  IITER=IITER+1
  NPTRMF(:)=-999
  INUMSVF(:)=0
  NPTRMF(1)=1
  NPTRMF(IBSET+1:NPRTRV+1)=NUMP+1
  IF(NUMP>0)THEN
    ISPEC2REM=NSPEC2
    IAVE=(ISPEC2REM-1)/IBSET+1-IITER
    DO JMLOC=NUMP,1,-1
      IM=IMYMS(JMLOC)
      INM=4*(NISNAX(IM)+1)
      IF (INUMSVF(IBSET) < IAVE) THEN
        INUMSVF(IBSET)=INUMSVF(IBSET)+INM
      ELSE
        NPTRMF(IBSET)=JMLOC+1
        ISPEC2REM=ISPEC2REM-INUMSVF(IBSET)
        IBSET=IBSET-1
        IF (IBSET == 0) THEN
          CALL ABOR1('SUEMP : PROBLEM PARTITIONING SPECTRAL SPACE')
        ENDIF
        IAVE=(ISPEC2REM-1)/IBSET+1-IITER
        INUMSVF(IBSET)=INUMSVF(IBSET)+INM
      ENDIF
    ENDDO
  ENDIF
ENDDO

NPTRSVF(1)=1
DO JB=2,NPRTRV+1
  NPTRSVF(JB)=NPTRSVF(JB-1)+INUMSVF(JB-1)
ENDDO

NSPSTAF(:)=-999
III=1
DO JMLOC=NPTRMF(MYSETV),NPTRMF(MYSETV+1)-1
  NSPSTAF(IMYMS(JMLOC))=III
  III=III+4*(NISNAX(IMYMS(JMLOC))+1)
ENDDO

IPRUSED=MIN(NFLEVG+1,NPRTRV)
NPTRLL(1)=1
DO JB=2,IPRUSED+1
  NPTRLL(JB)=NPTRLL(JB-1)+YRMP%NUMLL(JB-1)
ENDDO

NBSETSP = IPRUSED

ILEV = 0
DO JB=1,NPRTRV
  DO JLEV=1,YRMP%NUMLL(JB)
    ILEV = ILEV + 1
    NBSETLEV(ILEV) = JB
  ENDDO
ENDDO

! Directly taken from sump.F90: may not work properly...
CALL INI_IOSTREAM(KBSETSP=NBSETSP,KBSETLEV=NBSETLEV,KFLEVG=NFLEVG,KSMAX=NSMAX,KDGLG=NDGLG,&
 & KLOENG=NLOENG(1:NDGLG))

! Define local definitions for this processor set

NSPEC2V=NPTRSV(MYSETV+1)-NPTRSV(MYSETV)
NSPEC2VF=NPTRSVF(MYSETV+1)-NPTRSVF(MYSETV)
IF (LNHDYN) THEN
  NSPEC2V_NH=MAX(NSPEC2V,NSPEC2VF)
ELSE
  NSPEC2V_NH=0
ENDIF
IF (LNHX) THEN
  NSPEC2V_NHX=MAX(NSPEC2V,NSPEC2VF)
ELSE
  NSPEC2V_NHX=0
ENDIF

!     Set up NPROM* variables, moved from SUDIM2 
!     NPROMA optimization
WRITE(NULOUT,*) '------ Set up NPROM* --------'
CALL SUOPTPROMA

!  Calculate number of NPROMA-blocks of grid point data

NGPBLKS=(NGPTOT-1)/NPROMA+1

! * Test that NPROMA=NGPTOTMX when using option LWRTCFOU with DM.
IF (LWRTCFOU.AND.(NPROMA /= NGPTOTMX)) THEN
  WRITE(NULERR,'(1X,A,A)') ' SUEMP: when LWRTCFOU=T ',&
   & ' NPROMA must be equal to NGPTOTMX.'  
  WRITE(NULERR,'(1X,A,I7)') '       Relaunch job with NPROMA=',NGPTOTMX
  CALL ABOR1(' SUEMP: ABOR1 CALLED')
ENDIF

!  Allocate more pointer arrays that depend on distributed dimensions

CALL SUALMP2

DO JLEV=1,NFLEVL
  YRMP%MYLEVS(JLEV) = NPTRLL(MYSETV)+JLEV-1
ENDDO

!  Setup distributed spectral field type

CALL SETUP_SPEC(NPRTRV,NPRTRW,MYSETV,MYSETW,NFLEVL,NFLEVG,NUMCP,IMYMS, &
 & NSMAX,NMSMAX,NALLMS,NPTRMS,YRMP%NUMLL,NPTRLL,NPSURF,LELAM, &
 & NULOUT,NGRBVO,NGRBD,NGRBT,NGRBQ,NGRBO3,NGRBLNSP,NGRBZ, &
 & NGRBCLWC, NGRBCIWC, NGRB118, NGRB119, -99)

! Mapping between physical latitude number and local latitude number

ISTAL=NDGSAL
IENDL=NDGENL
DO JLT=ISTAL,IENDL
  YRMP%MYLATS(JLT) = NFRSTLAT(MY_REGION_NS)+JLT-NDGSAL
ENDDO

! Mapping of local grid points to global grid points for debugging

I=0
IGLOBAL(:,:)=0
DO JGL=1,NDGLG
  DO JL=1,NLOENG(JGL)
    I=I+1
    IGLOBAL(JL,JGL) = I
  ENDDO
ENDDO
I=0
DO JGL=NFRSTLAT(MY_REGION_NS),NLSTLAT(MY_REGION_NS)
  IGL = NPTRFRSTLAT(MY_REGION_NS)+JGL-NFRSTLAT(MY_REGION_NS)
  DO JL=NSTA(IGL,MY_REGION_EW),NSTA(IGL,MY_REGION_EW)+NONL(IGL,MY_REGION_EW)-1
    I=I+1
    IF( IGLOBAL(JL,JGL) == 0 )THEN
      CALL ABOR1('SUEMP: INTERNAL ERROR, INVALID GLOBAL INDEX')
    ENDIF
    YRMP%NGLOBALINDEX(I)=IGLOBAL(JL,JGL)
  ENDDO
ENDDO


IF (LOUTPUT) THEN
  WRITE(NULOUT,'(/'' OUTPUT FROM ROUTINE SUEMP - PART 2:''/)')
  WRITE(NULOUT,'('' NGPBLKS ='',I8)') NGPBLKS
  WRITE(UNIT=NULOUT,FMT='('' NGPTOT NGPTOTMX NGPTOTG '')')
  WRITE(UNIT=NULOUT,FMT='(3(1X,I7))') NGPTOT, NGPTOTMX, NGPTOTG
ENDIF
IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,'(/'' OUTPUT FROM ROUTINE SUEMP - PART 2:''/)')
  WRITE(NULOUT,'('' NALLMS '')')
  WRITE(NULOUT,'(30(1X,I3))')(NALLMS(JJ),JJ=1,NSMAX+1)
  WRITE(NULOUT,'('' NPTRMS '')')
  WRITE(NULOUT,'(20(1X,I4))')(NPTRMS(JJ),JJ=1,NPRTRW)
  WRITE(NULOUT,'('' NPOSSP '')')
  WRITE(NULOUT,'(20(1X,I8))')(NPOSSP(JJ),JJ=1,NPRTRW)
  WRITE(NULOUT,'('' NDIM0G '')')
  WRITE(NULOUT,'(16(1X,I6))')(NDIM0G(JJ),JJ=0,NMSMAX)
  WRITE(NULOUT,'('' NSPEC, NSPEC2, NSPEC2MX, NSPEC2V, NSPEC2VF'')')
  WRITE(NULOUT,'(5(1X,I6))')NSPEC, NSPEC2, NSPEC2MX, NSPEC2V,NSPEC2VF
  WRITE(NULOUT,*) ' NSPEC2V_NH = ',NSPEC2V_NH
  WRITE(NULOUT,*) ' NSPEC2V_NHX = ',NSPEC2V_NHX
  WRITE(NULOUT,'('' NDGLL,NDGSAL,NDGENL '')')
  WRITE(NULOUT,'(1X,3I6)') NDGLL, NDGSAL, NDGENL
  WRITE(NULOUT,'('' MYFRSTACTLAT, MYLSTACTLAT '')')
  WRITE(NULOUT,'(1X,2I6)') MYFRSTACTLAT, MYLSTACTLAT
  WRITE(NULOUT,'('' NPTRLS '')')
  WRITE(NULOUT,'(20(1X,I4))')(NPTRLS(JJ),JJ=1,NPRTRW)

  WRITE(NULOUT,'('' NPTRSV '')')
  WRITE(NULOUT,'(16(1X,I6))')(NPTRSV(JJ),JJ=1,NPRTRV+1)
  WRITE(NULOUT,'('' NPTRSVF '')')
  WRITE(NULOUT,'(16(1X,I6))')(NPTRSVF(JJ),JJ=1,NPRTRV+1)
  WRITE(NULOUT,'('' NPTRMF '')')
  WRITE(NULOUT,'(16(1X,I6))')(NPTRMF(JJ),JJ=1,NPRTRV+1)
  WRITE(NULOUT,'('' MYLEVS '')')
  WRITE(NULOUT,'(20(1X,I4))') (YRMP%MYLEVS(JJ),JJ=1,NFLEVL)
  WRITE(NULOUT,'('' NUMLL '')')
  WRITE(NULOUT,'(20(1X,I10))')(NUMLL(JJ),JJ=1,NPRTRV+1)
  WRITE(NULOUT,'('' NPTRLL '')')
  WRITE(NULOUT,'(20(1X,I4))')(NPTRLL(JJ),JJ=1,NPRTRV+1)
  WRITE(NULOUT,'('' NBSETLEV '')')
  WRITE(NULOUT,'(20(1X,I4))')(NBSETLEV(JJ),JJ=1,NFLEVG)
  WRITE(NULOUT,'('' MYLATS '')')
  WRITE(NULOUT,'(20(1X,I4))') (YRMP%MYLATS(JJ),JJ=ISTAL,IENDL)
ENDIF

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     -----------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('SUEMP',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUEMP
