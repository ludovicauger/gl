subroutine sumpini

!**** *sumpini*   - Determine if distributed or shared memory version is used

!     Purpose.
!     --------
!           Read in NAMPAR namelist

!**   Interface.
!     ----------
!        *call* *sumpini

!        explicit arguments : 
!        --------------------

!        implicit arguments :
!        --------------------

!     method.
!     -------
!        see documentation

!     externals.
!     ----------

!     reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     author.
!     -------
!      MPP Group *ECMWF*
!      original : 95-10-01

! Modifications
! -------------
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   Modified 02-09-06 by C. Moussy    :LTENC    ,LALLTC   ,RTENC 
!   Modified 02-05-21 by Y.Tremolet: Added MPI groups
!   Modified 03-01-23 by R. El Khatib : Fix for LMPOFF
!   Modified 03-01-03 by J.Hague: Added MASS VF Option (N_VMASS)
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!   Dec-2003 K. Yessad  remove NOPGMR
!   09-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP, LVSLWBC)
!   15-Mar-2005 R. El Khatib setup N_VMASS moved to SUJFH
!   Modified 04-11-25 by Y. Seity Add LAROME
!   Modified 05-05-17 by A. Alias Add NFRCORM
!   Modified 06-06-06 M. Ko"hler   Single Column Model option (LSCMEC) 
!   Modified 01-11-07 G.Mozdzynski Use NSPECRESMIN to control max value of NPRTRW
!   R. El Khatin  11-May-2007 LIMP_NOOLAP=.T. as default
!   R. El Khatib 27-Apr-2007   LIMP_NOOLAP=.F. if no message passing
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   A. Alias (Aug 2009): Change NSHISTS to NSFXHISTS and add NFRSFXHIS, LCALLSFX added
!   S. Saarinen, CSC (Oct 2009) : Added llinfo
!   K. Yessad (Jan 2010): remove useless variables.
!   K. Yessad (Sep 2010): organigramme simplification.
!   K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!   A. Alias (Feb 2011): LSFXLSM added
!   R. El Khatib 10-Aug-2011 LIOLEVG management
!   D. Degrauwe  (Feb 2012): LARPEGEF_WRGP_HIST added
!   R. El Khatib : 01-Mar-2012 (LFPOS,LFPSPEC) => NFPOS
!   R. El Khatib 22-Mar-2012 Fix uninitialized variables
!   P. Marguinaud: 11-Sep-2012 : More namelist parameters
!   P. Marguinaud: 15-May-2013 : Remove LARPEGEF_WRGP_HIST
!   P. Marguinaud: 10-Oct-2013 : Add NHISTSMIN, NSFXHISTSMIN, NPOSTSMIN namelist
!   parameters
! End Modifications
!------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMLUN   , ONLY : NULNAM
USE YOMCT0   , ONLY : NPOSTS   ,NHISTS   ,NPISPS   ,NGDITS   ,NSDITS   , &
 &                    NDHFGTS  ,NDHFZTS  ,NDHFDTS  ,NDHPTS   ,NMASSCONS, &
 &                    CNMEXP   ,CFCLASS  ,CTYPE    ,CNPPATH  ,CFDIRLST , &
 &                    CFPNCF , &
 &                    NCONF    ,NSTOP    ,N2DINI   ,NSPPR    ,NFRPOS   , &
 &                    NFRSFXHIS, &
 &                    NFRISP   ,NFRHIS   ,N3DINI   ,NFRGDI   ,NFRSDI   , &
 &                    NCNTVAR  ,NFRDHFG  ,NFRDHFZ  ,NFRDHFD  ,NFRDHP   , &
 &                    NFRCO    ,NPROC    ,NOUTPUT  ,NPRINTLEV,           &
 &                    NFRMASSCON         ,NPRGPNS  ,NPRGPEW  ,NPRTRW   , &
 &                    NSPECRESMIN        , &
 &                    NPRTRNS  ,NPRTRV   ,NPRTRN   ,LGRBOP   , &
 &                    LARPEGEF ,LSMSSIG  ,LSLAG    ,LTWOTL   , &
 &                    LARPEGEF_TRAJHR    ,LARPEGEF_TRAJBG,LVFE_REGETA  , &
 &                    LFDBOP   ,NFPOS    ,LREGETA  ,LSPRT    ,LNHDYN   , &
 &                    LOLDPP   ,LGUESS   ,LOBS     ,LOBSC1   ,LSIMOB   , &
 &                    LELAM    ,LRPLANE  ,LFBDAP   ,LMPOFF   ,LBACKG   , &
 &                    LSCREEN  ,LREFOUT  ,LRUBC    ,LRFRIC   ,LMPDIAG  , &
 &                    L_SCREEN_CALL, L_SPLIT_SCREEN,LINFLAT  ,LINFLP9  , &
 &                    LMONITORING                                      , &
 &                    LINFLF1  ,LALLOPR  ,LNOBGON  ,LREFGEN  ,LRETCFOU , &
 &                    LWRTCFOU ,LRFOUTCNORM        ,LRGPTCNORM         , &
 &                    LVERCOR  ,LPC_NESC ,LPC_FULL ,LPC_CHEAP, &
 &                    LPC_NESCT,NINTERPTRAJ,NINTERPINCR, LSCREEN_OPENMP, &
 &                    LAROME   ,NFRCORM, LSFORC, LSFORCS, LSCMEC, LCOUPLO4, LSPBSBAL, &
 &                    NSFXHISTS,LARPEGEF_RDGP_INIT,LARPEGEF_RDGP_TRAJHR, &
 &                    LARPEGEF_RDGP_TRAJBG,LCALLSFX,LSFXLSM  ,LECMWF, CMETER, CEVENT, &
 &                    LIOLEVG,LMSGINIT, &
 &                    LWRSPECA_GP,LSUSPECA_GP,LWRSPECA_GP_UV,LSUSPECA_GP_UV, &
 &                    NHISTSMIN, NSFXHISTSMIN, NPOSTSMIN
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMIOPNH , ONLY : LTRAJNH
USE YOMMP0   , ONLY : MYPROC   ,NPRCIDS  ,MP_TYPE  ,MBX_SIZE ,LEQ_REGIONS, &
 & MYSETA   ,MYSETB   ,MYSETV   ,MYSETW   ,MYSETM   ,MYSETN
USE YOMMPI   , ONLY : MINTET   ,MREALT
USE YOMSLPHY , ONLY : LSLPHY
USE YOMSLREP , ONLY : LSLADREP ,LVECADIN
USE YOMOPH   , ONLY : CFPATH      !cvj otherwise ca chie dans namct0
USE YOMPLDSW , ONLY : LOPT_SCALAR  ,LOPT_RS6K
USE YOMTAG   , ONLY : MT_DISTRIBUTED_VECTOR
USE MPL_MODULE, ONLY : MPL_BUFFER_METHOD ,MPL_INIT ,MPL_MYRANK ,&
 &  MPL_GROUPS_CREATE ,JP_BLOCKING_STANDARD
USE DISTRIBUTED_VECTORS_MIX, ONLY : SETUP_DISTVEC
USE OML_MOD, ONLY : OML_MAX_THREADS

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDV_CHUNK_SIZE, isqr, ja, ib, iprtrv, jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

! - the following ones are normally in different modules.
!   (why not "use" the corresponding module???)
INTEGER(KIND=JPIM) :: NTRACE_STATS
INTEGER(KIND=JPIM) :: NSTATS_MEM
INTEGER(KIND=JPIM) :: NPRNT_STATS
LOGICAL :: LSTATS_MEM,LSTATS_ALLOC
LOGICAL :: LSTATS,LSTATSCPU,LSYNCSTATS,LDETAILED_STATS,LXML_STATS,LLTRACE_STATS
LOGICAL :: LLSTATS_OMP, LLSTATS_COMMS,LBARRIER_STATS,LBARRIER_STATS2
logical :: llinfo


!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gstats_label_ifs.intfb.h"
#include "posnam.intfb.h"
#include "pe2set.intfb.h"

#include "nampar0.nam.h"
#include "namct0.nam.h"
#include "nam_distributed_vectors.nam.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMPINI',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     Open NULNAM before going parallel for the benifit of the VPP
OPEN(NULNAM,ACTION="READ")
!     read NAMPAR namelist
!     --------------------

#ifdef RS6K
LOPT_SCALAR=.TRUE.
LOPT_RS6K=.TRUE.
#else
LOPT_SCALAR=.FALSE.
LOPT_RS6K=.FALSE.
#endif

nproc=0
nprgpns=0
nprgpew=0
nprtrw =0
nprtrv =0
nspecresmin=0
noutput=1
lmpoff=.false.
lmpdiag=.false.
idv_chunk_size = 1023
! set leq_regions=f to prevent access to n_regions in pe2set
! until nampar1 is read and setup_trans0 called
leq_regions=.false.

lstats = .false.
lstatscpu = .false.
lsyncstats = .false.
ldetailed_stats = .false.
lxml_stats = .false.
lbarrier_stats = .false.
lbarrier_stats2 = .true.
nstats_mem = 0
lstats_mem = .false.
lstats_alloc = .false.
ntrace_stats = 0
nprnt_stats=2
mp_type=JP_BLOCKING_STANDARD
mbx_size=0
nconf=1
LCOUPLO4  =.false.
LSCMEC=.FALSE.
nprintlev=0
call posnam(nulnam,'NAMPAR0')
read(nulnam,nampar0)
call posnam(nulnam,'NAMCT0')
read(nulnam,namct0)
call posnam(nulnam,'NAM_DISTRIBUTED_VECTORS')
read(nulnam,nam_distributed_vectors)

IF (.not.lstats) ldetailed_stats=.false.
IF (.not.lstats) lxml_stats=.false.
IF (.not.lstats) lbarrier_stats=.false.
IF (.not.lbarrier_stats) lbarrier_stats2=.false.

IF (ldetailed_stats) THEN
  llstats_omp = .true.
  llstats_comms = .true.
  lltrace_stats = .true.
ELSE
  llstats_omp = .false.
  llstats_comms = .false.
  lltrace_stats = .false.
ENDIF
  
!     Determine processor values if only nproc is supplied
!     ----------------------------------------------------

if (nprgpns > 0.and.nprgpew > 0) then
  
  if (nproc > 0.and.nprgpns*nprgpew /= nproc) call abor1(&
   & 'sumpini: inconsistency between nprgpns, nprgpew, and &
   & nproc')  
  nproc=nprgpns*nprgpew
else

! calculate nprgpns and nprgpew from supplied nproc
! this version selects most square-like distribution

  if (nproc == 0) nproc = 1
  isqr=int(sqrt(real(nproc,JPRB)))
  do ja=isqr,nproc
    ib=nproc/ja
    if (ja*ib == nproc) then
      nprgpns=max(ja,ib)
      nprgpew=min(ja,ib)
      exit
    endif
  enddo
endif

if ( nproc > 1 ) lmpoff=.false.

!    init mpl lib according to mp switch
! I don't know why we have to close and re-open NULNAM but it fails
! otherwise on the vpp5000 /MH
CLOSE(NULNAM)
IF (.NOT.LMPOFF) THEN
  CALL MPL_INIT(KOUTPUT=NPRINTLEV)
ENDIF
CALL c_drhook_init_signals(1) ! Get Dr.Hooks signals in case DR_HOOK was OFF
OPEN(NULNAM,ACTION="READ")

! Set defaults for NPRTRW and NPRTRV if necessary (where NPROC=NPRTRW*NPRTRV)
! Note NPRTRW will not be allowed to be greater than NSPECRESMIN

IF( nspecresmin == 0 )THEN
! nspecresmin was not specified in nampar0 so give it a large default value
  nspecresmin = nproc
ENDIF

if(nprtrw > 0) then
! nprtrw must have been set via the namelist read, check it is consistent
! i.e. nproc equals nprtrw * nprtrv
  if (nproc > 0.and.nprtrw*nprtrv /= nproc) call abor1(&
   & 'sumpini: inconsistency between nprtrw, nprtrv, and nproc')  
  if (nprtrw > nspecresmin ) call abor1(&
   & 'sumpini: nprtrw > nspecresmin')
else
  if(LOPT_SCALAR) then
!   set default values of nprtrw and nprtrv for scalar systems
    do iprtrv=4,nproc
      nprtrv=iprtrv
      nprtrw=nproc/nprtrv
      if( nprtrv*nprtrw /= nproc ) cycle
      if( nprtrv > nprtrw ) exit
      if( nprtrw > nspecresmin ) cycle
      if( nprtrw <= nspecresmin/(2*OML_MAX_THREADS()) ) exit
    enddo
!   go for approx square partitioning as backup
    if( nprtrv*nprtrw /= nproc .or. nprtrw > nspecresmin .or. nprtrv > nprtrw )then
      isqr=int(sqrt(real(nproc,JPRB)))
      do ja=isqr,nproc
        ib=nproc/ja
        if (ja*ib == nproc) then
          nprtrw=max(ja,ib)
          nprtrv=min(ja,ib)
          if (nprtrw > nspecresmin ) call abor1(&
           & 'sumpini: nprtrw (approx square value) > nspecresmin')
          exit
        endif
      enddo
    endif
  else
!   set default values of nprtrw and nprtrv for vector systems
    nprtrw=nproc
    nprtrv=1
    do iprtrv=1,nproc
      nprtrv=iprtrv
      nprtrw=nproc/nprtrv
      if( nprtrv*nprtrw /= nproc .or. nprtrw > nspecresmin )then
        cycle
      else
        exit
      endif
    enddo
  endif
endif

nprtrns=nprtrw
nprtrn =nprtrv

! Create communicators for MPI groups
IF (.NOT.LMPOFF) THEN
  CALL MPL_GROUPS_CREATE(nprtrw, nprtrv)
ENDIF

!    Allocate arrays used in initial phase of distributed memory control

ALLOCATE(NPRCIDS(NPROC))

!    Sets up distributed memory environment if required

! Define processor topology and environment (formerly in SU0DMINIT):
! compute NPRCIDS, and MYSETA, MYSETB, MYSETW, MYSETV, MYSETM, MYSETN.
if ( .not.lmpoff ) then
  myproc=mpl_myrank()
  if (myproc > nproc) then
    call abor1(' SUMPINI: inconsistency between MYPROC and NPROC')
  endif
else
  myproc=1
endif
do jj=1,nproc
  nprcids(jj)=jj
enddo
call pe2set(myproc,myseta,mysetb,mysetw,mysetv)
mysetm=mysetw
mysetn=mysetv

if (.not.lmpoff) then
  llinfo=.FALSE.
  if (myproc == 1) llinfo = .TRUE.
  call MPL_BUFFER_METHOD(kmp_type=mp_type,kmbx_size=mbx_size,KPROCIDS=NPRCIDS,LDINFO=llinfo)
endif

call gstats_setup(nproc,myproc,nprcids,&
 & lstats,lstatscpu,lsyncstats,ldetailed_stats,lbarrier_stats,lbarrier_stats2,&
 & llstats_omp,llstats_comms,lstats_mem,nstats_mem,lstats_alloc,&
 & lltrace_stats,ntrace_stats,nprnt_stats,lxml_stats)  
call gstats_psut
call gstats_label_ifs

call setup_distvec(nproc,myproc,mintet,mrealt,&
 & mt_distributed_vector,idv_chunk_size,nprcids)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMPINI',1,ZHOOK_HANDLE)
end subroutine sumpini
