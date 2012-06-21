subroutine sumpini(kulnam)

!**** *sumpini*   - Determine if distributed or shared memory version is used

!     Purpose.
!     --------
!           Read in NAMPAR namelist

!**   Interface.
!     ----------
!        *call* *sumpini

!        explicit arguments : kulnam  - Fortran unit for namelist input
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
!        MPP Group *ECMWF*

!     modifications.
!     --------------
!        original : 95-10-01
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU, LRADVTORO.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 00-04-17 by J. Vivoda: LMSEEP in 1 proc without calls to MPE
!        Modified 00-05-26 by E. Sevault: introduction of LMPOFF
!        Modified 00-09-01 by D.Dent    : MPE to MPL conversion
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        Modified 02-09-06 by C. Moussy    :LTENC    ,LALLTC   ,RTENC 
!        Modified 02-05-21 by Y.Tremolet: Added MPI groups
!        Modified 03-01-23 by R. El Khatib : Fix for LMPOFF
!        Modified 03-01-03 by J.Hague: Added MASS VF Option (N_VMASS)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.Yessad Dec 2003: remove NOPGMR.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIM   , ONLY : JPNULNAM
USE YOMOP    , ONLY : CFPATH      !cvj otherwise ca chie dans namct0
USE YOMCT0   , ONLY : NPOSTS   ,NHISTS   ,NPISPS   ,NGDITS   ,&
 & NSDITS   ,NDHFGTS  ,NDHFZTS  ,NDHFDTS  ,NDHPTS   ,&
 & NMASSCONS,CNMEXP   ,CFCLASS  ,CTYPE    ,&
 & CNPPATH  ,CFDIRLST ,NCONF    ,&
 & NSTOP    ,N2DINI   ,NSPPR    ,&
 & NFRPOS   ,NFRISP   ,NFRHIS   ,N3DINI   ,NFRGDI   ,&
 & NFRSDI   ,NCNTVAR  ,NFRDHFG  ,NFRDHFZ  ,NFRDHFD  ,&
 & NFRDHP   ,NFRCO    ,NPROC    ,&
 & NOUTPUT  ,NPRINTLEV,NFRMASSCON,&
 & NPRGPNS  ,NPRGPEW  ,NPRTRW   ,&
 & NPRTRNS  ,NPRTRV   ,NPRTRM   ,NPRTRN   ,&
 & LGRBOP   ,&
 & LARPEGEF ,LSMSSIG  ,&
 & LSLAG    ,LAPRXPK  ,&
 & LTWOTL   ,LFDBOP   ,LFPOS    ,LREGETA  ,LSPRT    ,LNHDYN   ,LOLDPP   ,&
 & LGUESS   ,LOBS     ,LOBSC1   ,&
 & LSIMOB   ,LELAM    ,LFULLIMP ,&
 & LRPLANE  ,LFBDAP   ,&
 & LMPOFF   ,&
 & LBACKG   ,LSCREEN  ,&
 & LREFOUT  ,LRUBC    ,&
 & LRFRIC   ,LMPDIAG  ,LALLOPR  ,&
 & LSITRIC  ,LNOBGON  ,&
 & LREFGEN  ,LRETCFOU ,LWRTCFOU ,LRFOUTCNORM,LRGPTCNORM,&
 & LVERCOR  ,LVSLWBC  ,LPC_OLD  ,LPC_NOTR ,&
 & LPC_NESC ,LPC_XIDT ,LPC_FULL,&
 & LTENC    ,LALLTC   ,RTENC  
USE YOMCT0B  , ONLY : LECMWF
USE YOMIOPNH , ONLY : LTRAJNH
USE YOMMP    , ONLY : MYPROC   ,NPRCIDS, MP_TYPE ,MBX_SIZE, LIMP, LIMP_NOOLAP
USE YOMMPI   , ONLY : MINTET   ,MREALT
USE YOMTAG   , ONLY : MT_DISTRIBUTED_VECTOR
USE YOM_DISTRIBUTED_VECTORS
USE YOMCVER  , ONLY : LVERTFE  ,NVSCH     ,LVSPLIP
USE YOMSLPHY  , ONLY : LSLPHY
USE YOMSLREP  , ONLY : LSLADREP,  LVECADIN
USE YOMJFH , ONLY : N_VMASS
USE YOMPLDSW , ONLY : LOPT_SCALAR,LOPT_RS6K
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(INOUT) :: KULNAM 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDV_CHUNK_SIZE, isqr, ja, ib
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

! - the following ones are normally in different modules.
!   (why not "use" the corresponding module???)
INTEGER(KIND=JPIM) :: NPROCA,NPROCB,NTRACE_STATS
INTEGER(KIND=JPIM) :: NSTATS_MEM
LOGICAL :: LSTATS_MEM,LSTATS_ALLOC
LOGICAL :: LSTATS,LSTATSCPU,LSYNCSTATS,LDETAILED_STATS,LTRACE_STATS
LOGICAL :: LSTATS_OMP, LSTATS_COMMS

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gstats_label_ifs.intfb.h"
#include "posnam.intfb.h"
#include "su0dminit.intfb.h"
#include "sualmp0.intfb.h"
#include "sutag.intfb.h"

#include "nampar0.h"
#include "namct0.h"
#include "nam_distributed_vectors.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMPINI',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

kulnam = jpnulnam
!     Open kulnam before going parallel for the benifit of the VPP
OPEN(KULNAM,ACTION="READ")
!     read NAMPAR namelist
!     --------------------

nproc=0
nproca=0
nprocb=0
nprgpns=0
nprgpew=0
nprtrw =0
nprtrv =0
noutput=1
lmpoff=.false.
lmpdiag=.false.
idv_chunk_size = 1023

lstats = .false.
lstatscpu = .false.
lsyncstats = .false.
ldetailed_stats = .false.
lstats_omp = .false.
lstats_comms = .false.
nstats_mem = 0
lstats_mem = .false.
lstats_alloc = .false.
ltrace_stats = .false.
ntrace_stats = 0
mp_type=JP_BLOCKING_STANDARD
mbx_size=0
limp=.false.
N_VMASS=0
IF(LOPT_RS6K) THEN
  limp_noolap=.TRUE.
  N_VMASS=8
ELSE
  limp_noolap=.false.
ENDIF  
call posnam(kulnam,'NAMPAR0')
read(kulnam,nampar0)
call posnam(kulnam,'NAMCT0')
read(kulnam,namct0)
call posnam(kulnam,'NAM_DISTRIBUTED_VECTORS')
read(kulnam,nam_distributed_vectors)

!     Determine processor values if only nproc is supplied
!     ----------------------------------------------------

if (nproca > 0.and.nprocb > 0) then
  if (nproc > 0.and.nproca*nprocb /= nproc) call abor1(&
   & 'sumpini: inconsistency between nproca, nprocb, and nproc')  
  nproc=nproca*nprocb
  nprgpns=nproca
  nprgpew=nprocb
else
  if (nprgpns > 0.and.nprgpew > 0) then
    
    if (nproc > 0.and.nprgpns*nprgpew /= nproc) call abor1(&
     & 'sumpini: inconsistency between nprgpns, nprgpew, and &
     & nproc')  
    nproc=nprgpns*nprgpew

  else

!           calculate nprgpns and nprgpew from supplied nproc
!           this version selects most square-like distribution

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
endif

if ( nproc > 1 ) lmpoff=.false.

!    init mpl lib according to mp switch
! I don't know why we have to close and re-open KULNAM but it fails
! otherwise on the vpp5000 /MH
CLOSE(KULNAM)
IF (.NOT.LMPOFF) THEN
  CALL MPL_INIT(KOUTPUT=NPRINTLEV)
ENDIF
OPEN(KULNAM,ACTION="READ")

!    define dependent processor numbers if necessary

if(nprtrw > 0) then
  if (nproc > 0.and.nprtrw*nprtrv /= nproc) call abor1(&
   & 'sumpini: inconsistency between nprtrw, nprtrv, and nproc')  
else
  if(lopt_scalar) then
    isqr=int(sqrt(real(nproc,JPRB)))
    do ja=isqr,nproc
      ib=nproc/ja
      if (ja*ib == nproc) then
        nprtrw=max(ja,ib)
        nprtrv=min(ja,ib)
        exit
      endif
    enddo
  else
!           default choice for vector based hardware
    nprtrw=nproc
    nprtrv=1
  endif
endif
nprtrns=nprtrw
nprtrm =nprtrw
nprtrn =nprtrv

! Create communicators for MPI groups
IF (.NOT.LMPOFF) THEN
  CALL MPL_GROUPS_CREATE(nprtrw, nprtrv)
ENDIF

!    Allocate arrays used in initial phase of distributed memory control

call sualmp0

!    Sets up distributed memory environment if required

call su0dminit
if (.not.lmpoff) then
  call mpl_buffer_method(kmp_type=mp_type,kmbx_size=mbx_size,KPROCIDS=NPRCIDS)
endif

call sutag

call gstats_setup(nproc,myproc,nprcids,&
 & lstats,lstatscpu,lsyncstats,ldetailed_stats,&
 & lstats_omp,lstats_comms,lstats_mem,nstats_mem,lstats_alloc,&
 & ltrace_stats,ntrace_stats)  
call gstats_psut
call gstats_label_ifs

call setup_distvec(nproc,myproc,mintet,mrealt,&
 & mt_distributed_vector,idv_chunk_size,nprcids)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMPINI',1,ZHOOK_HANDLE)
end subroutine sumpini
