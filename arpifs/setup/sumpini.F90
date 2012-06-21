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

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARDIM   , ONLY : JPNULNAM
USE YOMOP    , ONLY : CFPATH      !cvj otherwise ca chie dans namct0
USE YOMCT0   , ONLY : NPOSTS   ,NHISTS   ,NPISPS   ,NGDITS   ,&
            &NSDITS   ,NDHFGTS  ,NDHFZTS  ,NDHFDTS  ,NDHPTS   ,&
            &NMASSCONS,CNMEXP   ,CFPNCF   ,CFCLASS  ,CTYPE    ,&
            &CNPPATH  ,CFDIRLST ,CNDISPP  ,NCONF    ,&
            &NTASKS   ,NSPACE   ,NCYCLE   ,NFFTCR   ,NSTART   ,&
            &NSTOP    ,NQUAD    ,N2DINI   ,NSPPR    ,&
            &NFRPOS   ,NFRISP   ,NFRHIS   ,N3DINI   ,NFRGDI   ,&
            &NFRSDI   ,NCNTVAR  ,NFRDHFG  ,NFRDHFZ  ,NFRDHFD  ,&
            &NFRDHP   ,NFRCO    ,NOPGMR   ,NPROC    ,&
            &NOUTPUT  ,NMESSP   ,NPRINTLEV,NI0      ,NFRMASSCON,&
            &NI1      ,NPRGPNS  ,NPRGPEW  ,NPRTRW   ,&
            &NPRTRNS  ,NPRTRV   ,NPRTRM   ,NPRTRN   ,NPROCK   ,&
            &LCRAYPVP ,LMLTSK   ,&
            &LGRBOP   ,LIOLPOL  ,LIOFOU1  ,&
            &LIOTMDT  ,LIODTND  ,LIOFOU15 ,LIOGPP   ,&
            &LIOGP5   ,LIOCFU   ,LIOXFU   ,LIOHOU   ,LIOPIN   ,&
            &LIOGPUA  ,LARPEGEF ,LSMSSIG  ,&
            &LSLAG    ,LAPRXPK  ,&
            &LTWOTL   ,LFPOS    ,LAGHIS   ,LIOGAUX  ,&
            &LOPDIS   ,LVENIN   ,LREGETA  ,LSPRT    ,LNHDYN   ,&
            &LCANARI  ,LOLDPP   ,LADJORO  ,LTRAJ    ,&
            &LGUESS   ,LOBS     ,LOBSC1   ,LOBSREF  ,&
            &LSIMOB   ,LELAM    ,LFULLIMP ,&
            &LRPLANE  ,LFBDAP   ,LSIDG    ,LCUD     ,&
            &LMESSP   ,LMPOFF   ,&
            &LIOSPEC  ,LIOSPBUF ,LBACKG   ,LMINIM   ,LSCREEN  ,&
            &LREFOUT  ,LIOSSU   ,LIOSCF   ,LIOSXF   ,&
            &LIOSUA   ,LGPOROG  ,LRFRIC   ,LMPDIAG  ,LALLOPR  ,&
            &LSITRIC  ,LNOBGON  ,LBLEND   ,LRETC    ,LWRTC    ,&
            &LREFGEN  ,LRETCFOU ,LWRTCFOU ,LRFOUTCNORM,LRGPTCNORM,&
            &LRADVTORO,LRDAORG
USE YOMIOPNH , ONLY : LTRAJNH
USE YOMMP    , ONLY : MYPROC   ,NPRCIDS  ,LPARALLEL
USE YOMMPI   , ONLY : MINTET   ,MREALT
USE YOMTAG   , ONLY : MT_DISTRIBUTED_VECTOR
USE YOMSTATS , ONLY : LSTATS   ,LSTATSCPU,LSYNCSTATS,LDETAILED_STATS,&
            &LTRACE_STATS,NTRACE_STATS
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: kulnam

character*1 YLSERIAL

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDV_CHUNK_SIZE, ierr, isqr, ja, NPROCA, NPROCB

!     LOCAL LOGICAL SCALARS
LOGICAL :: LCASIG, LECMWF, LFAST, LFDBOP, LNEWFFT, LRUBC, LSLPHY, LVSLWBC

#include "nampar0.h"
#include "namct0.h"
#include "nam_distributed_vectors.h"

kulnam = jpnulnam
!     Open kulnam before going parallel for the benifit of the VPP
open(kulnam)

!     read NAMPAR namelist
!     --------------------

nproc=0
nproca=0
nprocb=0
nprock=0
nprgpns=0
nprgpew=0
nprtrw =0
nprtrv =0
noutput=1
lmessp=.false.
lmpoff=.false.
nmessp=0
lmpdiag=.false.
idv_chunk_size = 1023

lstats = .false.
lstatscpu = .false.
lsyncstats = .true.
ldetailed_stats = .false.


call posnam(kulnam,'NAMPAR0')
read(kulnam,nampar0)
call posnam(kulnam,'NAMCT0')
read(kulnam,namct0)
call posnam(kulnam,'NAM_DISTRIBUTED_VECTORS')
read(kulnam,nam_distributed_vectors)

!     Determine processor values if only nproc is supplied
!     ----------------------------------------------------

if (lmessp) then

  nmessp=1
  if (nproca > 0.and.nprocb > 0) then
    if (nproc > 0.and.nproca*nprocb /= nproc) call abor1(&
     &'sumpini: inconsistency between nproca, nprocb, and nproc')
    nproc=nproca*nprocb
    nprgpns=nproca
    nprgpew=nprocb
  else
    if (nprgpns > 0.and.nprgpew > 0) then

      if (nproc > 0.and.nprgpns*nprgpew /= nproc) call abor1(&
       &'sumpini: inconsistency between nprgpns, nprgpew, and &
       &nproc')
      nproc=nprgpns*nprgpew

    else

!           calculate nprgpns and nprgpew from supplied nproc
!           this version selects most square-like distribution

      isqr=int(sqrt(real(nproc,JPRB)))+1
      do ja=1,isqr
        if (nproc/ja*ja == nproc) nprgpew=ja
      enddo
      nprgpns=nproc/nprgpew
    endif
  endif

  if ( nproc > 1 ) lmpoff=.false.

else

  nproc=1
  nprgpns=1
  nprgpew=1
  if(lstats)then
    call abor1('sumpini:lstats=true incompatible with lmessp=.false.')
  endif

endif

!    init mpe lib according to mp switch

if (lmpoff) then
  lparallel=.false.
else
  lparallel=.true.
  call mpe_init(.false.,ierr)
endif

!    define dependent processor numbers if necessary

if(nprtrw > 0) then
  if (nproc > 0.and.nprtrw*nprtrv /= nproc) call abor1(&
   &'sumpini: inconsistency between nprtrw, nprtrv, and nproc')
else
!           default choice for vector based hardware
  nprtrw=nproc
  nprtrv=1
endif
nprtrns=nprtrw
nprtrm =nprtrw
nprtrn =nprtrv

!    Allocate arrays used in initial phase of distributed memory control

call sualmp0

!    Sets up distributed memory environment if required

call su0dminit
call sutag
call sumpi
if(lstats) then
  call sustats
endif

call setup_distvec(nproc,myproc,mintet,mrealt,&
    &mt_distributed_vector,idv_chunk_size,nprcids)

return
end
