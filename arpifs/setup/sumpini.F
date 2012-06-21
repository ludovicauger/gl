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

!     ------------------------------------------------------------------

      USE PARDIM   , ONLY : JPNULNAM
      USE YOMOP    , ONLY : CFPATH      !cvj otherwise ca chie dans namct0
      USE YOMCT0   , ONLY : NPOSTS   ,NHISTS   ,NPISPS   ,NGDITS   ,
     &            NSDITS   ,NDHFGTS  ,NDHFZTS  ,NDHFDTS  ,NDHPTS   ,
     &            NMASSCONS,CNMEXP   ,CFPNCF   ,CFCLASS  ,CTYPE    ,
     &            CNPPATH  ,CFDIRLST ,CNDISPP  ,NFRPLT   ,NCONF    ,
     &            NTASKS   ,NSPACE   ,NCYCLE   ,NFFTCR   ,NSTART   ,
     &            NSTOP    ,NTSPL    ,NQUAD    ,N2DINI   ,NSPPR    ,
     &            NFRPOS   ,NFRISP   ,NFRHIS   ,N3DINI   ,NFRGDI   ,
     &            NFRSDI   ,NCNTVAR  ,NFRDHFG  ,NFRDHFZ  ,NFRDHFD  ,
     &            NFRDHP   ,NFRCO    ,NOPGMR   ,NPROC    ,NPROCA   ,
     &            NPROCB   ,NOUTPUT  ,NMESSP   ,NPRINTLEV,NI0      ,
     &            NI1      ,NFRMASSCON,NPRGPNS  ,NPRGPEW  ,NPRTRW   ,
     &            NPRTRNS  ,NPRTRV   ,NPROCK   ,LCRAYPVP ,LMLTSK   ,
     &            LNOR     ,LMPLOT   ,LGRBOP   ,LIOLPOL  ,LIOFOU1  ,
     &            LIOFOU2  ,LIOTMDT  ,LIODTND  ,LIOFOU15 ,LIOGPP   ,
     &            LIOGP5   ,LIOCFU   ,LIOXFU   ,LIOHOU   ,LIOPIN   ,
     &            LIOGPUA  ,LCOORD   ,LARPEGEF ,LSMSSIG  ,LMULC2   ,
     &            LSEPPH   ,LFROG    ,LSLAG    ,LAPRXPK  ,
     &            LMLTTH   ,LTWOTL   ,LFPOS    ,LAGHIS   ,LIOGAUX  ,
     &            LOPDIS   ,LVENIN   ,LREGETA  ,LSPRT    ,LNHDYN   ,
     &            LCANARI  ,LOLDPP   ,LADJORO  ,LTRAJ    ,LTRAJGG  ,
     &            LGUESS   ,LCVROSS  ,LOBS     ,LOBSC1   ,LOBSREF  ,
     &            LOBSIO   ,LSIMOB   ,LSIMUL   ,LMDYPP   ,LELAM    ,
     &            LRPLANE  ,LFBDAP   ,LSIDG    ,LCUD     ,LMESSP   ,
     &            LIOSPEC  ,LIOSPBUF ,LBACKG   ,LMINIM   ,LSCREEN  ,
     &            LCOMTIM  ,LREFOUT  ,LIOSSU   ,LIOSCF   ,LIOSXF   ,
     &            LIOSUA   ,LGPOROG  ,LRFRIC   ,LMPDIAG  ,LALLOPR  ,
     &            LSITRIC  ,LNOBGON  ,LBLEND   ,LRETC    ,LWRTC    ,
     &            LREFGEN
      USE YOMMP    , ONLY : MYPROC   ,NPRCIDS  ,LPARALLEL
      USE YOMMPI   , ONLY : MINTET   ,MREALT 
      USE YOMTAG   , ONLY : MT_DISTRIBUTED_VECTOR
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT LOGICAL (L)
#include "nampar0.h"
#include "namct0.h"
#include "nam_distributed_vectors.h"
      character*1 YLSERIAL

      kulnam = jpnulnam
!     Open kulnam before going parallel for the benifit of the VPP
      open(kulnam)

      call getenv('MPE_SERIAL',YLSERIAL)
      if(YLSERIAL.eq." ".or.YLSERIAL.ne."y") then
        call mpe_init(.false.,ierr)
        lparallel=.true.
      else
        lparallel=.false.
      endif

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
      nmessp=0
      lmpdiag=.false.
      idv_chunk_size = 1023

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
        if (nproca.gt.0.and.nprocb.gt.0) then
          if (nproc.gt.0.and.nproca*nprocb.ne.nproc) call abor1(
     &    'sumpini: inconsistency between nproca, nprocb, and nproc')
          nproc=nproca*nprocb
          nprgpns=nproca
          nprgpew=nprocb
        else
          if (nprgpns.gt.0.and.nprgpew.gt.0) then

            if (nproc.gt.0.and.nprgpns*nprgpew.ne.nproc) call abor1(
     &       'sumpini: inconsistency between nprgpns, nprgpew, and 
     &  nproc')
            nproc=nprgpns*nprgpew

          else

!           calculate nprgpns and nprgpew from supplied nproc
!           this version selects most square-like distribution

            isqr=int(sqrt(real(nproc)))+1
            do ja=1,isqr
              if (nproc/ja*ja.eq.nproc) nprgpns=ja 
            enddo
            nprgpew=nproc/nprgpns
          endif
        endif

      else
        nproc=1
        nprgpns=1
        nprgpew=1
      endif

!    define dependent processor numbers if necessary

      if(nprtrw.gt.0) then
        if (nproc.gt.0.and.nprtrw*nprtrv.ne.nproc) call abor1(
     &   'sumpini: inconsistency between nprtrw, nprtrv, and nproc')
      else
        nprtrw=nprgpns
        nprtrv=nprgpew
      endif
      nprtrns=nprtrw
! *******************************************8
!   TEMPORARY
      nproca=nprgpns
      nprocb=nprgpew
! *******************************************8

!    Allocate arrays used in initial phase of distributed memory control

      call sualmp0

!    Sets up distributed memory environment if required

      call su0dminit
      call sutag
      call sumpi
      call setup_distvec(nproc,myproc,mintet,mrealt,
     & mt_distributed_vector,idv_chunk_size,nprcids)

      return
      end
