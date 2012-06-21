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
     &            LNOR     ,LFDBOP   ,LMPLOT   ,LGRBOP   ,LIOLPOL  ,
     &            LIOFOU1  ,LIOFOU2  ,LIOTMDT  ,LIODTND  ,LIOFOU15 ,
     &            LIOGPP   ,LIOGP5   ,LIOCFU   ,LIOXFU   ,LIOHOU   ,
     &            LIOPIN   ,LIOGPUA  ,LCOORD   ,LARPEGEF ,LSMSSIG  ,
     &            LMULC2   ,LSEPPH   ,LFROG    ,LSLAG    ,LRPOLE   ,
     &            LAPRXPK  ,LMLTTH   ,LTWOTL   ,LFPOS    ,LAGHIS   ,
     &            LIOGAUX  ,LOPDIS   ,LVENIN   ,LREGETA  ,LSPRT    ,
     &            LNHDYN   ,LCANARI  ,LOLDPP   ,LADJORO  ,LTRAJ    ,
     &            LTRAJGG  ,LGUESS   ,LCVROSS  ,LOBS     ,LOBSC1   ,
     &            LOBSREF  ,LOBSIO   ,LSIMOB   ,LSIMUL   ,LMDYPP   ,
     &            LELAM    ,LRPLANE  ,LFBDAP   ,LSIDG    ,LCUD     ,
     &            LMESSP   ,LIOSPEC  ,LIOSPBUF ,LBACKG   ,LMINIM   ,
     &            LSCREEN  ,LCOMTIM  ,LREFOUT  ,LIOSSU   ,LIOSCF   ,
     &            LIOSXF   ,LIOSUA   ,LGPOROG  ,LRFRIC   ,LMPDIAG  ,
     &            LALLOPR  ,LSITRIC  ,LNOBGON  ,LBLEND   ,LRETC    ,
     &            LWRTC

      IMPLICIT LOGICAL (L)
#include "nampar0.h"
#include "namct0.h"

      kulnam = jpnulnam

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
      lmessp=.false.
      nmessp=0
      lmpdiag=.false.

      call posnam(kulnam,'NAMPAR0')
      read(kulnam,nampar0)
!        read NAMCT0 to find value of LFDBOP
      lfdbop=.true.
      call posnam(kulnam,'NAMCT0')
      read(kulnam,namct0)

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

      if(nproc.gt.1.and.lfdbop) then
        istat=iinitfdb_vpp('fdb')
        if(istat.ne.0) then
          write(0,'(a,i4)') 'error from iinitfdb_vpp ',istat
          call abor1('error from iinitfdb_vpp ')
        endif
      endif

      call su0dminit

      return
      end
