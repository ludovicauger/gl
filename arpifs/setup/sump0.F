      subroutine sump0(kulout,kulnam)

!**** *sump0*   - Sets up distributed memory variables - part 0

!     Purpose.
!     --------
!           Define basic distributed memory variables

!**   Interface.
!     ----------
!        *call* *sump0a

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
!        MPP Group *ECMWF*

!     modifications.
!     --------------
!        original : 95-10-01
!        V. Saravanne : 98-01-14, default value for LSPLITIN and LSPLITOUT
!                                                   NSTRIN and NPROC

!     ------------------------------------------------------------------

      USE PARDIM   , ONLY : JPCOMTIM
      USE YOMCT0   , ONLY : NCONF    ,NPROC    ,NINSTR1  ,NINSTR2  ,
     &            NPRINTLEV,LFDBOP   ,LMESSP   ,LALLOPR
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMMP    , ONLY : NPRCIDS  ,LAPPLE   ,LSPLIT   ,LSLSYNC  ,
     &            LSPLITIN ,LSPLITOUT,NPHASE   ,NLAGA    ,NVALAG   ,
     &            NCOSTLAG ,NLAGB    ,NSTRIN   ,NSTROUT  ,NFLDIN   ,
     &            NFLDOUT  ,NSLPAD   ,NLAGBDY  ,NINTYPE  ,NOUTTYPE ,
     &            NLAGBDY  ,NUMLL    ,NPSURF   ,LBIDIR   ,NAPLAT   ,
     &            NCOMBFLEN,LOCKIO
      USE YOMIO    , ONLY : NPPBUFLEN,NPPFILES ,LPPTSF
      USE YOMMPAUX , ONLY : TIMARI   ,TIMCOM

      implicit logical (l)
#include "nampar1.h"

!     read NAMPAR1 namelist 
!     --------------------

      if(nconf/100.eq.1) then
        lsplit=.false.
      else
        lsplit=.true.
      endif
      lapple=.false.
      lbidir=.false.
      if ( lecmwf ) then
        lsplitin=.false.
        lsplitout=.true.
      else
        lsplitin=.false.
        lsplitout=.false.
      endif
      lockio=.true.
      lpptsf=.true.
      nslpad=0
      naplat=0
      ninstr1=0
      ninstr2=0
      nphase=1
      nlaga=0
      nlagb=0
      nvalag=0
      ncostlag=0
      nlagbdy=0
      nintype=1
      nouttype=-1
      nfldin=0
      nfldout=0
      if ( lecmwf ) then
        nstrin=1
        nstrout=0
      else
        nstrin=nproc
        nstrout=1
      endif

! set ncombflen (in words) to a value less than the mailbox size (in bytes).
! recommend ncombflen=VPP_MBX_SIZE*0.9/NREALEN
! e.g. VPP_MBX_SIZE  NCOMBFLEN
!      16,000,000    1,800,000
!      64,000,000    7,200,000

      ncombflen=1800000
      nppbuflen=100000
      nppfiles=0

      call posnam(kulnam,'NAMPAR1')
      read(kulnam,nampar1)

      if( nouttype.gt.0) then
        if(nouttype.eq.2) then
          lfdbop=.true.
        else
          lfdbop=.false.
        endif
      else
        if(lfdbop) then
          nouttype=2
        else
          nouttype=1
        endif
      endif
      if( nslpad.lt.0 ) call abor1(' nslpad must be >=0 ')
      if( nouttype.gt.2.and..not.lmessp)
     &     call abor1(' invalid NOUTTYPE with LMESSP=FALSE ')

!     Initialise FDB if required

      if(nproc.gt.1.and.lfdbop) then
        istat=iinitfdb_vpp('fdb')
        if(istat.ne.0) then
          write(0,'(a,i4)') 'error from iinitfdb_vpp ',istat
          call abor1('error from iinitfdb_vpp ')
        endif
      endif

!     Print shape and size of arrays allocated in sualmp0
!     this is first possible now when NULOUT (kulout) is defined.

      llp = nprintlev.ge.1 .or. lallopr
      iu = kulout
      if(llp)write(iu,9) 'NUMLL    ',size(numll    ),shape(numll    )
      if(llp)write(iu,9) 'NPSURF   ',size(npsurf   ),shape(npsurf   )
      if(llp)write(iu,9) 'NPRCIDS  ',size(nprcids  ),shape(nprcids  )
 9    format(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      write(iu,'('' NCOMBFLEN  '',I12)') ncombflen

!     Initialize timers
!     -----------------
      do ji=1,jpcomtim
        timari(ji) = 0.0
        timcom(ji) = 0.0
      enddo

      return
      end
