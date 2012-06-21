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
      USE YOMCT0   , ONLY : NCONF    ,NINSTR1  ,NINSTR2  ,NPRINTLEV,
     &            LALLOPR  ,NPROC
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMMP    , ONLY : NPRCIDS  ,LAPPLE   ,LSPLIT   ,LSLSYNC  ,
     &            LSPLITIN ,LSPLITOUT,NPHASE   ,NLAGA    ,NVALAG   ,
     &            NCOSTLAG ,NLAGB    ,NSTRIN   ,NSTROUT  ,NFLDIN   ,
     &            NFLDOUT  ,NSLPAD   ,NLAGBDY  ,NUMLL    ,NPSURF   ,
     &            LBIDIR   ,NDWIDE   ,NAPLAT   ,NCOMBFLEN
      USE YOMMPAUX , ONLY : TIMARI   ,TIMCOM

      implicit logical (l)
#include "nampar1.h"

!     read NAMPAR namelist 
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
      ndwide=32
      nfldin=0
      nfldout=0
      nstrin=nproc
      nstrout=1

! set ncombflen (in words) to a value less than the mailbox size (in bytes).
! recommend ncombflen=VPP_MBX_SIZE*0.9/NREALEN
! e.g. VPP_MBX_SIZE  NCOMBFLEN
!      16,000,000    1,800,000
!      64,000,000    7,200,000

      ncombflen=1800000

      call posnam(kulnam,'NAMPAR1')
      read(kulnam,nampar1)

      if( nslpad.lt.0 ) call abor1(' nslpad must be >=0 ')

      call sutag
      call sumpi

!     Print shape and size of arrays allocated in sualmp0
!     this is first possible now when NULOUT (kulout) is defined.

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = KULOUT
      IF(LLP)WRITE(IU,9) 'NUMLL    ',SIZE(NUMLL    ),SHAPE(NUMLL    )
      IF(LLP)WRITE(IU,9) 'NPSURF   ',SIZE(NPSURF   ),SHAPE(NPSURF   )
      IF(LLP)WRITE(IU,9) 'NPRCIDS  ',SIZE(NPRCIDS  ),SHAPE(NPRCIDS  )
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      write(kulout,'('' NCOMBFLEN  '',I12)') ncombflen

!     Initialize timers
!     -----------------
      do ji=1,jpcomtim
        timari(ji) = 0.0
        timcom(ji) = 0.0
      enddo

      return
      end
