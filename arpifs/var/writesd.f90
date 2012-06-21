      subroutine writesd (cdfile,cdtype)

!*** *WRITESD*

!   Purpose.
!   --------

!      To write gridpoint standard deviations of background, analysis
!      or forecast error

!   Interface.
!   ----------

!      CALL WRITEVEC (CDFILE)

!             where CDFILE  =  name of file to be written to
!                   CDTYPE  =  FDB type ('ef', or 'ea')

!   Externals.
!   ----------

!   Reference.
!   ----------
!      None yet!

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original    95-11-23
!      L. Isaksen  96-05-05  Adapted for Message Passing
!      E. Holm     98-06-16  Ozone added
!      E. Andersson98-08-18  Radiance and tcw Bg errors

!-----------------------------------------------------------------------


      USE YOMMSC   , ONLY : NINTLEN
      USE YOMCT0   , ONLY : CTYPE    ,NPROC    ,LFDBOP   ,LMESSP
      USE YOMCST   , ONLY : RDAY     ,RG
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,
     &            NPROMA   ,LSPO3
      USE YOMDYN   , ONLY : NLOSP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC3    ,NSEC4    ,
     &            RSEC3    ,NSEC2GG  ,RSEC2
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMOP    , ONLY : NFDBREF
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMVAR   , ONLY : NOANEF   ,NIOANE   ,NPCKFANE ,NEXPBANE ,
     &            NFGFCLEN ,LIOANE
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMANEB  , ONLY : NLENANEB ,NANEBU   ,NANEBV   ,NANEBZ   ,
     &            NANEBQ   ,NANEBT   ,NANEBVO  ,NANEBO3  ,NANEBSP  ,
     &            NANEVARS ,ANEBUF   ,NSTAANEB ,NANEBRAD ,NANEBTCW ,
     &            NANEBRH2 ,NANEBU10 ,NANEBV10 ,NANEBT2  ,NANEBTO3 ,
     &            NANERADS ,NANERADL
      USE YOMMP    , ONLY : MYPROC   ,NSTROUT
      USE YOMGRB   , ONLY : NGRBLNSP ,NGRBSP   ,NGRBT    ,NGRBU    ,
     &            NGRBV    ,NGRBVO   ,NGRBGH   ,NGRBQ    ,NGRBTBT  ,
     &            NGRBO3   ,NGRBTCWV ,NGRBR    ,NGRB10U  ,NGRB10V  ,
     &            NGRB2T   ,NGRBTCO3

      IMPLICIT NONE

      CHARACTER*(*), INTENT(IN) :: cdfile
      CHARACTER*2,   INTENT(IN) :: cdtype

      REAL,    ALLOCATABLE         :: zsig(:), zsigl(:)
      REAL                            zane(NPROMA,NOANEF)
      INTEGER, ALLOCATABLE         :: igrib(:)
      INTEGER, DIMENSION(NOANEF)   :: isendu
      CHARACTER*2   cltime
      CHARACTER*3   clpar
      CHARACTER*4   clevel
      CHARACTER*6   cldate
      CHARACTER*4   clstep

!--- order in which to write fields, to ensure a MARS retrieve from the
!--- FDB will fetch the fields in the same order as a MARS retrieve from
!--- the IBM.

      INTEGER, PARAMETER :: JPVARS=15
      INTEGER, DIMENSION(JPVARS) :: ioff_l,icodes
      INTEGER istrout,imaxrecs,ireads,idum,imaxrexcs
     &       ,iyymmdd,iyyyy,imm,idd,ihour,imin,icc,iyy,istepi
     &       ,ISETVALFDB,iret,ifile,ioff,ilevx,igrcode
     &       ,ipct,istc,iendc,ikl,ipt,istrow,iendrow,ilon,irof
     &       ,ilevc,ilenp,ileng,iword,IWRITEFDB,ierr,istep,iwritepe
     &       ,j,JVAR,jkglo,jkg,jjpct,jlat,jlon,jlev
      REAL zdum
      LOGICAL LLRAD,LLSLVAR

#include "fcttim.h"

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

      ioff_l=(/NANEBSP,NANEBT,NANEBU,NANEBV,NANEBVO
     &        ,NANEBZ,NANEBQ,NANEBO3,NANEBTO3,NANEBRAD,NANEBTCW
     &        ,NANEBRH2,NANEBU10,NANEBV10,NANEBT2/)
      icodes=(/NGRBSP,NGRBT,NGRBU,NGRBV,NGRBVO
     &        ,NGRBGH,NGRBQ,NGRBO3,NGRBTCO3,NGRBTBT,NGRBTCWV
     &        ,NGRBR,NGRB10U,NGRB10V,NGRB2T/)
      if (NLOSP.eq.0) then
        icodes(1)=NGRBLNSP
      endif

! Now determine which nodes will be responsible for performing output
! using a simple modulo function

      if (LFDBOP) then
        istrout = min(NSTROUT,NPROC)
      else
        istrout = 1
      endif

      if (istrout.eq.0) then
        istrout = NPROC
      endif
      do j=1,NOANEF
        isendu(j)=mod(j-1,istrout)+1
      enddo

      if (LIOANE) then
        imaxrecs=NDGEN-NDGSA+1
        ireads=0
        idum=1
        call MIOBUFR (NIOANE,idum,zdum,zdum,idum)
        call MIOSREC (NIOANE,ireads,0,imaxrexcs,0,0)
      endif

      if (LMESSP) then
        ALLOCATE (zsigl(ngptotmx))
      endif             

      ALLOCATE (zsig(ngptotg))
      ALLOCATE (igrib(ngptotg))

!--- calculate the date for the GRIB header and the FDB

      iyymmdd = NAMD (NINDAT)
      iyyyy   = NCCAA (NINDAT)
      imm     = NMM   (NINDAT)
      idd     = NDD   (NINDAT)
      ihour   = NCTH (NSSSSS)
      imin    = 0

      icc = NCENT(NINDAT)
      iyy = NYEARC(NINDAT)
      if (cdtype.eq.'ef') then
        istep=NFGFCLEN
      else
        istep=0
      endif

!--- set up FDB parameters or open output file

      if (LFDBOP) then

        write (cldate,'(i6.6)') iyymmdd
        iret = ISETVALFDB (NFDBREF,'DATE',cldate)
        write (cltime,'(i2.2)') ihour
        iret = ISETVALFDB (NFDBREF,'TIME',cltime)
        iret = ISETVALFDB (NFDBREF,'TYPE',cdtype)
        iret = ISETVALFDB (NFDBREF,'LEVT','m')
        iret = ISETVALFDB (NFDBREF,'REPR','gg')
        write (clstep,'(i4.4)') istep 
        iret = ISETVALFDB (NFDBREF,'STEP',clstep)

      else if (MYPROC.eq.istrout) then
        call PBOPEN (ifile,cdfile,'w',iret)
        if (iret.ne.0) then
          write (NULOUT,*) 'WRITESD: PBOPEN returned error code ',iret
          call ABOR1 ('WRITESD: error opening grib file')
        endif
      endif

!--- encode upper air and surface pressure fields in GRIB format

      VARIABLE_LOOP : do jvar=1,JPVARS
        ioff = ioff_l(jvar)
!--- Not allocated variables are characterized by negative offset.
        IF (ioff.lt.0) CYCLE VARIABLE_LOOP

!--- Single level variables, ps and tcw.
        LLSLVAR=ANY(ioff.eq.(/NANEBSP,NANEBTCW,NANEBTO3
     &              ,NANEBRH2,NANEBU10,NANEBV10,NANEBT2/))
        LLRAD=ioff.eq.NANEBRAD

!--- Set number of levels/channels.
        IF (LLRAD) THEN
          ilevx=NANERADS
        ELSE IF(LLSLVAR) THEN
          ilevx=1
        ELSE
          ilevx=NFLEVG
        ENDIF

        igrcode=icodes(jvar)

        do jlev=1,ilevx
          if (LMESSP) then
            ipct=1
            MESSP_LOOP : do jkglo=1,NGPTOT,NPROMA
              istc=1
              iendc=min(NPROMA,NGPTOT-jkglo+1)
              call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                     NLENANEB,NSTAANEB(ipct),jkglo,
     &                     LIOANE,istc,iendc,NPCKFANE,NEXPBANE,zane)
              do jkg=jkglo-1+istc,jkglo-1+iendc
                ikl = jkg-jkglo+1
                zsigl(jkg) = sqrt(max(0.0,zane(ikl,jlev+ioff)))
                if (igrcode.eq.NGRBGH) zsigl(jkg) = zsigl(jkg)/RG
              enddo
            enddo MESSP_LOOP
          else
            ipt = 0
            SHMEM_LOOP : do jjpct=NDGSA,NSLBR
              if (NSLBCT(3,jjpct).eq.1) then
                istrow  = max(1,NSLBCT(1,jjpct))
                iendrow = min(NDGL,NSLBCT(2,jjpct))
                ipct    = jjpct
                istc    = NCIST(istrow)
                iendc   = NCIEND(iendrow)
                call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                       NLENANEB,NSTAANEB(ipct),1,LIOANE,
     &                       istc,iendc,NPCKFANE,NEXPBANE,zane)
                do jlat=istrow,iendrow
                  ilon=NLOEN(jlat)
                  irof=NSTABUF(jlat)
                  do jlon=1,ilon
                    ipt = ipt+1
                    irof = irof+1
                    zsig(ipt) = sqrt(max(0.0,zane(irof,jlev+ioff)))
                    if (igrcode.eq.NGRBGH) zsig(ipt) = zsig(ipt)/RG
                  enddo
                enddo
              endif
            enddo SHMEM_LOOP
          endif

!   The iwritepe handles the writing of this variable/level

          iwritepe=isendu(jlev+ioff)
          if (LMESSP) call OSNDGPF(zsigl,igrcode,jlev,iwritepe)

          if (MYPROC.eq.iwritepe) then

!  zsigl is the local subset and zsig is the global gathered data

            if (LMESSP) call ORCVGPF(zsig,zsigl,igrcode,jlev)

            if (ioff.eq.NANEBRAD) then
              ilevc=NANERADL(jlev)
            else
              ilevc=jlev
            endif
            call MODNSEC (igrcode,ilevc,'GG','ML ',zdum)

            NSEC1(15) = 1
            NSEC1(16) = istep
            NSEC1(18) = 0
            NSEC1(21) = icc
            NSEC1(10) = iyy
            NSEC1(11) = imm
            NSEC1(12) = idd
            NSEC1(13) = ihour
            NSEC1(14) = imin
            NSEC1(24) = 1
            NSEC1(37) = 1
            if (cdtype.eq.'ef') then
              NSEC1(39) = 12
            else
              NSEC1(39) = 13
            endif

            ilenp = ngptotg
            ileng = ngptotg
            iret  = 0
            call gribex (NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,
     &                   zsig,ilenp,igrib,ileng,iword,'C',iret)

!--- output

            if (LFDBOP) then
              write (clpar,'(i3.3)') NSEC1(6)
              iret = ISETVALFDB (NFDBREF,'PARAMETER',clpar)
              write (clevel,'(i4.4)') NSEC1(8)
              iret = ISETVALFDB (NFDBREF,'LEVEL',clevel)
              iret = IWRITEFDB  (NFDBREF,igrib,iword)
              if (iret.lt.0) then
                write (NULOUT,*) 'WRITESD: IWRITEFDB error, code =',iret
                call ABOR1 ('WRITESD: IWRITEFDB failed')
              endif
            else
              call PBWRITE (ifile,igrib,iword*NINTLEN,iret)
              if (iret.lt.0) then
                write(NULOUT,*) 'WRITESD: PBWRITE returns error code ',
     &                          iret
                call ABOR1 ('WRITESD: PBWRITE failed')
              endif
            endif
          endif

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output
          if (NPROC.gt.1) then
            call mpe_barrier(ierr)
            if (ierr.ne.0) then
              write (NULOUT,*) 'WRITESD: ERROR ',ierr,' IN MPE_BARRIER'
              call ABOR1 ('WRITESD: ERROR IN MPE_BARRIER')
            endif
          endif
        enddo
      enddo VARIABLE_LOOP

!--- close output file or reset FDB parameters

      if (LFDBOP) then
        iyymmdd = NAMD (NINDAT)
        ihour   = NCTH (NSSSSS)
        write (cldate,'(i6.6)') iyymmdd
        write (cltime,'(i2.2)') ihour


        iret = ISETVALFDB (NFDBREF,'TYPE',ctype(1:2))
        iret = ISETVALFDB (NFDBREF,'DATE',cldate)
        iret = ISETVALFDB (NFDBREF,'TIME',cltime)

      else
        if (MYPROC.eq.istrout) call PBCLOSE (ifile,iret)
        if (iret.ne.0) then
          write (NULOUT,*) 'WRITESD: PBCLOSE gives error code ',iret
          call ABOR1 ('WRITESD: error closing grib file')
        endif
      endif

      if (LMESSP) DEALLOCATE (zsigl)
      DEALLOCATE (zsig)
      DEALLOCATE (igrib)

      return
      end
