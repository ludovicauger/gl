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
!                   CDTYPE  =  FDB type ('ef', 'eb', or 'ea')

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
!      D.Dent      00-09-01  MPE to MPL conversion
!      M.Hamrud    02-01-10  Use PREGRBENC instead of MODNSEC
!      R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMSC   , ONLY : NINTLEN
USE YOMCT0   , ONLY : CTYPE    ,NPROC
USE YOMCST   , ONLY : RDAY     ,RG
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMLUN   , ONLY : NULOUT   
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC3    ,NSEC4    ,&
 & RSEC3    ,NSEC2GG  ,RSEC2   ,&
 & NGRBLNSP ,NGRBSP   ,NGRBT    ,NGRBU    ,&
 & NGRBV    ,NGRBVO   ,NGRBGH   ,NGRBQ    ,NGRBTBT  ,&
 & NGRBO3   ,NGRBTCWV ,NGRBR    ,NGRB10U  ,NGRB10V  ,&
 & NGRB2T   ,NGRBTCO3  
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMOP    , ONLY : NFDBREF
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMVAR   , ONLY : NOANEF   ,NFGFCLEN ,LBGM     ,LFDBERR
USE YOMANEB  , ONLY : NANEBU   ,NANEBV   ,NANEBZ   ,NANEBR ,&
 & NANEBQ   ,NANEBT   ,NANEBVO  ,NANEBO3  ,NANEBSP  ,ANEBUF   ,NANEBRAD ,NANEBTCW ,&
 & NANEBRH2 ,NANEBU10 ,NANEBV10 ,NANEBT2  ,NANEBTO3 ,&
 & NANERADS ,NANERADL  
USE YOMMP    , ONLY : MYPROC   ,NSTROUT
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDFILE 
CHARACTER(LEN=2)  ,INTENT(IN)    :: CDTYPE 
INTEGER(KIND=JPIM), EXTERNAL :: ISETVALFDB, IFLUSHFDB, ISETFIELDCOUNTFDB,IWRITEFDB

REAL(KIND=JPRB),    ALLOCATABLE         :: zsig(:), zsigl(:)
REAL(KIND=JPRB) ::                            zane(NPROMA,NOANEF)
INTEGER(KIND=JPIM), ALLOCATABLE         :: igrib(:)
INTEGER(KIND=JPIM), DIMENSION(NOANEF)   :: isendu
INTEGER(KIND=JPIM) :: ISEC0(SIZE(NSEC0)),ISEC1(SIZE(NSEC1)),ISEC2(SIZE(NSEC2GG))
INTEGER(KIND=JPIM) :: ISEC3(SIZE(NSEC3)),ISEC4(SIZE(NSEC4))
CHARACTER (LEN = 2) ::    cltime,cltype
CHARACTER (LEN = 3) ::    clpar,cllevt
CHARACTER (LEN = 4) ::    clevel,clchannel
CHARACTER (LEN = 8) ::    cldate
CHARACTER (LEN = 4) ::    clstep

!--- order in which to write fields, to ensure a MARS retrieve from the
!--- FDB will fetch the fields in the same order as a MARS retrieve from
!--- the IBM.

INTEGER(KIND=JPIM), PARAMETER :: JPVARS=16
INTEGER(KIND=JPIM), DIMENSION(JPVARS) :: ioff_l,icodes
INTEGER(KIND=JPIM) :: istrout &
 & ,iyyyymmdd,iyyyy,imm,idd,ihour,imin,icc,iyy &
 & ,iret,ifile,ioff,ilevx,igrcode &
 & ,ipct,istc,iendc,ikl &
 & ,ilevc,ilenp,ileng,iword,istep,iwritepe &
 & ,j,JVAR,jkglo,jkg,jlev  
INTEGER(KIND=JPIM) :: iglobal,ilocal
REAL(KIND=JPRB) :: zdum(1)
LOGICAL :: LLRAD,LLSFC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttim.h"

INTERFACE
#include "sc2rdg.h"
#include "pregrbenc.h"
END INTERFACE

#include "abor1.intfb.h"
#include "orcvgpf.intfb.h"
#include "osndgpf.intfb.h"

IF (LHOOK) CALL DR_HOOK('WRITESD',0,ZHOOK_HANDLE)
ioff_l=(/NANEBSP,NANEBT,NANEBU,NANEBV,NANEBVO &
 & ,NANEBZ,NANEBQ,NANEBR,NANEBO3,NANEBTO3,NANEBRAD,NANEBTCW &
 & ,NANEBRH2,NANEBU10,NANEBV10,NANEBT2/)  
icodes=(/NGRBSP,NGRBT,NGRBU,NGRBV,NGRBVO &
 & ,NGRBGH,NGRBQ,NGRBR,NGRBO3,NGRBTCO3,NGRBTBT,NGRBTCWV &
 & ,NGRBR,NGRB10U,NGRB10V,NGRB2T/)  
icodes(1)=NGRBLNSP

! Now determine which nodes will be responsible for performing output
! using a simple modulo function

if (LFDBERR) then
  istrout = min(NSTROUT,NPROC)
else
  istrout = 1
endif

if (istrout == 0) then
  istrout = NPROC
endif
do j=1,NOANEF
  isendu(j)=mod(j-1,istrout)+1
enddo

ALLOCATE (zsigl(ngptotmx))
ALLOCATE (zsig(ngptotg))
ALLOCATE (igrib(ngptotg))

!--- calculate the date for the GRIB header and the FDB

iyyyy   = NCCAA (NINDAT)
imm     = NMM   (NINDAT)
idd     = NDD   (NINDAT)
ihour   = NCTH  (NSSSSS)
imin    = 0
iyyyymmdd = idd + 100*imm + 10000*iyyyy

icc = NCENT(NINDAT)
iyy = NYEARC(NINDAT)
istep=0
cltype=cdtype
if(cdtype == 'ef') then
  istep=NFGFCLEN
elseif(cdtype == 'eb') then
  if(LFDBERR) cltype='ef'      ! type eb is not known to fdb.
else
  if(LBGM) istep=NFGFCLEN
endif

!--- set up FDB parameters or open output file

if (LFDBERR) then
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1998,0)
  write (cldate,'(i8.8)') iyyyymmdd
  iret = ISETVALFDB (NFDBREF,'DATE',cldate)
  write (cltime,'(i2.2)') ihour
  iret = ISETVALFDB (NFDBREF,'TIME',cltime)
  iret = ISETVALFDB (NFDBREF,'TYPE',cltype)
  iret = ISETVALFDB (NFDBREF,'REPR','gg')
  write (clstep,'(i4.4)') istep
  iret = ISETVALFDB (NFDBREF,'STEP',clstep)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1998,1)

ELSEIF (MYPROC == istrout) then
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1727,0)
  call PBOPEN (ifile,cdfile,'w',iret)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1727,1)
  if (iret /= 0) then
    write (NULOUT,*) 'WRITESD: PBOPEN returned error code ',iret
    call ABOR1 ('WRITESD: error opening grib file')
  endif
endif

!--- encode upper air and surface pressure fields in GRIB format

VARIABLE_LOOP : do jvar=1,JPVARS
  ioff = ioff_l(jvar)
!--- Not allocated variables are characterized by negative offset.
  IF (ioff < 0) CYCLE VARIABLE_LOOP

!--- Single level variables, ps and tcw.
  LLSFC=ANY(ioff == (/NANEBTCW,NANEBTO3,NANEBRH2,NANEBU10,NANEBV10,NANEBT2/))
  LLRAD=ioff == NANEBRAD

!--- Set number of levels/channels.
  IF(LLRAD .OR. LLSFC) THEN
    IF(LLSFC) THEN
      ilevx=1
    ELSE
      ilevx=NANERADS
    ENDIF
    if(LFDBERR) iret = ISETVALFDB (NFDBREF,'LEVT','s')
    cllevt='SFC'
  ELSE
    IF(ioff == NANEBSP) THEN
      ilevx=1
    ELSE
      ilevx=NFLEVG
    ENDIF
    if(LFDBERR) iret = ISETVALFDB (NFDBREF,'LEVT','m')
    cllevt='ML '
  ENDIF

  igrcode=icodes(jvar)

  IF(LFDBERR) THEN

    iglobal = ilevx
    ilocal = 0

    do jlev=1,ilevx
      iwritepe=isendu(jlev+ioff)
      if(MYPROC == iwritepe) ilocal = ilocal + 1
    enddo

    iret = ISETFIELDCOUNTFDB(NFDBREF,iglobal,ilocal)

  ENDIF

  do jlev=1,ilevx
    ipct=1
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1996,0)
    MESSP_LOOP : do jkglo=1,NGPTOT,NPROMA
      istc=1
      iendc=min(NPROMA,NGPTOT-jkglo+1)
      call SC2RDG (ANEBUF,ipct,jkglo,istc,iendc,zane)
      do jkg=jkglo-1+istc,jkglo-1+iendc
        ikl = jkg-jkglo+1
        zsigl(jkg) = sqrt(max(0.0_JPRB,zane(ikl,jlev+ioff)))
        if (igrcode == NGRBGH) zsigl(jkg) = zsigl(jkg)/RG
      enddo
    enddo MESSP_LOOP
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1996,1)

!   The iwritepe handles the writing of this variable/level

    iwritepe=isendu(jlev+ioff)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1996,0)
    call OSNDGPF(zsigl,iwritepe)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1996,1)

    if (MYPROC == iwritepe) then

!  zsigl is the local subset and zsig is the global gathered data

      IF (.NOT.LSYNCSTATS) CALL GSTATS(1999,0)
      call ORCVGPF(zsig,zsigl)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1999,1)

      if(LLRAD) then
        ilevc=NANERADL(jlev)
      else
        ilevc=jlev
      endif
      CALL PREGRBENC(IGRCODE,ILEVC,'GG',CLLEVT,&
       & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
       & ZDUM)  

      ISEC1(15) = 1
      ISEC1(16) = istep
      ISEC1(18) = 0
      ISEC1(21) = icc
      ISEC1(10) = iyy
      ISEC1(11) = imm
      ISEC1(12) = idd
      ISEC1(13) = ihour
      ISEC1(14) = imin
      ISEC1(24) = 1
      IF(LLRAD) THEN
        ISEC1(37) = 14
        ISEC1(44) = ilevc
        ISEC1(45) = 1                    ! Scaling factor
        ISEC1(46) = 27                   ! No of channels
        ISEC1(47:47+ISEC1(46)-1) = 123   ! Frequencies
      ELSE
        ISEC1(37) = 1
      ENDIF
      if (cltype == 'ef') then
        ISEC1(39) = 12
      else
        ISEC1(39) = 13
      endif

      ilenp = ngptotg
      ileng = ngptotg
      iret  = 0
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
      call gribex (ISEC0,ISEC1,ISEC2,RSEC2,ISEC3,RSEC3,ISEC4,&
       & zsig,ilenp,igrib,ileng,iword,'C',iret)  
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,1)

!--- output

      if (LFDBERR) then
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1998,0)
        write (clpar,'(i3.3)') ISEC1(6)
        iret = ISETVALFDB (NFDBREF,'PARAMETER',clpar)
        IF(LLRAD) THEN
          write (clevel,'(i4.4)') ISEC1(8)
          iret = ISETVALFDB (NFDBREF,'LEVEL',clevel)
          write(clchannel,'(i4.4)') ISEC1(44)
          iret = ISETVALFDB (NFDBREF,'CHANNEL',clchannel)
        ELSE
          iret = ISETVALFDB (NFDBREF,'CHANNEL','off')
          write (clevel,'(i4.4)') ISEC1(8)
          iret = ISETVALFDB (NFDBREF,'LEVEL',clevel)
        ENDIF
        iret = IWRITEFDB(NFDBREF,igrib,iword)
        if (iret < 0) then
          write (NULOUT,*) 'WRITESD: IWRITEFDB error, code =',iret
          call ABOR1 ('WRITESD: IWRITEFDB failed')
        endif
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1998,1)
      else
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1728,0)
        call PBWRITE (ifile,igrib,iword*NINTLEN,iret)
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1728,1)
        if (iret < 0) then
          write(NULOUT,*) 'WRITESD: PBWRITE returns error code ',iret
          call ABOR1 ('WRITESD: PBWRITE failed')
        endif
      endif
    endif

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output
    if (NPROC > 1) then
      IF (.NOT.LSYNCSTATS) CALL GSTATS(724,0)
      call mpl_barrier(CDSTRING='WRITESD:')
      IF (.NOT.LSYNCSTATS) CALL GSTATS(724,1)
    endif
  enddo
enddo VARIABLE_LOOP

!--- close output file or reset FDB parameters

if (LFDBERR) then
  write (cldate,'(i6.6)') iyyyymmdd
  write (cltime,'(i2.2)') ihour

  IF (.NOT.LSYNCSTATS) CALL GSTATS(1998,0)
  iret = ISETVALFDB (NFDBREF,'TYPE',ctype(1:2))
  iret = ISETVALFDB (NFDBREF,'DATE',cldate)
  iret = ISETVALFDB (NFDBREF,'TIME',cltime)
  iret = ISETVALFDB (NFDBREF,'CHANNEL','off')
  iret = IFLUSHFDB(NFDBREF)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1998,1)

else
  if (MYPROC == istrout) then
    call PBCLOSE (ifile,iret)
    if (iret /= 0) then
      write (NULOUT,*) 'WRITESD: PBCLOSE gives error code ',iret
      call ABOR1 ('WRITESD: error closing grib file')
    endif
  endif
endif

DEALLOCATE (zsigl)
DEALLOCATE (zsig)
DEALLOCATE (igrib)

IF (LHOOK) CALL DR_HOOK('WRITESD',1,ZHOOK_HANDLE)
end
