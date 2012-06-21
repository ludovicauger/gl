SUBROUTINE READVEC (cdfile,pritz,pbltop)

!*** *READVEC*

!   Purpose.
!   --------
!      To read a GRIB-format vector into SPA3 and SPA2

!   Interface.
!   ----------

!      CALL READVEC (CDFILE)

!   Explicit Inputs:
!                     cdfile  -- name of file containing the vector
!   Explicit Output:
!                     pritz   -- optional argument. Used to return the
!                                ritz value of a singular vector
!                     pbltop  -- optional argument. Height of boundary layer

!   Externals.
!   ----------

!   Reference.
!   ----------

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original 21/11/95
!      29/01/97 -- message passing
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!        Modified : 00-10-26 by M.Fisher : added optional argument PBLTOP

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN
USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NUMP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYLEVS   ,NPSP
USE YOMMPI   , ONLY : MINTET
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMTAG   , ONLY : MTAGREADVEC
USE YOMGRB   , ONLY : NGRBVO   ,NGRBD    ,NGRBT    ,NGRBQ    ,&
                    & NGRBO3   ,NGRBLNSP ,NGRBBLH
USE YOMSKF   , ONLY : LSKF
USE YOMGEM   , ONLY : NGPTOT
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS
USE YOM_YGFL , ONLY : YO3


IMPLICIT NONE

CHARACTER*(*) cdfile
REAL_B, INTENT(OUT), OPTIONAL :: pritz, pbltop(NGPTOT)


! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: jpgrblen

PARAMETER (jpgrblen=100000)
INTEGER_M :: isec0(2),isec1(512),isec2(512),isec3(2),isec4(512),&
        &igrib(jpgrblen),ipncodes
REAL_B ::    zsec2(512),zsec3(512),zfpdat(jpgrblen)
INTEGER_M, ALLOCATABLE :: icodes(:)
LOGICAL,   ALLOCATABLE :: llfound(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: iblen, icode, ierr, ifield, ileng, ilenp,&
             &ilev, infound, inwanted, iout, &
             &itag, iunit, iword, j, jget, &
             &jproc

!     LOCAL LOGICAL SCALARS
LOGICAL :: llwanted

if (LSKF .OR. .NOT.YO3%LSP) then
  ipncodes=6
  ALLOCATE (icodes(ipncodes))
  icodes=(/NGRBVO,NGRBD,NGRBT,NGRBQ,NGRBLNSP,NGRBBLH/)
  inwanted = 4*NFLEVG +1  ! SKF doesn't read ozone.
else
  ipncodes=7
  ALLOCATE (icodes(ipncodes))
  icodes=(/NGRBVO,NGRBD,NGRBT,NGRBQ,NGRBO3,NGRBLNSP,NGRBBLH/)
  inwanted = 5*NFLEVG +1
endif

if (PRESENT(pbltop)) inwanted = inwanted+1

ALLOCATE (llfound(inwanted))

!--- processor 1 does the IO

if ( MYPROC == 1) then

!--- open the file

  call pbopen (iunit,cdfile,'r',ierr)
  if (ierr /= 0) then
    write (NULOUT,*) 'Error in readvec. Can''t open file ',cdfile
    call ABOR1 ('READVEC CAN''T OPEN FILE')
  endif

  llfound(:) = .false.
  infound = 0

  reading_loop : DO

!--- read the file

    call pbgrib (iunit,igrib,jpgrblen*NINTLEN,iout,ierr)
    if (ierr == -1) then
      EXIT reading_loop
    else if (ierr /= 0) then
      write (NULOUT,*) 'Error ',ierr,' in readvec, file=',cdfile
      call ABOR1 ('READVEC CAN''T READ FILE')
    endif

!--- decode GRIB sections 0,1 and 2

    ilenp = jpgrblen
    ileng = jpgrblen
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,0)
    call GRIBEX (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,&
     &zfpdat,ilenp,igrib,ileng,iword,'I',ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,1)
    if (ierr > 0) then
      write (NULOUT,*) 'Error in readvec. GRIBEX returns code ',&
       &ierr,' for file ',cdfile
      call ABOR1 ('READVEC CAN''T DECODE FILE')
    endif

!--- is this field wanted?

    ilev  = isec1(8)
    icode = isec1(6)

    llwanted = .false.
    do j=1,ipncodes
      if (icode == icodes(j)) then
        llwanted=.true.
        EXIT
      endif
    enddo
    if (.not.llwanted) CYCLE reading_loop

    if (icodes(j) == NGRBLNSP) then
      if (PRESENT(pbltop)) then
        ifield = inwanted-1
      else
        ifield = inwanted
      endif
    else if (icodes(j) == NGRBBLH) then
      ifield = inwanted
    else
      ifield = ilev+NFLEVG*(j-1)
    endif

    infound = infound+1
    llfound(ifield) = .true.

!--- send the field to the other processes

    itag  = MTAGREADVEC + infound
    iblen = (iout + NINTLEN-1)/NINTLEN

    do jproc=2,NPROC
      CALL MPL_SEND(igrib(1:iblen),KDEST=NPRCIDS(jproc),KTAG=ITAG, &
             &   KMP_TYPE=JP_BLOCKING_STANDARD,CDSTRING='READVEC:')
    enddo

!--- decode and store in SP3 or SPA2

    call DECODE

  ENDDO reading_loop

  call pbclose (iunit,ierr)

else

!--- non-IO processors simply recieve fields and decode them

  do jget=1,inwanted
    itag = MTAGREADVEC + jget
    iblen = jpgrblen

    CALL MPL_RECV(igrib(1:iblen),KSOURCE=NPRCIDS(1),KTAG=ITAG, &
     & CDSTRING='READVEC:')
    call DECODE
  enddo
endif

!-- get the eigenvalue for the singular vector

if (PRESENT(pritz)) pritz = isec1(55)*exp( log(10._JPRB)*isec1(54) )

!-- close file and check that all the fields have been read

if (MYPROC == 1) then

  if (infound  /=  inwanted) then
    write (NULOUT,*) 'Error - readvec failed to find some fields'
    write (NULOUT,*) 'Found ',infound,' fields, wanted ',inwanted
    write (NULOUT,*) 'llfound=',llfound
    call ABOR1 ('readvec failed to find some fields')
  endif
endif

DEALLOCATE (llfound)
DEALLOCATE (icodes)

return

CONTAINS
SUBROUTINE DECODE

!--- decode GRIB

USE YOMMSC
USE YOMCT0
USE YOMDIM
USE YOMSP
USE YOMLUN
USE YOMMP
USE YOMMPI
USE YOMLAP
USE YOMTAG
USE YOMGEM   , ONLY : NGPTOTMX ,NGPTOTG
USE YOMGSTATS, ONLY : LSYNCSTATS


INTEGER_M :: iasm0, ilevl, im, inm, inm2, jir, jmloc, jn
LOGICAL llocal
REAL_B :: zz, ZFLD(NGPTOTMX)

ilenp = jpgrblen
ileng = jpgrblen
IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,0)
call GRIBEX (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,&
 &zfpdat,ilenp,igrib,ileng,iword,'D',ierr)
IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,1)
if (ierr > 0) then
  write (NULOUT,*) 'Error in readvec. GRIBEX returns code ',&
   &ierr,' for file ',cdfile
  call ABOR1 ('READVEC CAN''T DECODE FILE')
endif

ilev  = isec1(8)
icode = isec1(6)

if (icode == NGRBBLH) then
  llocal=.true.
  ilevl=1
  if (isec4(1) /= NGPTOTG) then
    write (NULOUT,*) ' READVEC: expected ',NGPTOTG,' points, got ',isec4(1)
    call ABOR1 ('Boundary layer height is at the wrong resolution')
  endif
else if (icode == NGRBLNSP) then
  llocal= NPSP==1
else
  llocal=.false.
  do j=1,NFLEVL
    if (ilev == MYLEVS(j)) then
      llocal=.true.
      ilevl=j
      EXIT
    endif
  enddo
endif

if (llocal) then

!--- store in SPA3 or SPA2, truncating or padding with zero as necessary

  if (icode == NGRBBLH) then
    if (MYPROC == 1) call ISNDGPF (zfpdat(1:NGPTOTG),ZFLD)
    call IRCVGPF (pbltop,ZFLD,1)
  else
    do jmloc=1,NUMP
      im=MYMS(jmloc)
      iasm0 = 1+(isec2(2)+1   )*(isec2(2)+2   )-(isec2(2)+1-im)*(isec2(2)+2-im)

      do jir=0,MIN(1,im)
!OCL NOVREC
        do jn=im,NSMAX
          inm  = NASM0(im)+(jn-im)*2+jir
          inm2 = iasm0    +(jn-im)*2+jir
  
          if (jn <= isec2(2)) then
            zz = zfpdat(inm2)
          else
            zz = _ZERO_
          endif

          if (icode == NGRBVO) then
            SPVOR(ilevl,inm) = zz
          else if (icode == NGRBD) then
            SPDIV(ilevl,inm) = zz
          else if (icode == NGRBT) then
            SPT  (ilevl,inm) = zz
          else if (icode == NGRBQ) then
            SPQ  (ilevl,inm) = zz
          else if (icode == NGRBO3) then
            SPO3 (ilevl,inm) = zz
          else if (icode == NGRBLNSP) then
            SPSP       (inm) = zz
          else
            continue
          endif

        enddo
      enddo
    enddo
  endif

endif

RETURN
END SUBROUTINE DECODE
END SUBROUTINE READVEC
