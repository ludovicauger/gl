SUBROUTINE READVEC (cdfile,pritz,pbltop,LDJB)

!*** *READVEC*

!   Purpose.
!   --------
!      To read a GRIB-format vector into SPA3JB and SPA2JB, or into
!      SPA3 and SPA3. 

!      If LDJB==T then the input file is required to contain fields for
!      all variables in SPA3JB and SPA2JB. In addition, if "pbltop" is
!      present, the inout file should contain boundary-layer top.

!      If LDJB==F (deprecated) then thr following fields only are read:
!      vorticity, divergence, temperature, specific humidity, ozone (if
!      the model includes ozone, and this is not the RRKF), lnsp and
!      boundary-layer top (if "pbltop" is present).

!   Interface.
!   ----------

!      CALL READVEC (CDFILE)

!   Explicit Inputs:
!                     cdfile  -- name of file containing the vector
!                     ldjb    -- .TRUE. (default) => read into SPA3JB
!                                and SPA2JB (otherwise SPA3 and SPA2)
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMSC   , ONLY : NINTLEN
USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NUMP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP,     SPO3
USE YOMSPJB  , ONLY : SPA3JB   ,SPA2JB
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYLEVS   ,NPSP
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMTAG   , ONLY : MTAGREADVEC
USE YOMGRB   , ONLY : NGRBVO   ,NGRBD    ,NGRBT    ,NGRBQ    ,&
 & NGRBO3   ,NGRBLNSP ,NGRBBLH  
USE YOMSKF   , ONLY : LSKF
USE YOMGEM   , ONLY : NGPTOT
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV, JP_BLOCKING_STANDARD
USE YOMJG    , ONLY : SPJB_VARS_INFO, N_SPJB_VARS

IMPLICIT NONE

CHARACTER(LEN=*)           ,INTENT(IN)    :: CDFILE
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(OUT)   :: PRITZ 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(OUT)   :: PBLTOP(NGPTOT) 
LOGICAL           ,OPTIONAL,INTENT(IN)    :: LDJB

INTEGER(KIND=JPIM) :: jpgrblen

PARAMETER (jpgrblen=100000)
INTEGER(KIND=JPIM) :: isec0(2),isec1(512),isec2(512),isec3(2),isec4(512),&
 & igrib(jpgrblen),ipncodes, JFIELD
REAL(KIND=JPRB) ::    zsec2(512),zsec3(512),zfpdat(jpgrblen)
INTEGER(KIND=JPIM), ALLOCATABLE :: icodes(:)
LOGICAL :: LLJB
LOGICAL,   ALLOCATABLE :: llfound(:)

INTEGER(KIND=JPIM) :: iblen, icode, ierr, ifld, ileng, ilenp,&
 & ilev, infound, inwanted, iout, &
 & itag, iunit, iword, j, jget, &
 & jproc  

LOGICAL :: llwanted
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ircvgpf.intfb.h"
#include "isndgpf.intfb.h"

IF (LHOOK) CALL DR_HOOK('READVEC',0,ZHOOK_HANDLE)

IF (PRESENT(LDJB)) THEN
  LLJB=LDJB
ELSE
  LLJB=.TRUE.
ENDIF

if (LLJB) THEN
  inwanted=0
  DO JFIELD=1,N_SPJB_VARS
    IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      inwanted=inwanted+1
    ELSE
      inwanted=inwanted+NFLEVG
    ENDIF
  ENDDO

  if (PRESENT(pbltop) .AND. &
   &  .NOT.ANY(SPJB_VARS_INFO(:)%IGRIBCODE==NGRBBLH)) then
    ipncodes=N_SPJB_VARS+1
    ALLOCATE (icodes(ipncodes))
    icodes(1:ipncodes-1)=SPJB_VARS_INFO(:)%IGRIBCODE
    icodes(ipncodes) = NGRBBLH
    inwanted=inwanted+1
  else
    ipncodes=N_SPJB_VARS
    ALLOCATE (icodes(ipncodes))
    icodes(1:ipncodes)=SPJB_VARS_INFO(:)%IGRIBCODE
  endif

elseif (LSKF .OR. .NOT.ANY(SPJB_VARS_INFO(:)%IGRIBCODE==NGRBO3)) then
  if (PRESENT(pbltop)) then
    ipncodes=6
    ALLOCATE (icodes(ipncodes))
    icodes=(/NGRBVO,NGRBD,NGRBT,NGRBQ,NGRBLNSP,NGRBBLH/)
    inwanted = 4*NFLEVG +2  ! SKF doesn't read ozone.
  else
    ipncodes=5
    ALLOCATE (icodes(ipncodes))
    icodes=(/NGRBVO,NGRBD,NGRBT,NGRBQ,NGRBLNSP/)
    inwanted = 4*NFLEVG +1  ! SKF doesn't read ozone.
  endif
else
  if (PRESENT(pbltop)) then
    ipncodes=7
    ALLOCATE (icodes(ipncodes))
    icodes=(/NGRBVO,NGRBD,NGRBT,NGRBQ,NGRBO3,NGRBLNSP,NGRBBLH/)
    inwanted = 5*NFLEVG +2
  else
    ipncodes=6
    ALLOCATE (icodes(ipncodes))
    icodes=(/NGRBVO,NGRBD,NGRBT,NGRBQ,NGRBO3,NGRBLNSP/)
    inwanted = 5*NFLEVG +1
  endif
endif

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
    ELSEIF (ierr /= 0) then
      write (NULOUT,*) 'Error ',ierr,' in readvec, file=',cdfile
      call ABOR1 ('READVEC CAN''T READ FILE')
    endif

!--- decode GRIB sections 0,1 and 2

    ilenp = jpgrblen
    ileng = jpgrblen
    CALL GSTATS(1703,0)
    call GRIBEX (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,&
     & zfpdat,ilenp,igrib,ileng,iword,'I',ierr)  
    CALL GSTATS(1703,1)
    if (ierr > 0) then
      write (NULOUT,*) 'Error in readvec. GRIBEX returns code ',&
       & ierr,' for file ',cdfile  
      call ABOR1 ('READVEC CAN''T DECODE FILE')
    endif

!--- is this field wanted?

    ilev  = isec1(8)

    if (isec1(1)==128) then
      icode = isec1(6)
    else
      icode = isec1(6) + 1000*isec1(1)
    endif

    llwanted = .false.
    do j=1,ipncodes
      if (icode == icodes(j)) then
        llwanted=.true.
        EXIT
      endif
    enddo
    if (.not.llwanted) CYCLE reading_loop

    IF (LLJB) THEN
      ifld=0
      DO JFIELD=1,N_SPJB_VARS
        IF (icode==SPJB_VARS_INFO(JFIELD)%IGRIBCODE) THEN
          IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
            ifld = ifld+1
          ELSE
            ifld = ifld+ilev
          ENDIF
          EXIT
        ENDIF
        IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
          ifld=ifld+1
        ELSE
          ifld=ifld+NFLEVG
        ENDIF
      ENDDO
    ELSE
      if (icode == NGRBLNSP) then
        if (PRESENT(pbltop)) then
          ifld = inwanted-1
        else
          ifld = inwanted
        endif
      ELSEIF (icode == NGRBBLH) then
        ifld = inwanted
      else
        ifld = ilev+NFLEVG*(j-1)
      endif
    ENDIF

    infound = infound+1
    llfound(ifld) = .true.

!--- send the field to the other processes

    itag  = MTAGREADVEC + infound
    iblen = (iout + NINTLEN-1)/NINTLEN

    do jproc=2,NPROC
      CALL MPL_SEND(igrib(1:iblen),KDEST=NPRCIDS(jproc),KTAG=ITAG, &
       & KMP_TYPE=JP_BLOCKING_STANDARD,CDSTRING='READVEC:')  
    enddo

!--- decode and store in SPA3JB, SPA2JB, SPA3 or SPA2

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

IF (LHOOK) CALL DR_HOOK('READVEC',1,ZHOOK_HANDLE)

CONTAINS
SUBROUTINE DECODE

!--- decode GRIB

USE YOMGEM   , ONLY : NGPTOTMX ,NGPTOTG

INTEGER(KIND=JPIM) :: iasm0, ilevl, im, inm, inm2, jir, jmloc, jn, IFIELD
LOGICAL :: llocal
REAL(KIND=JPRB) :: zz, ZFLD(NGPTOTMX)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('READVEC:DECODE',0,ZHOOK_HANDLE)
ilenp = jpgrblen
ileng = jpgrblen
CALL GSTATS(1703,0)
call GRIBEX (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,&
 & zfpdat,ilenp,igrib,ileng,iword,'D',ierr)  
CALL GSTATS(1703,1)
if (ierr > 0) then
  write (NULOUT,*) 'Error in readvec. GRIBEX returns code ',&
   & ierr,' for file ',cdfile  
  call ABOR1 ('READVEC CAN''T DECODE FILE')
endif

ilev  = isec1(8)

if (isec1(1)==128) then
  icode = isec1(6)
else
  icode = isec1(6) + 1000*isec1(1)
endif

if (icode == NGRBBLH) then
  llocal=.true.
  ilevl=1
  if (isec4(1) /= NGPTOTG) then
    write (NULOUT,*) ' READVEC: expected ',NGPTOTG,' points, got ',isec4(1)
    call ABOR1 ('Boundary layer height is at the wrong resolution')
  endif
ELSEIF (icode == NGRBLNSP) then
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

!--- look up icode in SPA3JB and SPA2JB. If icode is boundary-layer top and
!---  boundary-layer top is not in SPA2JB, return IFIELD=N_SPJB_VARS+1

  IF (LLJB) THEN
    IFIELD=1
    DO
      IF (IFIELD>N_SPJB_VARS) THEN
        IF (icode/=NGRBBLH) CALL ABOR1 ('LOOKUP PROBLEM IN READVEC')
        EXIT
      ENDIF
      IF (icode==SPJB_VARS_INFO(IFIELD)%IGRIBCODE) EXIT
      IFIELD=IFIELD+1
    ENDDO
  ENDIF

!--- store in the required place, truncating or padding with zero as necessary

  if (icode == NGRBBLH) then
    if (MYPROC == 1) call ISNDGPF (zfpdat(1:NGPTOTG),ZFLD)
    call IRCVGPF (pbltop,ZFLD,1)
    IF (IFIELD<=N_SPJB_VARS) THEN
      do jmloc=1,NUMP
        im=MYMS(jmloc)
        iasm0 = 1+(isec2(2)+1   )*(isec2(2)+2   ) &
             & -(isec2(2)+1-im)*(isec2(2)+2-im)

        do jir=0,MIN(1,im)
!OCL NOVREC
          do jn=im,NSMAX
            inm  = NASM0(im)+(jn-im)*2+jir
            inm2 = iasm0    +(jn-im)*2+jir

            if (jn <= isec2(2)) then
              zz = zfpdat(inm2)
            else
              zz = 0.0_JPRB
            endif
            SPA2JB(inm,SPJB_VARS_INFO(IFIELD)%IPTJB) = zz
          enddo
        enddo
      enddo
    ENDIF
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
            zz = 0.0_JPRB
          endif

          IF (LLJB) THEN
            IF (SPJB_VARS_INFO(IFIELD)%L_IN_SPA2) THEN
              SPA2JB(inm,SPJB_VARS_INFO(IFIELD)%IPTJB) = zz
            ELSE
              SPA3JB(ilevl,inm,SPJB_VARS_INFO(IFIELD)%IPTJB) = zz
            ENDIF
          ELSE
!--- store in SPA3/SPA2 (retained for compatability with sv codes)
            if (icode == NGRBVO) then
              SPVOR(ilevl,inm) = zz
            ELSEIF (icode == NGRBD) then
              SPDIV(ilevl,inm) = zz
            ELSEIF (icode == NGRBT) then
              SPT  (ilevl,inm) = zz
            ELSEIF (icode == NGRBQ) then
              SPQ  (ilevl,inm) = zz
            ELSEIF (icode == NGRBO3) then
              SPO3 (ilevl,inm) = zz
            ELSEIF (icode == NGRBLNSP) then
              SPSP       (inm) = zz
            else
              continue
            endif
          ENDIF

        enddo
      enddo
    enddo
  endif

endif

IF (LHOOK) CALL DR_HOOK('READVEC:DECODE',1,ZHOOK_HANDLE)
END SUBROUTINE DECODE
END SUBROUTINE READVEC
