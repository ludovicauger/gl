SUBROUTINE WRITEOBA(KUNIT,CDUNIT,KADDR)

!**** SUBROUTINE WRITEOBA - WRITE-OUT OF OBS. (CMA) ARRAY

!        D. VASILJEVIC   ECMWF     20/01/1992

!     PURPOSE
!     -------

!        WRITE-OUT OF CMA ARRAY

!**   INTERFACE
!     ---------

!        CALL WRITEOBA(KUNIT,CDUNIT,KADDR)
!        WHERE KUNIT  = OBS. (CMA) ARRAY FILE NUMBER
!              CDUNIT = UNIT NAME
!              KADDR  = AN ADDRESS STARTING) OF OBS. (CMA) ARRAY

!        WRITEOBA IS CALLED FROM SUBROUTINE CVA1 ETC.

!     METHOD
!     ------


!     EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------

!        M. HAMRUD       16/09/95 : NEW CMA FORMAT
!        H. JARVINEN     20/09/95 : NEW CMA-FILE FORMAT
!        S. Saarinen     14/11/97 : Support for the new CMA I/O-library
!        S. Saarinen      4/11/98 : Explicit CMA flp validity check added
!        D.Dent          00-09-01 : MPE to MPL conversion
!        S. Saarinen     02/02/2001 : CCMA can now be created if LSCREEN

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMOBA   , ONLY : ROBSAR   ,ROBDD1   ,ROBDD2   ,MOBDD1   ,&
            &MOBDD2   ,COBDD1   ,COBDD2
USE YOMCMDDR , ONLY : NCD1AL   ,NLENCD1  ,NLENCD2
USE YOMCT0   , ONLY : NPROC    ,LSCREEN
USE YOMMP    , ONLY : LOCKIO   ,MYPROC   ,NPRCIDS  ,NCOMBFLEN
USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
USE YOMMPI   , ONLY : MINTET
USE YOMCUN   , ONLY : NCMA_IO
USE YOMDB
USE YOMVAR   , ONLY : LAVCGL
USE YOMANA   , ONLY : NANDAT, NANTIM
USE MPL_MODULE

IMPLICIT NONE


CHARACTER*(*) CDUNIT
INTEGER_M :: KUNIT,KADDR
REAL_B :: ZDDRS (NLENCD1+NLENCD2)
INTEGER_M :: IOLDSTAT, INUMBINS
INTEGER_M :: IPLEN(NPROC)
INTEGER_M :: INFO(34+2*NPROC)
INTEGER_M :: IBYTES_IN(2),IBYTES_OUT(2)
INTEGER_M,ALLOCATABLE :: IPKCMA(:)
INTEGER_M :: IERR,ILENDDRS,ILENROBS,IPKMETHOD,ILENPKCMA,IOFF
INTEGER_M :: ITAG,ILREC,IRET,IRETLOCK,IWHAT,IMAXLEN
INTEGER_M :: IMAXPKCMA,ICHUNKS,INEXT,IPT,ILEN,IEND,ILENBUF,ILENWRITE,II
INTEGER_M :: JROC,JCHUNK,J
INTEGER_M :: ioldebug, idummy, mpe_myrank
INTEGER_M :: iomode
INTEGER_M :: inf, itiny, inan, iflag, ienv
INTEGER_M :: itslots, ileft_margin, iright_margin
character(len=20) clenv
logical, save :: LLflpcheck = .FALSE.
logical, save :: LLfirst_time = .TRUE.
LOGICAL   :: LLSAVE, LLSWAPOUT, LLall_obs
REAL_B :: ZINFO

#include "openmp_obs.h"

!     ------------------------------------------------------------------


!*       1.       INITIAL DEFINITIONS

if (NCMA_IO == 1) then
  iomode = 1
else if (NCMA_IO == 2) then
  if (LLfirst_time) then
    CALL getenv('CMAFLP_CHECK', clenv)
    if (clenv == ' ') then
      LLflpcheck = .FALSE.
    else
      read(clenv,*) ienv
      LLflpcheck = (IAND(ienv,2) > 0)
    endif
    LLfirst_time = .FALSE.
  endif

  CALL CMA_GET_CONCAT_BYNAME(CDUNIT,IRET)
  if (IRET > 0) then
    iomode = 3
  else
    iomode = 2
  endif
else if (NCMA_IO == 3) then
!--ODB
  iomode = 4
else
  WRITE(NULERR,*) CDUNIT,' NCMA_IO =',NCMA_IO
  CALL ABOR1('WRITEOBA: Invalid NCMA_IO')
endif

!*          1.0   OPEN OBS. FILE
ILENDDRS = NLENCD1+NLENCD2
ILENROBS = MOBDD1(NCD1AL)

IF(iomode==2.OR.(MYPROC==NPROC.AND.iomode==3)) THEN
  CALL CMA_STAT(NULOUT, 1, IOLDSTAT)
!         if (mpe_myrank()==nproc) call cma_debug(1,ioldebug)
  CALL    CMA_OPEN(KUNIT,CDUNIT,'W',IRET)
  INUMBINS = IRET

  IF(INUMBINS < 1) THEN
    WRITE(NULERR,*) CDUNIT,' IRET=',IRET
    CALL ABOR1('WRITEOBA:PROBLEM OPENING CMAFILE')
  ENDIF
ELSEIF(iomode == 1) THEN
  CALL OLDCMA_OPEN(KUNIT,CDUNIT,'W',INFO,SIZE(INFO),IRET)

  IF(IRET /= 0) THEN
    WRITE(NULERR,*) CDUNIT,' IRET=',IRET
    CALL ABOR1('WRITEOBA:PROBLEM OPENING CMAFILE')
  ENDIF
ENDIF

IF(MYPROC == NPROC.AND.iomode == 3) THEN
  CALL CMA_IS_PACKED(KUNIT,IRET)
  IF(IRET < 0) THEN
    WRITE(NULERR,*)' CMA_IS_PACKED RETURNS ',IRET
    CALL ABOR1('WRITEOBA:ERROR IN CMA_IS_PACKED')
  ELSE
    IPKMETHOD=IRET
  ENDIF
ENDIF

CALL CONVDDR(-1,ZDDRS,&
 &MOBDD1(1),ROBDD1(1),COBDD1,&
 &MOBDD2(1),ROBDD2(1),COBDD2)

IF (iomode == 3) THEN

  IF(NPROC > 1) THEN
    ITAG = 1111199
    IF(MYPROC == NPROC) THEN
      DO JROC=1,NPROC-1
        CALL MPL_SEND(IPKMETHOD,KDEST=NPRCIDS(JROC),KTAG=ITAG, &
             &   CDSTRING='WRITEOBA:')
      ENDDO
    ELSE
      CALL MPL_RECV(IPKMETHOD,KSOURCE=NPRCIDS(NPROC),KTAG=ITAG, &
       & CDSTRING='WRITEOBA:')
    ENDIF
  ENDIF

!       Check for flp validity of the DDRs (if requested)

  if (LLflpcheck) then
    CALL cma_flpcheck(ZDDRS, ILENDDRS,iflag, 0,inf, itiny, inan)

    if (inf > 0.or. itiny > 0.or. inan > 0) then
      CALL cma_flperr(&
       &NULERR, 1, 100, 0,&
       &'WRITEOBA:cma2pcma(DDRs)', CDUNIT,&
       &ZDDRS, ILENDDRS,&
       &iflag, 0,&
       &0,&
       &inf, itiny, inan)
      CALL ABOR1('WRITEOBA: Invalid flps in DDRs')
    endif
  endif

!       Check for flp validity of the ROBSAR (if requested)

  if (LLflpcheck) then
    CALL cma_flpcheck(ROBSAR, ILENROBS,iflag, 0,inf, itiny, inan)

    if (inf > 0.or. itiny > 0.or. inan > 0) then
      CALL cma_flperr(&
       &NULERR, 1, 100, 0,&
       &'WRITEOBA:cma2pcma(ROBSAR)', CDUNIT,&
       &ROBSAR, ILENROBS,&
       &iflag, 0,&
       &0,&
       &inf, itiny, inan)
      CALL ABOR1('WRITEOBA: Invalid flps in ROBSAR')
    endif
  endif

  ILENPKCMA = (ILENDDRS+ILENROBS)*(NREALEN/NINTLEN)
  ALLOCATE(IPKCMA(ILENPKCMA))
  IOFF = 0
  CALL CMA2PCMA(IPKMETHOD,ZDDRS,ILENDDRS,IPKCMA(IOFF+1),&
   &ILENPKCMA,IBYTES_IN(1),IBYTES_OUT(1),IERR)
  IF(IERR /= 0) THEN
    WRITE(NULERR,*) 'CMA2PCMA (CALL 1) RETURNS IERR=',IERR
    CALL ABOR1('WRITEOBA : ERROR IN CMA2PCMA')
  ENDIF
  IOFF = IBYTES_OUT(1)/NINTLEN
  CALL CMA2PCMA(IPKMETHOD,ROBSAR(KADDR),ILENROBS,IPKCMA(IOFF+1),&
   &ILENPKCMA-IOFF,IBYTES_IN(2),IBYTES_OUT(2),IERR)
  IF(IERR /= 0) THEN
    WRITE(NULERR,*) 'CMA2PCMA (CALL 2) RETURNS IERR=',IERR
    CALL ABOR1('WRITEOBA : ERROR IN CMA2PCMA')
  ENDIF

  IPLEN(MYPROC) = IBYTES_OUT(1)/NINTLEN+IBYTES_OUT(2)/NINTLEN

  IF(NPROC > 1) THEN
    ITAG = 11112
    IF(MYPROC == NPROC) THEN
      DO JROC=1,NPROC-1
        CALL MPL_RECV(IPLEN(JROC:JROC),KSOURCE=NPRCIDS(JROC),KTAG=ITAG, &
         & CDSTRING='WRITEOBA:')
      ENDDO
    ELSE
      CALL MPL_SEND(IPLEN(MYPROC:MYPROC),KDEST=NPRCIDS(NPROC),KTAG=ITAG, &
             &   CDSTRING='WRITEOBA:')
    ENDIF
  ENDIF

  IF(MYPROC == NPROC) THEN
    INFO(1:32) = 0
    INFO(33) = 1
    INFO(34) = NPROC
    II = 34
    DO J=NPROC,1,-1
      INFO(II+1) = J
      INFO(II+2) = IPLEN(J) * nintlen
      II = II+2
    ENDDO
    CALL CMA_INFO(KUNIT,INFO,SIZE(INFO),IRET)
    IF(IRET < 0) THEN
      WRITE(NULERR,*) ' IRET=',IRET,' INFO ',INFO
      CALL ABOR1('WRITEOBA:PROBLEM IN CMA_INFO')
    ENDIF
  ENDIF

ENDIF

!*          1.1   WRITE DDRS


IF (LOCKIO) CALL MPE_LOCK  (0, IRETLOCK)

IF(iomode == 2) THEN
  CALL    CMA_WRITE(KUNIT,ZDDRS,ILENDDRS,      IRET)
  IF(IRET /= ILENDDRS) THEN
    WRITE(NULOUT,'(2A,I8,A,I8)')&
     &' WRCMADDR : PROBLEM WRITING CMAFILE ',&
     &CDUNIT,' IRET=',IRET ,' ILENDDRS=',ILENDDRS
    CALL ABOR1('WRCMADDR: ABOR1 CALLED')
  ENDIF
ELSEIF(iomode == 1) THEN
  CALL OLDCMA_WRITE(KUNIT,ZDDRS,ILENDDRS,IWHAT,IRET)
  IF(IRET /= ILENDDRS) THEN
    WRITE(NULOUT,'(2A,I8,A,I8)')&
     &' WRCMADDR : PROBLEM WRITING CMAFILE ',&
     &CDUNIT,' IRET=',IRET ,' ILENDDRS=',ILENDDRS
    CALL ABOR1('WRCMADDR: ABOR1 CALLED')
  ENDIF
ELSEIF(iomode == 4) THEN
!--ODB
  IRET = 0
  CALL GETDB('DDRS', 1, IRET, INFO, 0,ZINFO,0, &
              -1, -1, -1, -1, -1)
  IF(IRET /= ILENDDRS) THEN
    WRITE(NULERR,*) CDUNIT,' IRET=',IRET ,' ILENDDRS=',ILENDDRS
    CALL ABORTDB('WRITEOBA','PROBLEM READING DDRS FROM ODB',IRET)
  ENDIF

  ROBDDR(1:ILENDDRS,MDB_BULKDATA_AT_DDRS) = ZDDRS(1:ILENDDRS)
  
  IRET = 0
  CALL PUTDB('DDRS', 1, IRET, INFO, 0,ZINFO,0)
  IF(IRET /= ILENDDRS) THEN
    WRITE(NULERR,*) CDUNIT,' IRET=',IRET ,' ILENDDRS=',ILENDDRS
    CALL ABORTDB('WRITEOBA','PROBLEM WRITING DDRS TO ODB',IRET)
  ENDIF
ENDIF

IF (LOCKIO) CALL MPE_UNLOCK(0, IRETLOCK)


!*          1.2   WRITE OBS. (CMA) ARRAY FILE

IWHAT   = -1
ILENBUF = MOBDD1(NCD1AL)

IF (LOCKIO) CALL MPE_LOCK  (0, IRETLOCK)
IF(MYPROC == NPROC.AND.iomode == 3) THEN
  CALL CMA_WRITEI(KUNIT,IPKCMA,IPLEN(MYPROC),IRET)
  DEALLOCATE(IPKCMA)
ELSEIF(iomode == 2) THEN
  CALL    CMA_WRITE(KUNIT,ROBSAR(KADDR),ILENBUF,      IRET)
ELSEIF(iomode == 1) THEN
  CALL OLDCMA_WRITE(KUNIT,ROBSAR(KADDR),ILENBUF,IWHAT,IRET)
ELSEIF(iomode == 4) THEN
!--ODB
  IRET = 0
ENDIF

IF (LOCKIO) CALL MPE_UNLOCK(0, IRETLOCK)

IF( .NOT. (iomode == 3.AND. MYPROC /= NPROC)) THEN
  IF(IRET < 0) THEN
    WRITE(NULERR,'(3A,I8)') ' WRITEOBA:PROBLEM WRITING CMAFILE ',&
     &CDUNIT,' IRET=',IRET
    CALL ABOR1('WRITEOBA: ABOR1 CALLED')
  ELSE
    ILENWRITE = IRET
    WRITE(NULOUT,'(A,I8,A)')' WRITEOBA : ',IRET,' DP WORDS WRITTEN '
  ENDIF
ENDIF

IF(iomode == 3.AND. NPROC > 1) THEN
  IMAXLEN = NCOMBFLEN*NREALEN/NINTLEN
  IF(MYPROC == NPROC) THEN
    IMAXPKCMA = MAXVAL(IPLEN)
    ALLOCATE(IPKCMA(IMAXPKCMA))
    DO JROC=NPROC-1,1,-1
      ILENBUF = IPLEN(JROC)
      ICHUNKS = (ILENBUF-1)/IMAXLEN+1
      DO JCHUNK=1,ICHUNKS
        CALL MPL_SEND(INEXT,KDEST=NPRCIDS(JROC),KTAG=ITAG, &
             &   CDSTRING='WRITEOBA:')
        IPT=1+(JCHUNK-1)*IMAXLEN
        ILEN=MIN(IMAXLEN,ILENBUF-(JCHUNK-1)*IMAXLEN)
        IEND=IPT+ILEN-1
        CALL MPL_RECV(IPKCMA(IPT:IEND),KSOURCE=NPRCIDS(JROC),KTAG=ITAG, &
         & KOUNT=ILREC,CDSTRING='WRITEOBA:')
        IF(ILREC /= ILEN) THEN
          WRITE(NULERR,*) JROC,JCHUNK,ILEN,ILREC
          CALL ABOR1(' WRITEOBA : MESSAGE INCORRECT LENGHT')
        ENDIF
      ENDDO
      CALL CMA_WRITEI(KUNIT,IPKCMA,ILENBUF,IRET)
      IF(IRET < 0) THEN
        WRITE(NULERR,*) ' WRITEOBA:PROBLEM WRITING CMAFILE ',&
         &CDUNIT,' IRET=',IRET,' PROCESSOR ',JROC
        CALL ABOR1('WRITEOBA: ERROR IN CMA_WRITEI')
      ENDIF
    ENDDO
  ELSE
    ILENBUF = IPLEN(MYPROC)
    ICHUNKS=(ILENBUF-1)/IMAXLEN+1
    DO JCHUNK=1,ICHUNKS
      CALL MPL_RECV(INEXT,KSOURCE=NPRCIDS(NPROC),KTAG=ITAG, &
       & CDSTRING='WRITEOBA:')
      IPT=1+(JCHUNK-1)*IMAXLEN
      ILEN=MIN(IMAXLEN,ILENBUF-(JCHUNK-1)*IMAXLEN)
      IEND=IPT+ILEN-1
      CALL MPL_SEND(IPKCMA(IPT:IEND),KDEST=NPRCIDS(NPROC),KTAG=ITAG, &
             &   CDSTRING='WRITEOBA:')
    ENDDO
  ENDIF
ENDIF

IF(iomode == 3.AND. NPROC > 1) THEN
  IF(MYPROC == NPROC) THEN
    DO JROC=NPROC-1,1,-1
      CALL MPL_SEND(INEXT,KDEST=NPRCIDS(JROC),KTAG=ITAG, &
             &   CDSTRING='WRITEOBA:')
    enddo
  ELSE
    CALL MPL_RECV(INEXT,KSOURCE=NPRCIDS(NPROC),KTAG=ITAG, &
     & CDSTRING='WRITEOBA:')
  ENDIF
ENDIF

IF(ALLOCATED(IPKCMA)) DEALLOCATE(IPKCMA)


!*          2.0   CLOSE OBS. FILE

IF(iomode == 2.OR.(MYPROC == NPROC.AND.iomode == 3)) THEN
  CALL    CMA_CLOSE(KUNIT,IRET)
  IF(IRET /= 0) THEN
    WRITE(NULERR,*) CDUNIT,' IRET=',IRET
    CALL ABOR1('WRITEOBA:PROBLEM CLOSING CMAFILE')
  ENDIF
ELSEIF(iomode == 1) THEN

  CALL OLDCMA_CLOSE(KUNIT,IRET)
  IF(IRET /= 0) THEN
    WRITE(NULERR,*) CDUNIT,' IRET=',IRET
    CALL ABOR1('WRITEOBA:PROBLEM CLOSING CMAFILE')
  ENDIF
ELSEIF(iomode == 4) THEN
!--ODB
  LLSAVE = .TRUE.
!== fce-calc : do NOT update into the file
  if (LAVCGL) LLSAVE = .FALSE.

  if (LSCREEN) then
!-- Create CCMA directly while in Screening & ECMA is still 
!   (partially perhaps) in memory

    CALL getenv('ODB_CCMA_CREATE_DIRECT', clenv)
    ienv = 0
    if (clenv /= ' ') read(clenv,*) ienv

    if (ienv == 1) then
!--   Do create CCMA

      CALL getenv('ODB_CCMA_TSLOTS', clenv)
      itslots = 1
      if (clenv /= ' ') read(clenv,*) itslots

      CALL getenv('ODB_CCMA_LEFT_MARGIN', clenv)
      ileft_margin = 0
      if (clenv /= ' ') read(clenv,*) ileft_margin

      CALL getenv('ODB_CCMA_RIGHT_MARGIN', clenv)
      iright_margin = 0
      if (clenv /= ' ') read(clenv,*) iright_margin

      CALL STOREDB(-1) ! Save ECMA (whatever was still in memory; all pools)

      LLall_obs = .FALSE.
      LLSAVE    = .TRUE.
      LLSWAPOUT = .TRUE.
      CALL SHUFFLE_ODB(NULOUT, LLall_obs, LLSAVE, LLSWAPOUT, &
                       NANDAT, NANTIM, &
                       ileft_margin, iright_margin, &
                       itslots, &
                       NPROC, 1)
    endif
  endif ! if (LSCREEN) then ...

  CALL CLOSEDB(LLSAVE)  
  WRITE(NULOUT,'('' *** WRITEOBA; DB IS CLOSED '')')
  CALL FLUSH(NULOUT)
ENDIF

!*          2.1   UPDATE ADDRESSES

KADDR          =   KADDR + ILENWRITE

!        IF (MPL_MYRANK()==nproc) CALL CMA_DEBUG(IOLDEBUG, IDUMMY)
!     ------------------------------------------------------------------
RETURN
END SUBROUTINE WRITEOBA

