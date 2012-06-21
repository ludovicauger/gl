      SUBROUTINE WRITEOBA(KUNIT,CDUNIT,KFNUM,KADDR)

!**** SUBROUTINE WRITEOBA - WRITE-OUT OF OBS. (CMA) ARRAY

!        D. VASILJEVIC   ECMWF     20/01/1992

!     PURPOSE
!     -------

!        WRITE-OUT OF CMA ARRAY

!**   INTERFACE
!     ---------

!        CALL WRITEOBA(KUNIT,CDUNIT,KFNUM,KADDR)
!        WHERE KUNIT  = OBS. (CMA) ARRAY FILE NUMBER
!              CDUNIT = UNIT NAME
!              KFNUM  = TIME SLOT NO.??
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
!        S. Saarinen    4/11/98 : Explicit CMA flp validity check added

!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMOBA   , ONLY : ROBSAR   ,ROBDD1   ,ROBDD2   ,MOBDD1   ,
     &            MOBDD2   ,COBDD1   ,COBDD2
      USE YOMCMDDR , ONLY : NCD1AL   ,NLENCD1  ,NLENCD2
      USE YOMCT0   , ONLY : NPROC
      USE YOMMP    , ONLY : LOCKIO   ,MYPROC   ,NPRCIDS  ,NCOMBFLEN
      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
      USE YOMMPI   , ONLY : MINTET
      USE YOMCUN   , ONLY : NCMA_IO

      IMPLICIT NONE

      CHARACTER*(*) CDUNIT
      INTEGER KUNIT,KFNUM,KADDR
      REAL ZDDRS (NLENCD1+NLENCD2)
      INTEGER IOLDSTAT, INUMBINS
      INTEGER IPLEN(NPROC)
      INTEGER INFO(34+2*NPROC)
      INTEGER IBYTES_IN(2),IBYTES_OUT(2)
      INTEGER,ALLOCATABLE :: IPKCMA(:)
      INTEGER IERR,ILENDDRS,ILENROBS,IPKMETHOD,ILENPKCMA,IOFF
      INTEGER ITAG,ILREC,IRECVID,ITAGR,IRET,IRETLOCK,IWHAT,IMAXLEN
      INTEGER IMAXPKCMA,ICHUNKS,INEXT,IPT,ILEN,ILENBUF,ILENWRITE,II
      INTEGER JROC,JCHUNK,J
      integer ioldebug, idummy, mpe_myrank
      integer iomode
      integer inf, itiny, inan, iflag, ienv
      character(len=20) chenv
      logical, save :: LLflpcheck = .FALSE.
      logical, save :: LLfirst_time = .TRUE.

!     ------------------------------------------------------------------


!*       1.       INITIAL DEFINITIONS

      if (NCMA_IO == 1) then
         iomode = 1
      else if (NCMA_IO == 2) then
         if (LLfirst_time) then
            CALL getenv('CMAFLP_CHECK', chenv)
            if (chenv == ' ') then
               LLflpcheck = .FALSE.
            else
               read(chenv,*) ienv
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
      else
         WRITE(NULERR,*) CDUNIT,' NCMA_IO =',NCMA_IO
         CALL ABOR1('WRITEOBA: Invalid NCMA_IO')
      endif

!*          1.0   OPEN OBS. FILE
      ILENDDRS = NLENCD1+NLENCD2
      ILENROBS = MOBDD1(NCD1AL,KFNUM)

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

      CALL CONVDDR(-1,ZDDRS,
     & MOBDD1(1,KFNUM),ROBDD1(1,KFNUM),COBDD1(KFNUM),
     & MOBDD2(1,KFNUM),ROBDD2(1,KFNUM),COBDD2(KFNUM))
      
      IF (iomode == 3) THEN

        IF(NPROC > 1) THEN
          ITAG = 1111199
          IF(MYPROC == NPROC) THEN
            DO JROC=1,NPROC-1
              CALL MPE_SEND(IPKMETHOD,1,MINTET,NPRCIDS(JROC),
     &         ITAG,0,0,0,IERR)
              IF(IERR<0) CALL ABOR1('WRITEOBA : ERROR IN MPE_RECV 1')
            ENDDO
          ELSE
            CALL MPE_RECV(IPKMETHOD,1,MINTET,NPRCIDS(NPROC),
     &       ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR) 
            IF(IERR < 0) CALL ABOR1('WRITEOBA : ERROR IN MPE_SEND 1')
          ENDIF
        ENDIF

!       Check for flp validity of the DDRs (if requested)

        if (LLflpcheck) then
           CALL cma_flpcheck(
     &          ZDDRS, ILENDDRS,
     &          iflag, 0,
     &          inf, itiny, inan)
           
           if (inf > 0 .or. itiny > 0 .or. inan > 0) then
              CALL cma_flperr(
     &             NULERR, 1, 100, 0,
     &             'WRITEOBA:cma2pcma(DDRs)', CDUNIT,
     &             ZDDRS, ILENDDRS,
     &             iflag, 0,
     &             0,
     &             inf, itiny, inan)
              CALL ABOR1('WRITEOBA: Invalid flps in DDRs')
           endif
        endif

!       Check for flp validity of the ROBSAR (if requested)

        if (LLflpcheck) then
           CALL cma_flpcheck(
     &          ROBSAR, ILENROBS,
     &          iflag, 0,
     &          inf, itiny, inan)
           
           if (inf > 0 .or. itiny > 0 .or. inan > 0) then
              CALL cma_flperr(
     &             NULERR, 1, 100, 0,
     &             'WRITEOBA:cma2pcma(ROBSAR)', CDUNIT,
     &             ROBSAR, ILENROBS,
     &             iflag, 0,
     &             0,
     &             inf, itiny, inan)
              CALL ABOR1('WRITEOBA: Invalid flps in ROBSAR')
           endif
        endif

        ILENPKCMA = (ILENDDRS+ILENROBS)*(NREALEN/NINTLEN)
        ALLOCATE(IPKCMA(ILENPKCMA))
        IOFF = 0
        CALL CMA2PCMA(IPKMETHOD,ZDDRS,ILENDDRS,IPKCMA(IOFF+1),
     &   ILENPKCMA,IBYTES_IN(1),IBYTES_OUT(1),IERR)
        IF(IERR /= 0) THEN
          WRITE(NULERR,*) 'CMA2PCMA (CALL 1) RETURNS IERR=',IERR
          CALL ABOR1('WRITEOBA : ERROR IN CMA2PCMA')
        ENDIF
        IOFF = IBYTES_OUT(1)/NINTLEN
        CALL CMA2PCMA(IPKMETHOD,ROBSAR(KADDR),ILENROBS,IPKCMA(IOFF+1),
     &   ILENPKCMA-IOFF,IBYTES_IN(2),IBYTES_OUT(2),IERR)
        IF(IERR /= 0) THEN
          WRITE(NULERR,*) 'CMA2PCMA (CALL 2) RETURNS IERR=',IERR
          CALL ABOR1('WRITEOBA : ERROR IN CMA2PCMA')
        ENDIF

        IPLEN(MYPROC) = IBYTES_OUT(1)/NINTLEN+IBYTES_OUT(2)/NINTLEN

        IF(NPROC > 1) THEN
          ITAG = 11112
          IF(MYPROC == NPROC) THEN
            DO JROC=1,NPROC-1
              CALL MPE_RECV(IPLEN(JROC),1,MINTET,NPRCIDS(JROC),
     &         ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
              IF(IERR<0) CALL ABOR1('WRITEOBA : ERROR IN MPE_RECV 2')
            ENDDO
          ELSE
            CALL MPE_SEND(IPLEN(MYPROC),1,MINTET,NPRCIDS(NPROC),
     &       ITAG,0,0,0,IERR) 
            IF(IERR < 0) CALL ABOR1('WRITEOBA : ERROR IN MPE_SEND 2')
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
          WRITE(NULOUT,'(2A,I8,A,I8)')
     &     ' WRCMADDR : PROBLEM WRITING CMAFILE ',
     &     CDUNIT,' IRET=',IRET ,' ILENDDRS=',ILENDDRS
          CALL ABOR1('WRCMADDR: ABOR1 CALLED')
        ENDIF
      ELSEIF(iomode == 1) THEN
        CALL OLDCMA_WRITE(KUNIT,ZDDRS,ILENDDRS,IWHAT,IRET)
        IF(IRET /= ILENDDRS) THEN
          WRITE(NULOUT,'(2A,I8,A,I8)')
     &     ' WRCMADDR : PROBLEM WRITING CMAFILE ',
     &     CDUNIT,' IRET=',IRET ,' ILENDDRS=',ILENDDRS
          CALL ABOR1('WRCMADDR: ABOR1 CALLED')
        ENDIF
      ENDIF

      IF (LOCKIO) CALL MPE_UNLOCK(0, IRETLOCK)


!*          1.2   WRITE OBS. (CMA) ARRAY FILE

      IWHAT   = -1
      ILENBUF = MOBDD1(NCD1AL,KFNUM)

      IF (LOCKIO) CALL MPE_LOCK  (0, IRETLOCK)
      IF(MYPROC == NPROC.AND.iomode == 3) THEN
        CALL CMA_WRITEI(KUNIT,IPKCMA,IPLEN(MYPROC),IRET)
        DEALLOCATE(IPKCMA)
      ELSEIF(iomode == 2) THEN
        CALL    CMA_WRITE(KUNIT,ROBSAR(KADDR),ILENBUF,      IRET)
      ELSEIF(iomode == 1) THEN
        CALL OLDCMA_WRITE(KUNIT,ROBSAR(KADDR),ILENBUF,IWHAT,IRET)
      ENDIF

      IF (LOCKIO) CALL MPE_UNLOCK(0, IRETLOCK)

      IF( .NOT. (iomode == 3 .AND. MYPROC /= NPROC)) THEN
        IF(IRET < 0) THEN
          WRITE(NULERR,'(3A,I8)') ' WRITEOBA:PROBLEM WRITING CMAFILE ',
     &     CDUNIT,' IRET=',IRET
          CALL ABOR1('WRITEOBA: ABOR1 CALLED')
        ELSE
          ILENWRITE = IRET
          WRITE(NULOUT,'(A,I8,A)')' WRITEOBA : ',IRET,
     &     ' DP WORDS WRITTEN '
        ENDIF
      ENDIF

      IF(iomode == 3 .AND. NPROC > 1) THEN
        IMAXLEN = NCOMBFLEN*NREALEN/NINTLEN
        IF(MYPROC == NPROC) THEN
          IMAXPKCMA = MAXVAL(IPLEN)
          ALLOCATE(IPKCMA(IMAXPKCMA))
          DO JROC=NPROC-1,1,-1
            ILENBUF = IPLEN(JROC)
            ICHUNKS = (ILENBUF-1)/IMAXLEN+1
            DO JCHUNK=1,ICHUNKS
              CALL MPE_SEND(INEXT,1,MINTET,NPRCIDS(JROC),
     &         ITAG,0,0,0,IERR) 
              IF(IERR < 0) CALL ABOR1(' WRITEOBA : ERROR IN MPE_SEND')
              IPT=1+(JCHUNK-1)*IMAXLEN
              ILEN=MIN(IMAXLEN,ILENBUF-(JCHUNK-1)*IMAXLEN)
              CALL MPE_RECV(IPKCMA(IPT),ILEN,MINTET,NPRCIDS(JROC),
     &         ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
              IF(IERR < 0) CALL ABOR1(' WRITEOBA : ERROR IN MPE_RECV')
              IF(ILREC /= ILEN) THEN
                WRITE(NULERR,*) JROC,JCHUNK,ILEN,ILREC
                CALL ABOR1(' WRITEOBA : MESSAGE INCORRECT LENGHT')
              ENDIF
            ENDDO
            CALL CMA_WRITEI(KUNIT,IPKCMA,ILENBUF,IRET)
            IF(IRET < 0) THEN
              WRITE(NULERR,*) ' WRITEOBA:PROBLEM WRITING CMAFILE ',
     &         CDUNIT,' IRET=',IRET,' PROCESSOR ',JROC
              CALL ABOR1('WRITEOBA: ERROR IN CMA_WRITEI')
            ENDIF
          ENDDO
        ELSE
          ILENBUF = IPLEN(MYPROC)
          ICHUNKS=(ILENBUF-1)/IMAXLEN+1
          DO JCHUNK=1,ICHUNKS
            CALL MPE_RECV(INEXT,1,MINTET,NPRCIDS(NPROC),
     &       ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
            IF(IERR < 0) CALL ABOR1(' WRITEOBA : ERROR IN MPE_RECV')
            IPT=1+(JCHUNK-1)*IMAXLEN
            ILEN=MIN(IMAXLEN,ILENBUF-(JCHUNK-1)*IMAXLEN)
            CALL MPE_SEND(IPKCMA(IPT),ILEN,MINTET,NPRCIDS(NPROC),
     &       ITAG,0,0,0,IERR) 
            IF(IERR < 0) CALL ABOR1(' WRITEOBA : ERROR IN MPE_SEND')
          ENDDO
        ENDIF
      ENDIF

      IF(iomode == 3 .AND. NPROC > 1) THEN
        IF(MYPROC == NPROC) THEN
          DO JROC=NPROC-1,1,-1
            CALL MPE_SEND(INEXT,1,MINTET,NPRCIDS(JROC),
     &       ITAG,0,0,0,IERR) 
            IF(IERR < 0) CALL ABOR1(' WRITEOBA : ERROR IN MPE_SEND')
          enddo
        ELSE
            CALL MPE_RECV(INEXT,1,MINTET,NPRCIDS(NPROC),
     &       ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
            IF(IERR < 0) CALL ABOR1(' WRITEOBA : ERROR IN MPE_RECV')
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
      ENDIF

!*          2.1   UPDATE ADDRESSES

      KADDR          =   KADDR + ILENWRITE

!        IF (MPE_MYRANK()==nproc) CALL CMA_DEBUG(IOLDEBUG, IDUMMY)
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE WRITEOBA


