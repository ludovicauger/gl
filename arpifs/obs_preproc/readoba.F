      SUBROUTINE READOBA(KUNIT,CDUNIT,KFNUM,KADDR)

!*    ROUTINE TO READ AND EXTRACT OBSERVATIONS FROM OBS. (CMA) ARRAY
!     FILE

!          PER UNDEN         ECMWF          11/4 1989
!          DRASKO VASILJEVIC                06/03/1990

!**   METHOD
!     ------

!      THE OBS. (CMA) ARRAY FILE IS READ.

!**   INTERFACE
!     ---------

!     CALL READOBA(KUNIT,CDUNIT,KFNUM,KADDR)
!        WHERE KUNIT  = OBS. (CMA) ARRAY FILE NUMBER
!              CDUNIT = UNIT NAME
!              KFNUM  = TIME SLOT NO.??
!              KADDR  = AN ADDRESS STARTING) OF OBS. (CMA) ARRAY

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!        D. VASILJEVIC 23/05/91 : INTRODUCTION OF PROPER TIME SLOTS
!        D. VASILJEVIC 19/02/92 : INTRODUCTION OF OBS. FILE NAMES
!        H. JARVINEN   95/09/20 : NEW CMA- FILE FORMAT
!        M. HAMRUD     16/09/95 : NEW CMA FORMAT
!        M.HAMRUD      15/10/96 : 4-D VAR
!        S. Saarinen   14/11/97 : Support for the new CMA I/O-library
!        S. Saarinen    4/11/98 : Explicit CMA flp validity check added

!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LMESSP   ,NPROC    ,NPRINTLEV,LALLOPR
      USE YOMDIMO  , ONLY : NOBSLN
      USE YOMOBA   , ONLY : ROBSAR   ,ROBDD1   ,ROBDD2   ,MOBDD1   ,
     &            MOBDD2   ,COBDD1   ,COBDD2
      USE YOMECTAB , ONLY : NTSLLEN
      USE YOMCMDDR , ONLY : NLENCD1  ,NLENCD2  ,NCD1AL   ,NCD1NF,
     &            NLEND1I  ,NLEND2I  ,NLEND1R  ,NLEND2R
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMMP    , ONLY : LOCKIO   ,MYPROC   ,NPRCIDS  ,NCOMBFLEN
      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
      USE YOMMPI   , ONLY : MINTET   ,MREALT
      USE YOMCUN   , ONLY : NCMA_IO

      IMPLICIT NONE
      INTEGER KUNIT,KFNUM,KADDR
      CHARACTER*(*) CDUNIT
      REAL ZDDRS (NLENCD1+NLENCD2)
      INTEGER INFO(34+2*NPROC)
      INTEGER IOLDSTAT
      LOGICAL LLP
      INTEGER IRETLOCK,IRET,IRET2,ILENDDRS,IMAXLEN,IERR,ITAG,ILENBUF
      INTEGER ICHUNKS,ILREC,INEXT,IRECVID,ITAGR,ILEN,IPT,IWHAT,IOBFNUM
      INTEGER IU,ILENREAD
      INTEGER JROC,JCHUNK
      REAL,ALLOCATABLE :: ZOBSAR(:)
      integer ioldebug, idummy, mpe_myrank
      integer IOMODE
      integer IS_PACKED, iplenmax, iplen(NPROC), J, II, IPKRET
      INTEGER,ALLOCATABLE :: IPKCMA(:)
      integer IBYTES_IN,IBYTES_OUT
      integer inf, itiny, inan, iflag, ienv
      character(len=20) chenv
      logical, save :: LLflpcheck = .FALSE.
      logical, save :: LLfirst_time = .TRUE.

!     ------------------------------------------------------------------
!*       1.       INITIAL DEFINITIONS
!                 -------------------

      IF (NCMA_IO == 1) THEN
        IOMODE = 1
      ELSE IF (NCMA_IO == 2) THEN
        if (LLfirst_time) then
          CALL getenv('CMAFLP_CHECK', chenv)
          if (chenv == ' ') then
             LLflpcheck = .FALSE.
          else
             read(chenv,*) ienv
             LLflpcheck = (IAND(ienv,1) > 0)
          endif
          LLfirst_time = .FALSE.
        endif

        CALL CMA_GET_CONCAT_BYNAME(CDUNIT,IRET)
        IF (IRET > 0) THEN
          IOMODE = 3
        ELSE
          IOMODE = 2
        ENDIF
      ELSE
        WRITE(NULERR,*) CDUNIT,' NCMA_IO =',NCMA_IO
        CALL ABOR1('READOBA: INVALID NCMA_IO')
      ENDIF

!*          1.0   OPEN OBS. FILE

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT
      ILENDDRS = NLENCD1+NLENCD2

      IF (LOCKIO) CALL MPE_LOCK  (0, IRETLOCK)

      IF(IOMODE==2.OR.(MYPROC==1.AND.IOMODE==3)) THEN
        CALL CMA_STAT(NULOUT, 1, IOLDSTAT)
!        IF (MPE_MYRANK()==1) CALL CMA_DEBUG(1, IOLDEBUG)
        IRET = 0
        CALL CMA_ATTACH(KUNIT,CDUNIT,'R',IRET)
        IRET2 = 0
        INFO(:) = 0
        CALL CMA_INFO(KUNIT,INFO,SIZE(INFO),IRET2)
        IF(IRET.LT.1 .or. IRET2.NE.SIZE(INFO)) THEN
          WRITE(NULERR,*) CDUNIT,' IRET & IRET2=',IRET, IRET2
          CALL ABOR1('READOBA: PROBLEM OPENING CMAFILE')
        ENDIF
!DBG       IF (MPE_MYRANK()==1) CALL CMA_DEBUG(IOLDEBUG, IDUMMY)
        IF(INFO(2).NE.ILENDDRS) THEN
          WRITE(NULERR,*) CDUNIT,' INFO=',INFO
          CALL ABOR1('READOBA: FUNNY DDR LENGTH')
        ENDIF
      ELSEIF(IOMODE == 1) THEN
        CALL OLDCMA_OPEN(KUNIT,CDUNIT,'R',INFO,SIZE(INFO),IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULERR,*) CDUNIT,' IRET & IRET2=',IRET, IRET2
          CALL ABOR1('READOBA: PROBLEM OPENING CMAFILE')
        ENDIF
        IF(INFO(2).NE.ILENDDRS) THEN
          WRITE(NULERR,*) CDUNIT,' INFO=',INFO
          CALL ABOR1('READOBA: FUNNY DDR LENGTH')
        ENDIF
      ENDIF

      IF (LOCKIO) CALL MPE_UNLOCK(0, IRETLOCK)

!*          1.1   READ IN CMA-FILES FOR ALL OTHER PROCESSORS
      
      IF(IOMODE == 3 .AND. NPROC > 1) THEN

!                Negotiate the packing mode     
        ITAG=7777
        if (myproc == 1) then
          CALL CMA_IS_PACKED(KUNIT,IS_PACKED)
          DO JROC=NPROC,2,-1
            CALL MPE_SEND(IS_PACKED,1,MINTET,NPRCIDS(JROC),
     &                    ITAG,0,0,0,IERR)
            IF(IERR < 0) 
     &      CALL ABOR1(' READOBA : ERR IN MPE_SEND(IS_PACKED)')
          ENDDO
        else
          CALL MPE_RECV(IS_PACKED,1,MINTET,NPRCIDS(1),
     &                  ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
          IF(IERR < 0) 
     &    CALL ABOR1(' READOBA : ERR IN MPE_RECV(IS_PACKED)')
        endif

!                If packed, then get the PE-wise (packed) chunk sizes
        if (is_packed > 0) then
          ITAG=7778
          IPLEN(:) = 0
          if (myproc == 1) then
            II = 34
            do JROC=1,NPROC
               J = INFO(II+1)
               iplen(J) = INFO(II+2) / nintlen
               II = II+2
            enddo
            iplenmax = maxval(iplen)
            DO JROC=2,NPROC
              CALL MPE_SEND(IPLEN(JROC),1,MINTET,NPRCIDS(JROC),
     &                      ITAG,0,0,0,IERR) 
              IF(IERR < 0) 
     &        CALL ABOR1(' READOBA : ERR IN MPE_SEND(IPLEN)')
            ENDDO
          else
            CALL MPE_RECV(iplenmax,1,MINTET,NPRCIDS(1),
     &                    ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
            IF(IERR < 0) 
     &      CALL ABOR1(' READOBA : ERR IN MPE_RECV(IPLENMAX)')
            IPLEN(MYPROC) = iplenmax
          endif
          ALLOCATE(IPKCMA(iplenmax))
        endif

        ITAG=6666
        if (is_packed > 0) then
          IMAXLEN = NCOMBFLEN*NREALEN/NINTLEN
        else
          IMAXLEN = NCOMBFLEN
        endif

        IF(MYPROC == 1) THEN
          if (is_packed > 0) then
!           Since we have already called the CMA_INFO(), the
!           very first DDRs have implicitly been read in.
!           Therefore, the very first CMA_READI() should read
!           slightly less data than the rest of the calls.

            CALL CMA_GET_DDRS(KUNIT,ZDDRS,ILENDDRS,IRET)

            CALL CMA2PCMA(
     &           is_packed,ZDDRS,ILENDDRS,
     &           IPKCMA, size(IPKCMA),
     &           IBYTES_IN,IBYTES_OUT,IRET)

            IF(IRET /= 0) THEN
              WRITE(NULERR,*) 'CMA2PCMA RETURNS IRET=',IRET
              CALL ABOR1('READOBA : ERROR IN CMA2PCMA')
            ENDIF
            
            IPT = IBYTES_OUT/NINTLEN

            DO JROC=NPROC,2,-1
              ILENBUF = IPLEN(JROC) - IPT
              if(ILENBUF.GT.0) THEN
                CALL CMA_READI(KUNIT, IPKCMA(IPT + 1), ILENBUF, IRET)
                IF(IRET.NE.ILENBUF) THEN
                  WRITE(NULERR,*) 
     &                  CDUNIT,' JROC=',JROC,
     &                  ' IRET=',IRET,' ILENBUF=',ILENBUF
                  CALL ABOR1(
     &                  'READOBA:PROBLEM READING CMAFILE PACKED MSG')
                ENDIF
              endif
              ILENBUF = IPLEN(JROC)
              ICHUNKS = (ILENBUF-1)/IMAXLEN+1
              DO JCHUNK=1,ICHUNKS
                CALL MPE_RECV(INEXT,1,MINTET,NPRCIDS(JROC),
     &                        ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
                IF(IERR < 0) 
     &               CALL ABOR1(' READOBA : ERR IN MPE_RECV(1/PKCMA)')
                ILEN=MIN(IMAXLEN,ILENBUF-(JCHUNK-1)*IMAXLEN)
                IPT=1+(JCHUNK-1)*IMAXLEN
                CALL MPE_SEND(IPKCMA(IPT),ILEN,MINTET,NPRCIDS(JROC),
     &                        ITAG,0,0,0,IERR) 
                IF(IERR < 0) 
     &               CALL ABOR1(' READOBA : ERR IN MPE_SEND(1/PKCMA)')
              ENDDO
              IPT = 0
            ENDDO
          else
            DO JROC=NPROC,2,-1
              CALL CMA_GET_DDRS(KUNIT,ZDDRS,ILENDDRS,IRET)
              IF(IRET.NE.ILENDDRS) THEN
                WRITE(NULERR,*) 
     &                CDUNIT,' JROC=',JROC,
     &                ' IRET=',IRET,' ILENDDRS=',ILENDDRS
                CALL ABOR1('READOBA:PROBLEM READING CMAFILE DDRs')
              ENDIF
              CALL MPE_SEND(ZDDRS,ILENDDRS,MREALT,NPRCIDS(JROC),
     &                      ITAG,0,0,0,IERR) 
              IF(IERR < 0) CALL ABOR1(' READOBA : ERR IN MPE_SEND(0)')
              ILENBUF = INT(ZDDRS(NCD1AL))
              IF(ILENBUF.GT.0) THEN
                ALLOCATE(ZOBSAR(ILENBUF))
                CALL CMA_READ(KUNIT,ZOBSAR,ILENBUF,IRET)
                IF(IRET.LT.0) THEN
                  WRITE(NULERR,*) CDUNIT,' IRET=',IRET,' JROC= ',JROC
                  CALL ABOR1('READOBA:PROBLEM READING CMAFILE ')
                ENDIF
                ICHUNKS = (ILENBUF-1)/IMAXLEN+1
                DO JCHUNK=1,ICHUNKS
                  CALL MPE_RECV(INEXT,1,MINTET,NPRCIDS(JROC),
     &                          ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
                  IF(IERR < 0) 
     &                 CALL ABOR1(' READOBA : ERR IN MPE_RECV(1)')
                  ILEN=MIN(IMAXLEN,ILENBUF-(JCHUNK-1)*IMAXLEN)
                  IPT=1+(JCHUNK-1)*IMAXLEN
                  CALL MPE_SEND(ZOBSAR(IPT),ILEN,MREALT,NPRCIDS(JROC),
     &                          ITAG,0,0,0,IERR) 
                  IF(IERR < 0) 
     &                 CALL ABOR1(' READOBA : ERR IN MPE_SEND(1)')
                ENDDO
                DEALLOCATE(ZOBSAR)
              ENDIF
            ENDDO
          endif
        ELSE
          if (is_packed > 0) then
            ILENBUF = IPLEN(MYPROC)
            IF(ILENBUF.GT.0) THEN
              ICHUNKS=(ILENBUF-1)/IMAXLEN+1
              DO JCHUNK=1,ICHUNKS
                CALL MPE_SEND(INEXT,1,MINTET,NPRCIDS(1),
     &                        ITAG,0,0,0,IERR)
                IF(IERR < 0) 
     &               CALL ABOR1(' READOBA : ERROR IN MPE_SEND(3/PKCMA)')
                IPT=1+(JCHUNK-1)*IMAXLEN
                ILEN=MIN(IMAXLEN,ILENBUF-(JCHUNK-1)*IMAXLEN)
                CALL MPE_RECV(IPKCMA(IPT),ILEN,MINTET,NPRCIDS(1),
     &                        ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR) 
                IF(IERR < 0) 
     &               CALL ABOR1(' READOBA : ERROR IN MPE_RECV(3/PKCMA)')
                IF(ILREC /= ILEN) THEN
                  WRITE(NULERR,*) MYPROC,JCHUNK,ILEN,ILREC
                  CALL ABOR1(' READOBA : MESSAGE INCORRECT LENGTH')
                ENDIF
              ENDDO
            ENDIF
c234567890c234567890c234567890c234567890c234567890c234567890c234567890--
!           Unpack DDRs

            CALL pcma2cma(
     &           IPKCMA, IPLEN(MYPROC),
     &           ZDDRS, size(ZDDRS),
     &           IPKRET, IRET)

            if (IRET /= size(ZDDRS)) then
              WRITE(NULERR,*) MYPROC,' IRET=',IRET,
     &              ' IPKRET=',IPKRET,
     &              ' IPLEN(MYPROC)=',IPLEN(MYPROC),
     &              ' IPT=',IPT
              CALL ABOR1(' READOBA : UNABLE TO UNPACK DDRs')
            endif

!           Check for flp validity of the DDRs (if requested)

            if (LLflpcheck) then
               CALL cma_flpcheck(
     &              ZDDRS, size(ZDDRS),
     &              iflag, 0,
     &              inf, itiny, inan)
               
               if (inf > 0 .or. itiny > 0 .or. inan > 0) then
                  CALL cma_flperr(
     &                 NULERR, 1, 100, 0,
     &                 'READOBA:pcma2cma(DDRs)', CDUNIT,
     &                 ZDDRS, size(ZDDRS),
     &                 iflag, 0,
     &                 0,
     &                 inf, itiny, inan)
                  CALL ABOR1('READOBA: Invalid flps in DDRs')
               endif
            endif

!           Unpack CMA-data

            IPT = IPKRET

            ILENBUF = INT(ZDDRS(NCD1AL))
            IF(ILENBUF.GT.0) THEN
              ALLOCATE(ROBSAR(ILENBUF))
              CALL pcma2cma(
     &             IPKCMA(IPT+1), IPLEN(MYPROC) - IPT,
     &             ROBSAR, size(ROBSAR),
     &             IPKRET, IRET)

              if (IRET /= size(ROBSAR) .or.
     &            IPKRET /= IPLEN(MYPROC) - IPT) then
                WRITE(NULERR,*) MYPROC,' IRET=',IRET,
     &                ' IPKRET=',IPKRET,
     &                ' IPLEN(MYPROC)=',IPLEN(MYPROC),
     &                ' IPT=',IPT
                CALL ABOR1(' READOBA : UNABLE TO UNPACK CMA-data')
              endif
              WRITE(NULOUT,'(A,I8,A)')' READOBA : ',ILENBUF,
     &              ' DP WORDS UNPACKED INTO ROBSAR'

!           Check for flp validity of the ROBSAR (if requested)

              if (LLflpcheck) then
                 CALL cma_flpcheck(
     &                ROBSAR, size(ROBSAR),
     &                iflag, 0,
     &                inf, itiny, inan)
                 
                 if (inf > 0 .or. itiny > 0 .or. inan > 0) then
                    CALL cma_flperr(
     &                   NULERR, 1, 100, 0,
     &                   'READOBA:pcma2cma(ROBSAR)', CDUNIT,
     &                   ROBSAR, size(ROBSAR),
     &                   iflag, 0,
     &                   0,
     &                   inf, itiny, inan)
                    CALL ABOR1('READOBA: Invalid flps in ROBSAR')
                 endif
              endif

            ENDIF
          else
            CALL MPE_RECV(ZDDRS,ILENDDRS,MREALT,NPRCIDS(1),
     &                    ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR) 
            IF(IERR < 0) CALL ABOR1(' READOBA : ERROR IN MPE_RECV(2)')
            IF(ILREC /= ILENDDRS) THEN
              WRITE(NULERR,*) 'ILENDDRS,ILREC ',ILENDDRS,ILREC
              CALL ABOR1(' READOBA : MESSAGE INCORRECT LENGTH')
            ENDIF
            ILENBUF = INT(ZDDRS(NCD1AL))
            IF(ILENBUF.GT.0) THEN
              ALLOCATE(ROBSAR(ILENBUF))
              ICHUNKS=(ILENBUF-1)/IMAXLEN+1
              DO JCHUNK=1,ICHUNKS
                CALL MPE_SEND(INEXT,1,MINTET,NPRCIDS(1),
     &                        ITAG,0,0,0,IERR)
                IF(IERR < 0) 
     &               CALL ABOR1(' READOBA : ERROR IN MPE_SEND(3)')
                IPT=1+(JCHUNK-1)*IMAXLEN
                ILEN=MIN(IMAXLEN,ILENBUF-(JCHUNK-1)*IMAXLEN)
                CALL MPE_RECV(ROBSAR(IPT),ILEN,MREALT,NPRCIDS(1),
     &                        ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR) 
                IF(IERR < 0) 
     &               CALL ABOR1(' READOBA : ERROR IN MPE_RECV(3)')
                IF(ILREC /= ILEN) THEN
                  WRITE(NULERR,*) JROC,JCHUNK,ILEN,ILREC
                  CALL ABOR1(' READOBA : MESSAGE INCORRECT LENGTH')
                ENDIF
              ENDDO
              WRITE(NULOUT,'(A,I8,A)')' READOBA : ',ILENBUF,
     &              ' DP WORDS RECEIVED INTO ROBSAR'
            ENDIF
          endif
        ENDIF
      ENDIF

      if (allocated(IPKCMA)) deallocate(IPKCMA)

!*          1.1   READ DDRS

      IF(IOMODE==2.OR.(MYPROC==1.AND.IOMODE==3)) THEN
        CALL CMA_GET_DDRS(KUNIT,ZDDRS,ILENDDRS,IRET)
        IF(IRET.NE.ILENDDRS) THEN
          WRITE(NULERR,*) CDUNIT,' IRET=',IRET ,' ILENDDRS=',ILENDDRS
          CALL ABOR1('RDCMADDR:PROBLEM READING CMAFILE')
        ENDIF
      ELSEIF(IOMODE == 1) THEN
        IWHAT = 0
        IF (LOCKIO) CALL MPE_LOCK  (0,IRETLOCK)
        CALL OLDCMA_READ(KUNIT,ZDDRS,ILENDDRS,IWHAT,IRET)
        IF (LOCKIO) CALL MPE_UNLOCK(0,IRETLOCK)
        IF(IRET.NE.ILENDDRS) THEN
          WRITE(NULERR,*) CDUNIT,' IRET=',IRET ,' ILENDDRS=',ILENDDRS
          CALL ABOR1('RDCMADDR:PROBLEM READING CMAFILE')
        ENDIF
      ENDIF

      IF(.NOT.ALLOCATED(MOBDD1)) THEN
        IOBFNUM=INT(ZDDRS(NCD1NF))
        ALLOCATE(MOBDD1(NLEND1I,IOBFNUM))
        IF(LLP)WRITE(IU,9) 'MOBDD1   ',SIZE(MOBDD1   ),SHAPE(MOBDD1   )
        ALLOCATE(MOBDD2(NLEND2I,IOBFNUM))
        IF(LLP)WRITE(IU,9) 'MOBDD2   ',SIZE(MOBDD2   ),SHAPE(MOBDD2   )
        ALLOCATE(ROBDD1(NLEND1R,IOBFNUM))
        IF(LLP)WRITE(IU,9) 'ROBDD1   ',SIZE(ROBDD1   ),SHAPE(ROBDD1   )
        ALLOCATE(ROBDD2(NLEND2R,IOBFNUM))
        IF(LLP)WRITE(IU,9) 'ROBDD2   ',SIZE(ROBDD2   ),SHAPE(ROBDD2   )
        ALLOCATE(COBDD1(IOBFNUM))
        IF(LLP)WRITE(IU,9) 'COBDD1   ',SIZE(COBDD1   ),SHAPE(COBDD1   )
        ALLOCATE(COBDD2(IOBFNUM))
        IF(LLP)WRITE(IU,9) 'COBDD2   ',SIZE(COBDD2   ),SHAPE(COBDD2   )
      ENDIF

      CALL CONVDDR(1,ZDDRS,
     &             MOBDD1(1,KFNUM),ROBDD1(1,KFNUM),COBDD1(KFNUM),
     &             MOBDD2(1,KFNUM),ROBDD2(1,KFNUM),COBDD2(KFNUM))

      IF(.NOT.ALLOCATED(ROBSAR)) THEN
        ALLOCATE(ROBSAR(INT(ZDDRS(NCD1AL))))
        IF(LLP)WRITE(IU,9) 'ROBSAR   ',SIZE(ROBSAR   ),SHAPE(ROBSAR   )
      ENDIF

      IF (LOCKIO) CALL MPE_LOCK  (0, IRETLOCK)
      IF(MYPROC == 1.AND.IOMODE == 3) THEN
        ILENBUF = INT(ZDDRS(NCD1AL))
        IF(ILENBUF.GT.0) THEN
          CALL CMA_READ(KUNIT,ROBSAR(KADDR),ILENBUF,      IRET)
        ENDIF
      ELSEIF(IOMODE == 2) THEN
        ILENBUF = INT(ZDDRS(NCD1AL))
        IF(ILENBUF.GT.0) THEN
          CALL CMA_READ(KUNIT,ROBSAR(KADDR),ILENBUF,      IRET)
        ENDIF
      ELSEIF(IOMODE == 1) THEN
        IWHAT   = -1
        ILENBUF = NOBSLN-KADDR+1
        CALL OLDCMA_READ(KUNIT,ROBSAR(KADDR),ILENBUF,IWHAT,IRET)
      ENDIF
      IF (LOCKIO) CALL MPE_UNLOCK(0, IRETLOCK)

      IF( .NOT. (IOMODE == 3 .AND. MYPROC /= 1)) THEN
        IF(IRET.LT.0) THEN
          WRITE(NULERR,*) CDUNIT,' IRET=',IRET
          CALL ABOR1('READOBA:PROBLEM READING CMAFILE ')
        ELSE
          ILENREAD=IRET
          WRITE(NULOUT,'(A,I8,A)')' READOBA : ',ILENREAD,
     &          ' DP WORDS READ INTO ROBSAR'
        ENDIF
      ENDIF

!*          2.0   CLOSE OBS. FILE

      IF(IOMODE == 2.OR.(MYPROC == 1 .AND. IOMODE == 3)) THEN
        CALL    CMA_CLOSE(KUNIT,IRET)
        IF(IRET /= 0) THEN
          WRITE(NULERR,*) CDUNIT,' IRET=',IRET
          CALL ABOR1('READOBA:PROBLEM CLOSING CMAFILE')
        ENDIF
      ELSEIF(IOMODE == 1) THEN
        CALL OLDCMA_CLOSE(KUNIT,IRET)
        IF(IRET /= 0) THEN
          WRITE(NULERR,*) CDUNIT,' IRET=',IRET
          CALL ABOR1('READOBA:PROBLEM CLOSING CMAFILE')
        ENDIF
      ENDIF

!*          2.1   UPDATE ADDRESSES

      IF(.NOT.LMESSP) THEN
        NTSLLEN(KFNUM) =   ILENREAD
      ENDIF
      KADDR          =   KADDR + ILENREAD

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     
!    -------------------------------------------------------------------
      RETURN
      END SUBROUTINE READOBA
