      SUBROUTINE RD_OBS_BOXES

!**** SUBROUTINE RD_OBS_BOXES - READ OBS_BOXES FILE

!     PURPOSE
!     -------
!       EXTRACT FROM THE OBS_BOXES FILE GLOBAL INFORMATION NEEDED
!       ABOUT THE CONTENTS OF THE CMAFILES

!     INTERFACE
!     ---------
!       CALL RD_OBS_BOXES

!     METHOD
!     ------

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------
!        M. HAMRUD   96-04-20 : ORIGINAL (ECMWF)
!        M. HAMRUD   15/10/96 : 4-D VAR
!        M. HAMRUD   25/10/97 : Message passing 
!        E.ANDERSSON   03/07/98 : Global number of TOVS data
!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBTOT   ,NOBSLN   ,NOBTOTG  ,NACTIM   ,
     &            NOBTOTM  ,NOBTOV   ,NOBSCA   ,NOBNTV   ,NOBTOVG  ,
     &            NOBTOVBP ,NOBTOVMX
      USE YOMCT0   , ONLY : NSTOP    ,NPROC    ,NPRINTLEV,LALLOPR  ,
     &            LCANARI
      USE YOMMP    , ONLY : MYPROC   ,NPRCIDS
      USE YOMLUN   , ONLY : NULOUT   ,NULTMP   ,NULERR
      USE YOMCOCTP , ONLY : NOOBST   ,NSYNOP   ,NAIREP   ,NSATOB   ,
     &            NDRIBU   ,NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,
     &            NSCATT
      USE YOMECTAB , ONLY : NTSLPT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOBG ,
     &            NTSLTOBM ,NTSLLEN  ,NTSLTOV  ,NTSLTOVOFF,NTSLNTV  ,
     &            NTSLNTVOFF,NTSLSCA ,NTSLSCAOFF,NTSLMLO  ,NTSLOTNO
      USE YOMGLOBS , ONLY : NOBTOTP  ,NTSLTOBP
      USE YOMDMOBA , ONLY : ROBLATNW ,ROBLONNW ,ROBLATSE  ,ROBLONSE
      USE YOMMPI   , ONLY : MINTET   ,MREALT
      USE YOMTAG   , ONLY : MTAGROB
      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCUN   , ONLY : NCMA_IO

      IMPLICIT NONE

      INTEGER IOBTOTPAT(NPROC),ILENCMAPAT(NPROC)
      INTEGER IOBSTYPAT(NPROC,NOOBST)
      INTEGER ITSLTOBG(NACTIM),ITSLLENG(NACTIM)
      INTEGER ITSLTOB(NPROC,NACTIM),ITSLLEN(NPROC,NACTIM)
      INTEGER ITSLOFF(NPROC,NACTIM)
      INTEGER IOBSTYP(NPROC,NACTIM,NOOBST)
      INTEGER IBUF(3+2*NPROC+NPROC*NOOBST+2*NACTIM+3*NACTIM*NPROC+
     &             NPROC*NACTIM*NOOBST)
      REAL    ZPOS(NPROC,4) ! Corners of obs area for Canari
      LOGICAL LLP,LL4DVAR
      INTEGER IU,IOMASTER,ITAG,IZ,ITAG2
      INTEGER IACTIM    ! Total # of timeslots
      INTEGER IOBTOTGAT ! Total # of obs in all CMA files
      INTEGER ITOTLEN   ! Total length of all CMA files
      INTEGER IPROC,IPROCA,IPROCB ! # of procs; nprocA & nprocB
      INTEGER ILROTYP,IUROTYP ! Obstype range
      INTEGER ITSLOT,IIPROC,IIPROCA,IIPROCB
      INTEGER I,ILEN,IERR,IBLEN,IMSGLEN,ISENDR,ITAGR,ILCAN,IMSGLEN2
      INTEGER ITOTOBS,IOFFOBS,IOFFTOT,IOFFTOV,IOFFNTV,IOFFSCA
      INTEGER IGSUM(3)
      INTEGER JROC,JTS,J

      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE


!     ------------------------------------------------------------------
!*       1.    READ AND EXTRACT INFO FROM OBS_BOXES.
!              ------------------------------------

!*       1.O   ALLOCATE ARRAYS

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT
      WRITE(NULOUT,*) ' ENTER RD_OBS_BOXES'
      ALLOCATE(NOBTOTP(NPROC))
      IF(LLP)WRITE(IU,9) 'NOBTOTP ',SIZE(NOBTOTP),SHAPE(NOBTOTP)
      ALLOCATE(NTSLTOBP(NPROC,NACTIM))
      IF(LLP)WRITE(IU,9) 'NTSLTOBP',SIZE(NTSLTOBP),SHAPE(NTSLTOBP)
      IF (LCANARI) THEN
        ALLOCATE(ROBLATNW(NPROC))
        ALLOCATE(ROBLONNW(NPROC))
        ALLOCATE(ROBLATSE(NPROC))
        ALLOCATE(ROBLONSE(NPROC))
        IF(LLP)WRITE(IU,9) 'ROBLATNW',SIZE(ROBLATNW),SHAPE(ROBLATNW)
        IF(LLP)WRITE(IU,9) 'ROBLONNW',SIZE(ROBLONNW),SHAPE(ROBLONNW)
        IF(LLP)WRITE(IU,9) 'ROBLATSE',SIZE(ROBLATNW),SHAPE(ROBLATSE)
        IF(LLP)WRITE(IU,9) 'ROBLONSE',SIZE(ROBLONNW),SHAPE(ROBLONSE)
      ENDIF

      LL4DVAR = NSTOP.GT.1
      IOMASTER = 1
      ITAG = MTAGROB
      ITAG2= MTAGROB+1
      IBLEN = SIZE(IBUF)
      ILCAN=NPROC*4

!*       1.1   OPEN FILE

      IF (MYPROC.EQ.IOMASTER) THEN
        OPEN(NULTMP,ACTION='READ',STATUS='OLD',FILE='obs_boxes')

!*       1.2   EXTRACT INFO

        READ(NULTMP,*) IACTIM,IOBTOTGAT,ITOTLEN
        IF (IACTIM.NE.NACTIM) THEN
          WRITE(NULERR,'(A,I4,A)')
     &          '  RD_OBS_BOXES:NACTIM INCONSISTENCY ',IACTIM,NACTIM
          CALL ABOR1(' RD_OBS_BOXES:NACTIM INCONSISTENCY')
        ENDIF
        READ(NULTMP,*) IPROC,IPROCA,IPROCB
        IF (IPROC.NE.NPROC) THEN
          WRITE(NULERR,'(A,I4,A)')
     &          '  RD_OBS_BOXES: NUMBER OF CMA FILES ',IPROC,
     &          ' NOT CONSISTENT WITH NPROC'
          CALL ABOR1(' RD_OBS_BOXES:WRONG NO CMA FILES')
        ENDIF
        READ(NULTMP,*) ILROTYP,IUROTYP
        READ(NULTMP,*)
        READ(NULTMP,*)
        DO JROC = 1 , NPROC
          READ(NULTMP,*) IIPROC,IIPROCA,IIPROCB
     &                  ,IOBTOTPAT(IIPROC),ILENCMAPAT(IIPROC)
          READ(NULTMP,*) (IOBSTYPAT(IIPROC,J),J=1,IUROTYP)
        ENDDO
        IF (LL4DVAR) THEN
          DO JTS = 1 , NACTIM
            READ(NULTMP,*) ITSLOT,ITSLTOBG(JTS),ITSLLENG(JTS)
            READ(NULTMP,*)
            READ(NULTMP,*)
            READ(NULTMP,*)
            DO JROC = 1 , NPROC
              READ(NULTMP,*) IIPROC,ITSLTOB(JROC,JTS),
     &                       ITSLLEN(JROC,JTS),ITSLOFF(JROC,JTS)
              READ(NULTMP,*) (IOBSTYP(JROC,JTS,J),J=1,IUROTYP)
            ENDDO
          ENDDO
        ENDIF
        IF (LCANARI) THEN
          READ(NULTMP,*) IZ,IZ,IZ
          READ(NULTMP,*)
          READ(NULTMP,*)
          READ(NULTMP,*)
          DO JROC = 1 , NPROC
            READ(NULTMP,*) IZ,IZ,IZ,IZ,(ZPOS(JROC,J),J=1,4)
            READ(NULTMP,*) (IZ,J=1,IUROTYP)
          ENDDO
        ENDIF

        CLOSE(NULTMP)

!      ------------------------------------------------------------------
!*        2.    MESSAGE PASSING.
!               ---------------
  
        IF (NPROC.GT.1) THEN

!*        2.1   Fill send buffer

          IBUF(1) = IOBTOTGAT
          IBUF(2) = ILROTYP
          IBUF(3) = IUROTYP
          I = 3
          DO JROC = 1 , NPROC
            I=I+1
            IBUF(I)=IOBTOTPAT(JROC)
            I=I+1
            IBUF(I)=ILENCMAPAT(JROC)
            DO J = 1 , IUROTYP
              I=I+1
              IBUF(I)=IOBSTYPAT(JROC,J)
            ENDDO
          ENDDO
          IF (LL4DVAR) THEN
            DO JTS = 1 , NACTIM
              I=I+1
              IBUF(I)=ITSLTOBG(JTS)
              I=I+1
              IBUF(I)=ITSLLENG(JTS)
              DO JROC = 1 , NPROC
                I=I+1
                IBUF(I)=ITSLTOB(JROC,JTS)
                I=I+1
                IBUF(I)=ITSLLEN(JROC,JTS)
                I=I+1
                IBUF(I) = ITSLOFF(JROC,JTS)
                DO J = 1 , IUROTYP
                  I=I+1
                  IBUF(I)=IOBSTYP(JROC,JTS,J)
                ENDDO
              ENDDO
            ENDDO
          ENDIF
          ILEN=I
          IF (ILEN.GT.IBLEN) THEN
            WRITE(NULERR,*)' ILEN=',ILEN,' IBLEN=',IBLEN
            CALL ABOR1('RD_OBS_BOXES: BUFFER TOO SMALL')
          ENDIF

!*        2.2   Send to all other processors

          DO JROC = 2 , NPROC
            CALL MPE_SEND(IBUF,ILEN,MINTET,NPRCIDS(JROC),ITAG,0,0,
     &                    0,IERR)
            IF (IERR.LT.0)
     &           CALL ABOR1(' RD_OBS_BOXES : ERROR IN MPE_SEND IBUF')
            IF (LCANARI) THEN
              CALL MPE_SEND(ZPOS,ILCAN,MREALT,NPRCIDS(JROC),ITAG2,
     &                      0,0,0,IERR)
              IF (IERR.LT.0)
     &             CALL ABOR1(' RD_OBS_BOXES : ERROR IN MPE_SEND ZPOS')
            ENDIF
          ENDDO
        ENDIF

      ELSEIF (NPROC.GT.1) THEN

!*        2.3   Receive from processor 1

        CALL MPE_RECV(IBUF,IBLEN,MINTET,NPRCIDS(IOMASTER),ITAG,0,
     &                0,0,IMSGLEN,ISENDR,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' RD_OBS_BOXES : ERROR IN MPE_RECV')
        IF (LCANARI) THEN
          CALL MPE_RECV(ZPOS,ILCAN,MREALT,NPRCIDS(IOMASTER),ITAG2,
     &                  0,0,0,IMSGLEN2,ISENDR,ITAGR,IERR)
          IF (IERR.LT.0)
     &         CALL ABOR1(' RD_OBS_BOXES : ERROR IN MPE_RECV ZPOS')
        ENDIF

!*        2.4   Unpack received message
  
        IOBTOTGAT = IBUF(1)
        ILROTYP = IBUF(2)
        IUROTYP = IBUF(3)
        I = 3
        DO JROC = 1 , NPROC
          I=I+1
          IOBTOTPAT(JROC)=IBUF(I)
          I=I+1
          ILENCMAPAT(JROC)=IBUF(I)
          DO J = 1 , IUROTYP
            I=I+1
            IOBSTYPAT(JROC,J)=IBUF(I)
          ENDDO
        ENDDO
        IF (LL4DVAR) THEN
          DO JTS = 1 , NACTIM
            I=I+1
            ITSLTOBG(JTS)=IBUF(I)
            I=I+1
            ITSLLENG(JTS)=IBUF(I)
            DO JROC = 1 , NPROC
              I=I+1
              ITSLTOB(JROC,JTS)=IBUF(I)
              I=I+1
              ITSLLEN(JROC,JTS)=IBUF(I)
              I=I+1
              ITSLOFF(JROC,JTS)=IBUF(I)
              DO J = 1 , IUROTYP
                I=I+1
                IOBSTYP(JROC,JTS,J)=IBUF(I)
              ENDDO
            ENDDO
          ENDDO
        ENDIF
        IF (I.NE.IMSGLEN) THEN
          WRITE(NULERR,*)' I=',I,' IMSGLEN=',IMSGLEN
          CALL ABOR1('RD_OBS_BOXES: RECIEVED MESSAGE OF WRONG LENGTH')
        ENDIF
      ENDIF
                
!     ------------------------------------------------------------------
!*       3.    SAVE INFORMATION.
!              ----------------

      WRITE(NULOUT,*) ' IOBTOTGAT=',IOBTOTGAT,' IOBTOTPAT=',IOBTOTPAT
      WRITE(NULOUT,*) ' IOBSTYPAT (my proc.) ',
     &                (IOBSTYPAT(MYPROC,J),J=1,IUROTYP)

      IF (LL4DVAR) THEN

!*       3.1   4-D var specific

        DO JTS = 1 , NACTIM
          NTSLMLO(JTS) = ITSLLEN(MYPROC,JTS)
          NTSLTOB(JTS) = ITSLTOB(MYPROC,JTS)
          NTSLLEN(JTS) = ITSLLEN(MYPROC,JTS)
          NTSLSCA(JTS) = IOBSTYP(MYPROC,JTS,NSCATT)
          NTSLTOV(JTS) = IOBSTYP(MYPROC,JTS,NSATEM)
          NTSLNTV(JTS) =
     &     IOBSTYP(MYPROC,JTS,NSYNOP) + IOBSTYP(MYPROC,JTS,NAIREP) +
     &     IOBSTYP(MYPROC,JTS,NSATOB) + IOBSTYP(MYPROC,JTS,NDRIBU) +
     &     IOBSTYP(MYPROC,JTS,NTEMP)  + IOBSTYP(MYPROC,JTS,NPILOT) +
     &     IOBSTYP(MYPROC,JTS,NPAOB)
          ITOTOBS = NTSLNTV(JTS) + NTSLSCA(JTS) + NTSLTOV(JTS)
          IF (ITOTOBS.NE.NTSLTOB(JTS)) THEN
            WRITE(NULERR,'(A,I8,2A,I8,A,I4)') 
     &            ' TOTAL NUMB. OF OBS. ',NTSLTOB(JTS),' NOT EQUAL ',
     &            ' TO SUM OF SUBSETS ', ITOTOBS,' FOR TIMESLOT ',JTS
            CALL ABOR1('RD_OBS_BOXES: ITOTOBS.NE.NTSLTOB(JTS)')
          ENDIF
          NOBSLN  = ILENCMAPAT(MYPROC)
          NOBTOT  = IOBTOTPAT(MYPROC)
          NOBTOTG = IOBTOTGAT
          NOBTOTM = MAXVAL(IOBTOTPAT)
          DO JROC = 1 , NPROC
            NOBTOTP(JROC) = IOBTOTPAT(JROC)
            NTSLTOBP(JROC,JTS) = ITSLTOB(JROC,JTS)
          ENDDO
          NTSLTOBG(JTS) = SUM(NTSLTOBP(:,JTS))
          NTSLTOBM(JTS) = MAXVAL(NTSLTOBP(:,JTS))
          WRITE(NULOUT,'(A,I5,A,I10)') 'TIMESLOT: ',JTS,
     &     ' GLOBAL NO OF OBS/TIMESLOT AND FOR EACH PROC ',NTSLTOBG(JTS)
          WRITE(NULOUT,'(10I8)') (NTSLTOBP(JROC,JTS),JROC=1,NPROC) 
        ENDDO
        NOBNTV  = SUM(NTSLNTV(1:NACTIM))
        NOBSCA  = SUM(NTSLSCA(1:NACTIM))
        NOBTOV  = SUM(NTSLTOV(1:NACTIM))
      ELSE

!*       3.2   CANARI specific

! memorize  the (lat,lon) of the obs area corners (NW and SE)
        IF (LCANARI) THEN
          DO JROC = 1 , NPROC
            ROBLATNW(JROC) = ZPOS(JROC,1)
            ROBLONNW(JROC) = ZPOS(JROC,2)
            ROBLATSE(JROC) = ZPOS(JROC,3)
            ROBLONSE(JROC) = ZPOS(JROC,4)
          ENDDO
        ENDIF

!*       3.3   3-D var specific

        NTSLMLO(1) = ILENCMAPAT(MYPROC)
        NTSLTOB(1) = IOBTOTPAT(MYPROC)
        NTSLLEN(1) = ILENCMAPAT(MYPROC) 
        NTSLSCA(1) = IOBSTYPAT(MYPROC,NSCATT)
        NTSLTOV(1) = IOBSTYPAT(MYPROC,NSATEM)
        NTSLNTV(1) =
     &   IOBSTYPAT(MYPROC,NSYNOP) + IOBSTYPAT(MYPROC,NAIREP) +
     &   IOBSTYPAT(MYPROC,NSATOB) + IOBSTYPAT(MYPROC,NDRIBU) +
     &   IOBSTYPAT(MYPROC,NTEMP)  + IOBSTYPAT(MYPROC,NPILOT) +
     &   IOBSTYPAT(MYPROC,NPAOB)
        ITOTOBS = NTSLNTV(1) + NTSLSCA(1) + NTSLTOV(1)
        IF (ITOTOBS.NE.NTSLTOB(1)) THEN
          WRITE(NULERR,'(A,I8,2A,I8)') 
     &          ' TOTAL NUMB. OF OBS. ',NTSLTOB(1),' NOT EQUAL ',
     &          ' TO SUM OF SUBSETS ', ITOTOBS
          CALL ABOR1('RD_OBS_BOXES: ITOTOBS.NE.NTSLTOB(1)')
        ENDIF
        NOBSLN  = NTSLLEN(1)
        NOBTOT  = IOBTOTPAT(MYPROC)
        NOBTOTG = IOBTOTGAT
        NOBTOTM = MAXVAL(IOBTOTPAT)
        DO JROC = 1 , NPROC
          NOBTOTP(JROC) = IOBTOTPAT(JROC)
          NTSLTOBP(JROC,1) = IOBTOTPAT(JROC)
        ENDDO
        NTSLTOBG(1) = SUM(NTSLTOBP(:,1))
        NTSLTOBM(1) = MAXVAL(NTSLTOBP(:,1))
        NOBNTV  = NTSLNTV(1)
        NOBSCA  = NTSLSCA(1)
        IF (LCANARI) NOBSCA=0
        NOBTOV  = NTSLTOV(1)
        IF (LCANARI) NTSLOTNO=1
      ENDIF

      NOBTOVG = SUM(IOBSTYPAT(1:NPROC,NSATEM))
      NOBTOVBP(:)=IOBSTYPAT(1:NPROC,NSATEM)
      NOBTOVMX=MAXVAL(IOBSTYPAT(1:NPROC,NSATEM))

      IF (.NOT.ALLOCATED(ROBSAR)) THEN
        IF (NCMA_IO /= 1)
     &        CALL ABOR1('RD_OBS_BOXES:ROBSAR NOT ALLOCATED')
      ELSEIF (NOBSLN.NE.SIZE(ROBSAR)) THEN
        WRITE(NULERR,*) 'NOBSLN=',NOBSLN,'SIZE(ROBSAR)=',SIZE(ROBSAR)
        CALL ABOR1('RD_OBS_BOXES:NOBSLN.NE.SIZE(ROBSAR)')
      ENDIF

      IOFFOBS = 0
      IOFFTOT = 0
      IOFFTOV = 0
      IOFFNTV = 0
      IOFFSCA = 0
      DO JTS = 1 , NACTIM
        NTSLPT(JTS) = IOFFOBS
        NTSLTOBOFF(JTS) = IOFFTOT
        NTSLTOVOFF(JTS) = IOFFTOV
        NTSLNTVOFF(JTS) = IOFFNTV
        NTSLSCAOFF(JTS) = IOFFSCA
        IOFFOBS = IOFFOBS+NTSLLEN(JTS)
        IOFFTOT = IOFFTOT+NTSLTOB(JTS)
        IOFFTOV = IOFFTOV+NTSLTOV(JTS)
        IOFFNTV = IOFFNTV+NTSLNTV(JTS)
        IOFFSCA = IOFFSCA+NTSLSCA(JTS)
      ENDDO

!     -------------------------------------------------------------------
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE RD_OBS_BOXES
