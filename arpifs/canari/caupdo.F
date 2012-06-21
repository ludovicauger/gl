      SUBROUTINE CAUPDO(KWORK)
!****-------------------------------------------------------------------
!**** *CAUPDO* - update the distributed observations
!****-------------------------------------------------------------------
!     Interface.
!     ----------
!        *CALL* *CAUPDO

!     Method.  Send the modified fields of the obs to insure the updating
!     -------  of these obs on the processors which use them (KWORK=1)
!              or belonged them (KWORK=2).

!     Author.
!     -------
!        Denis Paradis *MF*

!     Modifications.
!     --------------
!        Original   : 97-12-02
!**---------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,LALLOPR
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMMPI   , ONLY : MINTET   ,MREALT
      USE YOMOBA   , ONLY : ROBSAR
      USE YOMGLOBS , ONLY : NOBTOTP  ,NSTAGLOBS
      USE YOMGLOBS1, ONLY : NOBSUSE  ,NADDROBS ,NLENGOBS
      USE YOMTAG   , ONLY : MTAGGLOBSI,MTAGGLOBSR
      USE YOMDIMHA , ONLY : NOBSTOTHA,NOBSLENHA
      USE YOMCMBDY , ONLY : NCMFLG   ,NCMOER   ,NCMFOE   ,NCMFGE   ,
     &            NCMFGC1  ,NCMRBOE  ,NCMRBPIO
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMRLN   ,NCMBLN   ,NCMNLV   ,
     &            NCMBFL   ,NCMBRIL  ,NCMBRL   ,NCMALT
      USE YOMCOCTP , ONLY : NSATEM
      USE QALBAR   , ONLY : NRESECR

      IMPLICIT LOGICAL(L)

      REAL, ALLOCATABLE :: ZBUFR(:)       ! recv buffer (real)
      INTEGER, ALLOCATABLE :: IBUFR(:)    ! recv buffer (integer)
      REAL, ALLOCATABLE :: ZFIELDS(:)     ! Fields of ROBSAR to be sent (real)
      INTEGER, ALLOCATABLE :: IFIELDS(:)  ! Fields of ROBSAR to be sent (int.)
      INTEGER, ALLOCATABLE :: IADROBS(:,:)! Address of fields in ROBSAR
!                                                  to be received
#include "fcobs.h"
#include "qabitu.h"

!**---------------------------------------------------------------------

      IF (NPROC.EQ.1) RETURN

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT

!  ICOUNT : address in ROBSAR of the first halo's observation
      ICOUNT = SIZE(ROBSAR) - NOBSLENHA

!**---------------------------------------------------------------------
!**   1.   OBS EXCHANGES BEFORE THE QUALITY CONTROL: KWORK=1
!**        -------------------------------------------------

! In this case (KWORK=1), MYPROC has just updated its own obs after the
! observed departure computation and have to send the modified fields
! to the processors which have a copy of these obs in their halo.
! Conversely, MYPROC will receive updated fields for its halo's obs from
! the processors which initially belonged them.

! start of first JROC loop
      IF (KWORK.EQ.1) THEN

        DO JROC = 1 , NPROC-1

!*    1.1  Preparation of the fields te be sent to ISEND

          ISEND = MOD(NPROC+MYPROC-JROC-1,NPROC) + 1
          IOFF = NSTAGLOBS(MYPROC,1)

!*    1.1.0  Dimension computation of ZFIELDS size

!  ZFIELDS : buffer of the fields of the halo to be sent to ISEND
          ISIZE = 0
          DO JOBS = IOFF+1 , IOFF+NOBTOTP(MYPROC)-NOBSTOTHA(MYPROC)
            IUSE = NOBSUSE(JOBS,ISEND)
            IF (IUSE.EQ.2.OR.IUSE.EQ.4) THEN
              ICURPNT = NADDROBS(JOBS)
              ISIZE = ISIZE + INTREA(ROBSAR(ICURPNT+NCMNLV))
            ENDIF
          ENDDO
          INBSEND = 0
          IF (ISIZE.EQ.0) GOTO 200
          ALLOCATE(ZFIELDS(ISIZE*8))

!*    1.1.1  Computation of the fields te be sent to ISEND

          DO JOBS = IOFF+1 , IOFF+NOBTOTP(MYPROC)-NOBSTOTHA(MYPROC)
            IUSE = NOBSUSE(JOBS,ISEND)
            IF (IUSE.EQ.2.OR.IUSE.EQ.4) THEN
              ICURPNT = NADDROBS(JOBS)
              ICMHLN  = INTREA(ROBSAR(ICURPNT+NCMHLN))
              IRLN    = INTREA(ROBSAR(ICURPNT+NCMRLN))
              ICMBLN  = INTREA(ROBSAR(ICURPNT+NCMBLN))
              ICMBFL  = INTREA(ROBSAR(ICURPNT+NCMBFL))
              ICMBRIL = INTREA(ROBSAR(ICURPNT+NCMBRIL))
              IADP    = ICMBFL + ICMBRIL
              DO JW = ICURPNT+ICMHLN , ICURPNT+IRLN-1 , ICMBLN
                ZFIELDS(INBSEND+1) = ROBSAR(JW+NCMFLG)
                ZFIELDS(INBSEND+2) = ROBSAR(JW+NRESECR)
                ZFIELDS(INBSEND+3) = ROBSAR(JW+NCMFOE)
                ZFIELDS(INBSEND+4) = ROBSAR(JW+NCMFGE)
                ZFIELDS(INBSEND+5) = ROBSAR(JW+NCMFGC1)
                ZFIELDS(INBSEND+6) = ROBSAR(ICURPNT+NCMALT)
                ZFIELDS(INBSEND+7) = ROBSAR(JW+IADP+NCMRBPIO)
                ZFIELDS(INBSEND+8) = ROBSAR(JW+IADP+NCMRBOE)
                INBSEND = INBSEND + 8
              ENDDO
            ENDIF
          ENDDO

!*    1.2  Preparation of the addresses of halo's obs in ROBSAR
!*         to be received by MYPROC from IRECV

!    IADROBS : address in MYPROC's ROBSAR of the fields to be
!              received from IRECV proc

 200      IRECV = MOD(MYPROC+JROC-1,NPROC)+1
          IOFF = NSTAGLOBS(IRECV,1)

!*    1.2.0  Dimension computation of IADROBS size

          ISIZE = 0
          ICURPNT = ICOUNT
          DO JOBS = IOFF+1 , IOFF+NOBTOTP(IRECV)-NOBSTOTHA(IRECV)
            IUSE = NOBSUSE(JOBS,MYPROC)
            IF (IUSE.EQ.2.OR.IUSE.EQ.4) THEN
              ISIZE = ISIZE + INTREA(ROBSAR(ICURPNT+NCMNLV))
              ICURPNT = ICURPNT + NLENGOBS(JOBS)
            ENDIF
          ENDDO
          INBRECV = 0
          IF (ISIZE.EQ.0) GOTO 300
          ALLOCATE(IADROBS(ISIZE,2))

!*    1.2.1  Computation of IADROBS

          DO JOBS = IOFF+1 , IOFF+NOBTOTP(IRECV)-NOBSTOTHA(IRECV)
            IUSE = NOBSUSE(JOBS,MYPROC)
            IF (IUSE.EQ.2.OR.IUSE.EQ.4) THEN
              ICMHLN = INTREA(ROBSAR(ICOUNT+NCMHLN))
              IRLN   = INTREA(ROBSAR(ICOUNT+NCMRLN))
              ICMBLN = INTREA(ROBSAR(ICOUNT+NCMBLN))
              DO JW = ICOUNT+ICMHLN , ICOUNT+IRLN-1 , ICMBLN
                INBRECV = INBRECV + 1
                IADROBS(INBRECV,1) = ICOUNT
                IADROBS(INBRECV,2) = JW
              ENDDO
              ICOUNT = ICOUNT + NLENGOBS(JOBS)
            ENDIF
          ENDDO

!*    1.3  Exchange fields of obs to be updated

 300      IF (INBSEND.EQ.0) GOTO 350
          ITAG = MTAGGLOBSR+MYPROC
          ILEN = INBSEND
          CALL MPE_SEND(ZFIELDS,ILEN,MREALT,NPRCIDS(ISEND),ITAG,
     &                  0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' CAUPDO(1): ERROR IN MPE_SEND')
          DEALLOCATE (ZFIELDS)

 350      IF (INBRECV.EQ.0) CYCLE
          ITAG   = MTAGGLOBSR+IRECV
          IBUFLEN = INBRECV*8
          ALLOCATE (ZBUFR(IBUFLEN))
          CALL MPE_RECV(ZBUFR,IBUFLEN,MREALT,NPRCIDS(IRECV),
     &                  ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
          IF (IERR.LT.0) CALL ABOR1(' CAUPDO(1): ERROR IN MPE_RECV')
          IF (ILREC.NE.IBUFLEN) THEN
            WRITE(NULERR,'(A,2I8)')' CAUPDO(1): ILREC.NE.IBUFLEN',
     &                             ILREC,IBUFLEN
            CALL ABOR1(' CAUPDO(1): ILREC.NE.IBUFLEN')
          ENDIF

! fill the concerned fields of ROBSAR
          DO JW = 1 , INBRECV
            IOFF = 8*(JW-1)
            ICUR = IADROBS(JW,1)
            ICMBRL = INTREA(ROBSAR(ICUR+NCMBRL))
            ICMBRIL = INTREA(ROBSAR(ICUR+NCMBRIL))
            ICURPNT = IADROBS(JW,2)
            ROBSAR(ICURPNT+NCMFLG) = ZBUFR(IOFF+1)
            ROBSAR(ICURPNT+NRESECR) = ZBUFR(IOFF+2)
            ROBSAR(ICURPNT+NCMFOE) = ZBUFR(IOFF+3)
            ROBSAR(ICURPNT+NCMFGE) = ZBUFR(IOFF+4)
            ROBSAR(ICURPNT+NCMFGC1) = ZBUFR(IOFF+5)
            ROBSAR(ICUR   +NCMALT) = ZBUFR(IOFF+6)
            IF ((ICMBRL-ICMBRIL).GT.0) THEN
              ICMBFL  = INTREA(ROBSAR(ICUR+NCMBFL))
              IADP    = ICMBFL + ICMBRIL
              ROBSAR(ICURPNT+IADP+NCMRBPIO) = ZBUFR(IOFF+7)
              ROBSAR(ICURPNT+IADP+NCMRBOE)  = ZBUFR(IOFF+8)
            ENDIF
            ROBSAR(ICURPNT+NCMOER) = ROBSAR(ICURPNT+NCMFOE)
          ENDDO

          DEALLOCATE (ZBUFR)
          DEALLOCATE (IADROBS)

! end of first JROC loop
        ENDDO
      ENDIF

!**--------------------------------------------------------------------
!**   2.   OBS EXCHANGES AFTER THE ANALYSIS: KWORK=2
!**        -----------------------------------------

! In this case (KWORK=2), MYPROC has just modified the obs which are
! situated on its grid-point area (area allocated to MYPROC during the
! setup) after the analysis computation.
! MYPROC have so to send the modified fields to the processor which
! initially belonged them.
! Conversely, MYPROC will receive updated fields for its own obs from
! the processors which modified them.

      IF (KWORK.EQ.2) THEN

! start of second JROC loop
        DO JROC = 1 , NPROC-1

!*    2.1  Preparation of the fields te be sent to ISEND

          ISEND = MOD(MYPROC+JROC-1,NPROC)+1
          IOFF = NSTAGLOBS(ISEND,1)

!*    2.1.0  Dimension computation of IFIELDS size

!    IFIELDS : fields of the obs to be sent to ISEND (belongs these obs)
          ISIZE = 0
          ICURPNT = ICOUNT
          DO JOBS = IOFF+1 , IOFF+NOBTOTP(ISEND)-NOBSTOTHA(ISEND)
            IUSE = NOBSUSE(JOBS,MYPROC)
            IF (IUSE.EQ.3.OR.IUSE.EQ.4) THEN
              ISIZE = ISIZE + INTREA(ROBSAR(ICURPNT+NCMNLV))
              ICURPNT = ICURPNT + NLENGOBS(JOBS)
            ENDIF
          ENDDO
          INBSEND = 0
          IF (ISIZE.EQ.0) GOTO 220
          ALLOCATE(IFIELDS(ISIZE))

!*    2.1.1  Computation of IFIELDS

          DO JOBS = IOFF+1 , IOFF+NOBTOTP(ISEND)-NOBSTOTHA(ISEND)
            IUSE = NOBSUSE(JOBS,MYPROC)
            IF (IUSE.EQ.3.OR.IUSE.EQ.4) THEN
              ICMHLN = INTREA(ROBSAR(ICOUNT+NCMHLN))
              IRLN   = INTREA(ROBSAR(ICOUNT+NCMRLN))
              ICMBLN = INTREA(ROBSAR(ICOUNT+NCMBLN))
              DO JW = ICOUNT+ICMHLN , ICOUNT+IRLN-1 , ICMBLN
                IFIELDS(INBSEND+1) = INTREA(ROBSAR(JW+NCMFLG))
                INBSEND = INBSEND + 1
              ENDDO
              ICOUNT = ICOUNT + NLENGOBS(JOBS)
            ENDIF
          ENDDO

!*    2.2  Preparation of the addresses of obs in ROBSAR
!*         to be received by MYPROC from IRECV

!    IADROBS : address in MYPROC's ROBSAR of the obs to be
!              received from IRECV proc

 220      IRECV = MOD(NPROC+MYPROC-JROC-1,NPROC)+1
          IOFF = NSTAGLOBS(MYPROC,1)

!*    2.2.0  Dimension computation of IADROBS size

          ISIZE = 0
          DO JOBS = IOFF+1 , IOFF+NOBTOTP(MYPROC)-NOBSTOTHA(MYPROC)
            IUSE = NOBSUSE(JOBS,IRECV)
            IF (IUSE.EQ.3.OR.IUSE.EQ.4) THEN
              ICURPNT = NADDROBS(JOBS)
              ISIZE = ISIZE + INTREA(ROBSAR(ICURPNT+NCMNLV))
            ENDIF
          ENDDO
          INBRECV = 0
          IF (ISIZE.EQ.0) GOTO 320
          ALLOCATE(IADROBS(ISIZE,1))

!*    2.2.1  Computation of IADROBS

          DO JOBS = IOFF+1 , IOFF+NOBTOTP(MYPROC)-NOBSTOTHA(MYPROC)
            IUSE = NOBSUSE(JOBS,IRECV)
            IF (IUSE.EQ.3.OR.IUSE.EQ.4) THEN
              ICURPNT = NADDROBS(JOBS)
              ICMHLN  = INTREA(ROBSAR(ICURPNT+NCMHLN))
              IRLN    = INTREA(ROBSAR(ICURPNT+NCMRLN))
              ICMBLN  = INTREA(ROBSAR(ICURPNT+NCMBLN))
              DO JW = ICURPNT+ICMHLN , ICURPNT+IRLN-1 , ICMBLN
                INBRECV = INBRECV + 1
                IADROBS(INBRECV,1) = NADDROBS(JOBS)
              ENDDO
            ENDIF
          ENDDO

!*    2.3  Exchange fields of obs to be updated

 320      IF (INBSEND.EQ.0) GOTO 370
          ITAG = MTAGGLOBSI+MYPROC
          ILEN = INBSEND
          CALL MPE_SEND(IFIELDS,ILEN,MINTET,NPRCIDS(ISEND),ITAG,
     &                  0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' CAUPDO(2): ERROR IN MPE_SEND')
          DEALLOCATE (IFIELDS)

 370      IF (INBRECV.EQ.0) CYCLE
          ITAG = MTAGGLOBSI+IRECV
          IBUFLEN = INBRECV
          ALLOCATE (IBUFR(IBUFLEN))
          CALL MPE_RECV(IBUFR,IBUFLEN,MINTET,NPRCIDS(IRECV),
     &                  ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
          IF (IERR.LT.0) CALL ABOR1(' CAUPDO(2): ERROR IN MPE_RECV')
          IF (ILREC.NE.IBUFLEN) THEN
            WRITE(NULERR,'(A,2I8)')' CAUPDO(2): ILREC.NE.IBUFLEN',
     &                             ILREC,IBUFLEN
            CALL ABOR1(' CAUPDO(2): ILREC.NE.IBUFLEN')
          ENDIF

! fill the concerned fields of ROBSAR
          DO JO = 1 ,INBRECV
            ICURPNT = IADROBS(JO,1)

! IFLG  est le code qualite initial
! IFLGR est le code qualite recu de IRECV
            IFLG  = INTREA(ROBSAR(ICURPNT+NCMFLG))
            IFLGR = IBUFR(JO)

! on ne s'interesse qu'aux bits 21 a 28 relatifs a l'analyse
            DO JBIT = 21 , 28

! calcul du IBITieme bit de IFLG a partir de sa valeur initiale (IFLGB)
! et de sa valeur recue du processeur IRECV (IFLGBR)
              IFLGB = KBITLU(IFLG,JBIT,1)
              IFLGBR = KBITLU(IFLGR,JBIT,1)
              IFLGB = MIN(1,IFLGB+IFLGBR)
! Mise a jour du IBITieme bit de IFLG
              IFLG = KBIT1OU0(IFLG,IFLGB,JBIT)
            ENDDO
            ROBSAR(ICURPNT+NCMFLG) = REAINT(IFLG)
          ENDDO

          DEALLOCATE (IBUFR)
          DEALLOCATE (IADROBS)

! end of second JROC loop
        ENDDO
      ENDIF

!**----------------------------------------------------------------------
      RETURN     
      END SUBROUTINE CAUPDO
