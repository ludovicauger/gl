      SUBROUTINE DDHRCV(PRCV,KLEN,KUNIT)

!**** *ddhrcv * - Routine to input ddh restart data and distribute

!     Purpose.
!     --------
!     To input ddh restart data and distribute

!**   Interface.
!     ----------
!        *CALL* *ddhrcv *

!        Explicit arguments :
!        --------------------
!        PRCV   : data to send
!        KLEN   : length of data to receive
!        KUNIT  : unit to read restart data

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-08-27
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGDDHRES
      USE YOMMPI   , ONLY : MINTET   ,MREALT
      USE YOMCT0   , ONLY : NPROC
      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN

      IMPLICIT LOGICAL (L)

      REAL PRCV(KLEN)
      INTEGER KLEN,KUNIT

      REAL, ALLOCATABLE :: ZBUF(:)
      INTEGER ILENR(NPROC)

      IF( MYPROC.EQ.1 )THEN

        ILENMAX=KLEN
        ILENR(MYPROC)=KLEN
        DO JROC=2,NPROC
          ITAG=MTAGDDHRES+JROC*10+2
          IRCV=JROC
          ILEN=1
          CALL MPE_RECV(ILENR(JROC),ILEN,MINTET,NPRCIDS(IRCV),
     &                  ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
          IF( IERR.LT.0 )THEN
            CALL ABOR1('DDHRCV: ERROR RECEIVING ILENR')
          ENDIF
          IF( ILENR(JROC).GT.ILENMAX )THEN
            ILENMAX=ILENR(JROC)
          ENDIF
        ENDDO

        ALLOCATE(ZBUF(1:ILENMAX))

        IF( KLEN.GT.0 )THEN
          CALL PBREAD(KUNIT,ILENRR,NINTLEN,IRET)
          IF( IRET.LT.0 )THEN
            CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - ILENRR.1')
          ENDIF
          IF( KLEN.NE.ILENRR )THEN
            CALL ABOR1('DDHRCV: WRONG LENGTH, INTERNAL ERROR.1')
          ENDIF
          CALL PBREAD(KUNIT,PRCV,KLEN*NREALEN,IRET)
          IF( IRET.LT.0 )THEN
            CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - PRCV')
          ENDIF
        ENDIF

        DO JROC=2,NPROC
          ITAG=MTAGDDHRES+JROC*10+3
          ISND=JROC
          ILEN=ILENR(JROC)
          IF( ILEN.GT.0 )THEN
            CALL PBREAD(KUNIT,ILENRR,NINTLEN,IRET)
            IF( IRET.LT.0 )THEN
              CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - ILENRR.2')
            ENDIF
            IF( ILEN.NE.ILENRR )THEN
              CALL ABOR1('DDHRCV: WRONG LENGTH, INTERNAL ERROR.2')
            ENDIF
            CALL PBREAD(KUNIT,ZBUF,ILEN*NREALEN,IRET)
            IF( IRET.LT.0 )THEN
              CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - ZBUF')
            ENDIF
            CALL MPE_SEND(ZBUF,ILEN,MREALT,NPRCIDS(ISND),
     &                    ITAG,0,0,0,IERR)
            IF( IERR.LT.0 )THEN
              CALL ABOR1('DDHRCV: ERROR SENDING ZBUF')
            ENDIF

          ENDIF

        ENDDO

        DEALLOCATE(ZBUF)

      ELSE

        ITAG=MTAGDDHRES+MYPROC*10+2
        ISND=1
        ILEN=1
        CALL MPE_SEND(KLEN,ILEN,MINTET,NPRCIDS(ISND),
     &                ITAG,0,0,0,IERR)
        IF( IERR.LT.0 )THEN
          CALL ABOR1('DDHRCV: ERROR SENDING KLEN')
        ENDIF

        ITAG=MTAGDDHRES+MYPROC*10+3
        IRCV=1
        ILEN=KLEN
        IF( ILEN.GT.0 )THEN
          CALL MPE_RECV(PRCV,ILEN,MREALT,NPRCIDS(IRCV),
     &                  ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
          IF( IERR.LT.0 )THEN
            CALL ABOR1('DDHRCV:ERROR RECEIVING PRCV')
          ENDIF
        ENDIF

      ENDIF

      IF( NPROC.GT.1 )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1(' DDHRCV: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE DDHRCV
