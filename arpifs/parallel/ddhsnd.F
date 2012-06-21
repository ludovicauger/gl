      SUBROUTINE DDHSND(PSND,KLEN,KUNIT)

!**** *ddhsnd * - Routine to gather DDH restart data and output

!     Purpose.
!     --------
!     To gather ddh restart data and write out

!**   Interface.
!     ----------
!        *CALL* *ddhsnd *

!        Explicit arguments :
!        --------------------
!        PSND   : data to send
!        KLEN   : length of data to send
!        KUNIT  : unit to write restart data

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

      REAL PSND(KLEN)
      INTEGER KLEN,KUNIT

      REAL, ALLOCATABLE :: ZBUF(:)
      INTEGER ILENR(NPROC)

      IF( MYPROC.EQ.1 )THEN

        ILENMAX=KLEN
        ILENR(MYPROC)=KLEN
        DO JROC=2,NPROC
          ITAG=MTAGDDHRES+JROC*10+2
          ISND=JROC
          ILEN=1
          CALL MPE_RECV(ILENR(JROC),ILEN,MINTET,NPRCIDS(ISND),
     &                  ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
          IF( IERR.LT.0 )THEN
            CALL ABOR1('DDHSND: ERROR RECEIVING ILENR')
          ENDIF
          IF( ILENR(JROC).GT.ILENMAX )THEN
            ILENMAX=ILENR(JROC)
          ENDIF
        ENDDO

        ALLOCATE(ZBUF(1:ILENMAX))

        IF( KLEN.GT.0 )THEN
          CALL PBWRITE(KUNIT,KLEN,NINTLEN,IRET)
          IF( IRET.LT.0 )THEN
            CALL ABOR1('DDHSND: PROBLEM IN PBWRITE - KLEN')
          ENDIF
          CALL PBWRITE(KUNIT,PSND,KLEN*NREALEN,IRET)
          IF( IRET.LT.0 )THEN
            CALL ABOR1('DDHSND: PROBLEM IN PBWRITE - PSND')
          ENDIF
        ENDIF

        DO JROC=2,NPROC
          ITAG=MTAGDDHRES+JROC*10+3
          IRCV=JROC
          ILEN=ILENR(JROC)
          IF( ILEN.GT.0 )THEN
            CALL MPE_RECV(ZBUF,ILEN,MREALT,NPRCIDS(IRCV),
     &                    ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
            IF( IERR.LT.0 )THEN
              CALL ABOR1('DDHSND: ERROR RECEIVING ZBUF')
            ENDIF
            CALL PBWRITE(KUNIT,ILEN,NINTLEN,IRET)
            IF( IRET.LT.0 )THEN
              CALL ABOR1('DDHSND: PROBLEM IN PBWRITE - ILEN')
            ENDIF
            CALL PBWRITE(KUNIT,ZBUF,ILEN*NREALEN,IRET)
            IF( IRET.LT.0 )THEN
              CALL ABOR1('DDHSND: PROBLEM IN PBWRITE - ZBUF')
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
          CALL ABOR1('DDHSND: ERROR SENDING KLEN')
        ENDIF

        ITAG=MTAGDDHRES+MYPROC*10+3
        ISND=1
        ILEN=KLEN
        IF( ILEN.GT.0 )THEN
          CALL MPE_SEND(PSND,ILEN,MREALT,NPRCIDS(ISND),
     &                  ITAG,0,0,0,IERR)
          IF( IERR.LT.0 )THEN
            CALL ABOR1('DDHSND:ERROR SENDING PSND')
          ENDIF
        ENDIF

      ENDIF

      IF( NPROC.GT.1 )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1(' DDHSND: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE DDHSND
