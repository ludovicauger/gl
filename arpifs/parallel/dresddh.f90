      SUBROUTINE DRESDDH(PRESULT,KTID,KMASK)

!**** *DRESDDH* Communicate intermediate results to master



!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *

!        Explicit arguments : presult  - local result(in) on master
!        --------------------            global result(out)
!                             ktid     - flag to distinguish cases
!                                        global (0), bands (1) and
!                                        domaines/points (-1)
!                             KMASK    - domain number


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original: 95-10-01 
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC
      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGDDH4
      USE YOMMPI   , ONLY : MREALT
      USE YOMMDDH  , ONLY : NDHCVSU  ,NDHCSSU  ,NDHVV    ,NDHVS
      USE YOMPADDH , ONLY : NGLALIST ,NGPUMASK

      IMPLICIT LOGICAL (L)

      REAL ZBUFFER  ((NFLEVG+1)*(NDHCVSU+NDHVV)+NDHCSSU+NDHVS+1)
      REAL PRESULT  ((NFLEVG+1)*(NDHCVSU+NDHVV)+NDHCSSU+NDHVS+1)
      REAL ZRESULTS ((NFLEVG+1)*(NDHCVSU+NDHVV)+NDHCSSU+NDHVS+1)

!     domaines and points

      ISIZE=SIZE(ZBUFFER)
      IBFLEN=ISIZE

!gm   write(nulout,'(" dresddh: KTID=",i6," isize=",i6)')KTID,isize

      IF( KTID.EQ.-1 )THEN

!     if master initialize global result array

        IF( MYPROC.EQ.1)THEN
          ZRESULTS(:)=0.0
        ENDIF


        ITAG1=MTAGDDH4+10*KMASK

!    send local results to master 


        IF( NGPUMASK(KMASK,MYPROC).EQ.1 )THEN
          ITAG11=ITAG1+MYPROC
          ISND=NPRCIDS(1)
          CALL MPE_SEND(PRESULT,IBFLEN,MREALT,ISND,ITAG11,
     &     0,0,0,IERR)
          IF( IERR.LT.0 )THEN
            CALL ABOR1(' DRESDDH: ERROR IN MPE_SEND')
          ENDIF
        ENDIF

!    if master receive local result and derive global results

        IF (MYPROC.EQ.1) THEN
          DO JROC = 1,NPROC
            IF( NGPUMASK(KMASK,JROC).EQ.1) THEN
              ITAG11=ITAG1+JROC
              IRCV=NPRCIDS(JROC)
              CALL MPE_RECV(ZBUFFER,IBFLEN,MREALT,IRCV,ITAG11,
     &         0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
              IF( IMSGLEN.NE.IBFLEN )THEN
                CALL ABOR1('DRESDDH: ERROR IN RECEIVED MESSAGE LENGTH')
              ENDIF
              ZRESULTS(:)=ZRESULTS(:)+ZBUFFER(:)
            ENDIF
          ENDDO

!   if master put global results back in original array

          PRESULT(:)=ZRESULTS(:)
        ENDIF

      ELSE


!     global domain or latitude bands

        IF(MYPROC.EQ.1) THEN
          LLFLAG=.FALSE.
          IF (KTID.EQ.0) THEN
            ZRESULTS(:)=PRESULT(:)
            LLFLAG=.TRUE.
          ELSE
            DO J=2,NGLALIST(1,MYPROC)+1
              IF(NGLALIST(J,MYPROC).EQ.KTID) THEN
                ZRESULTS(:)=PRESULT(:)
                LLFLAG=.TRUE.
              ENDIF
            ENDDO
          ENDIF
          IF(.NOT.LLFLAG) THEN
            ZRESULTS(:)=0.
          ENDIF
        ENDIF

        ITAG1=MTAGDDH4
        IF (MYPROC.EQ.1) THEN

          DO JROC=2,NPROC
            LLFLAG=.FALSE.
            IF(KTID.EQ.0) THEN
              LLFLAG=.TRUE.
            ELSE
              DO I=2,NGLALIST(1,JROC)+1
                IF(NGLALIST(I,JROC).EQ.KTID) LLFLAG=.TRUE.
              ENDDO
            ENDIF
            IF(LLFLAG) THEN
              CALL MPE_RECV(PRESULT,IBFLEN,MREALT,-1,ITAG1,0,0,0,
     &          IMSGLEN,ISENDR,ITAGR,IERR)
              IF( IMSGLEN.NE.IBFLEN )THEN
                CALL ABOR1('DRESDDH: ERROR IN RECEIVED MESSAGE LENGTH')
              ENDIF
              ZRESULTS(:)=ZRESULTS(:)+PRESULT(:)
            ENDIF
          ENDDO

          PRESULT(:)=ZRESULTS(:)

        ELSE

          LLFLAG=.FALSE.
          IF( KTID.EQ.0 )THEN
            LLFLAG=.TRUE.
          ELSE
            DO I=2,NGLALIST(1,MYPROC)+1
              IF(NGLALIST(I,MYPROC).EQ.KTID) LLFLAG=.TRUE.
            ENDDO
          ENDIF
          IF( LLFLAG )THEN
            CALL MPE_SEND(PRESULT,IBFLEN,MREALT,NPRCIDS(1),ITAG1,
     &                    0,0,0,IERR)
            IF (IERR.LT.0)THEN
              CALL ABOR1(' DRESDDH: ERROR IN MPE_SEND')
            ENDIF
          ENDIF
        ENDIF

      ENDIF

      IF( NPROC.GT.1 )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1(' DRESDDH: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE DRESDDH
