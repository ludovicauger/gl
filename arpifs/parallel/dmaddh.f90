      SUBROUTINE DMADDH(KMALIST)

!**** *DMADDH* Communicate communication tables for
!              domain masks to master process


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *dmaddh(KMALIST)

!        Explicit arguments : KMALIST    - Array of masks 0,1
!        -------------------- 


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
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGDDH3
      USE YOMMPI   , ONLY : MINTET
      USE YOMMDDH  , ONLY : NDHNOM   ,FNODDH
      USE YOMPADDH , ONLY : NGPUMASK
      USE YOMLUN   , ONLY : NULOUT   ,NULERR

      IMPLICIT LOGICAL (L)

      INTEGER KMALIST(NDHNOM)

      IBFLEN = NDHNOM

      WRITE(NULOUT,'(" DMADDH CALLED")')
      ITAG1=MTAGDDH3
      IF (MYPROC.EQ.1) THEN

!       IF MASTER RECEIVE MASK AND FILL GLOBAL MASK

        DO I=1,NDHNOM
          NGPUMASK(I,1)=KMALIST(I)
        ENDDO

        DO JROC=2,NPROC
          CALL MPE_RECV(NGPUMASK(1,JROC),IBFLEN,MINTET,NPRCIDS(JROC),
     &     ITAG1,0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
          IF (IMSGLEN.NE.IBFLEN) THEN
            WRITE(NULERR,*)' MASTERRECV: IMSGLEN,IBFLEN ',IMSGLEN,
     &       IBFLEN 
            CALL ABOR1('DMADDH: RECEIVED'//
     &       ' MESSAGE LENGTH OF WRONG SIZE')
          ENDIF

        ENDDO

!        Update NGPUMASK for single points to eliminate duplicates
!        (can occur at poles or equator)

        DO JBOX=1,NDHNOM
          ITYPE=NINT(FNODDH(11,JBOX))
          IF( ITYPE.EQ.4 )THEN
            LLFOUND=.FALSE.
            DO JROC=1,NPROC
              IF( NGPUMASK(JBOX,JROC).EQ.1 )THEN
                IF( LLFOUND )THEN
                  NGPUMASK(JBOX,JROC)=0
                ELSE
                  LLFOUND=.TRUE.
                ENDIF
              ENDIF
            ENDDO
          ENDIF
        ENDDO

        IBFLEN=NDHNOM*NPROC
        DO JROC=2,NPROC
          CALL MPE_SEND(NGPUMASK,IBFLEN,MINTET,NPRCIDS(JROC),
     &     ITAG1,0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' DMADDH: ERROR IN MPE_SEND')
        ENDDO

      ELSE

!     IF NOT MASTER SEND LOCAL MASK TO MASTER AND RECEIVE GLOBAL MASK

        CALL MPE_SEND(KMALIST,IBFLEN,MINTET,NPRCIDS(1),ITAG1,0,0,0,
     &                    IERR)
        IF (IERR.LT.0) CALL ABOR1(' DLADDH: ERROR IN MPE_SEND')
        IBFLEN=NDHNOM*NPROC
        CALL MPE_RECV(NGPUMASK,IBFLEN,MINTET,NPRCIDS(1),ITAG1,0,0,0,
     &   IMSGLEN,ISENDR,ITAGR,IERR)
        IF (IMSGLEN.NE.IBFLEN) THEN
          WRITE(NULERR,*)' MASTERRECV: IMSGLEN,IBFLEN ',IMSGLEN,IBFLEN 
          CALL ABOR1('DMADDH: RECEIVED'//
     &     ' MESSAGE LENGTH OF WRONG SIZE')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE DMADDH
