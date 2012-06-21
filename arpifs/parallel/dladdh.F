      SUBROUTINE DLADDH(KLALIST)

!**** *DLADDH* Communicate communication tables for
!              latitude bands to master process


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *dladdh(..)

!        Explicit arguments : KLALIST    - Array of latitude band numbers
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
      USE YOMLUN   , ONLY : NULERR
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGDDH2
      USE YOMMPI   , ONLY : MINTET
      USE YOMMDDH  , ONLY : NDHKD
      USE YOMPADDH , ONLY : NGLALIST

      IMPLICIT LOGICAL (L)

      INTEGER KLALIST(NDHKD+1)

      IBFLEN=NDHKD+1

      ITAG1=MTAGDDH2

!    master creates global communication table

      IF (MYPROC.EQ.1) THEN
        DO I=1,NDHKD+1
          NGLALIST(I,1)=KLALIST(I)
        ENDDO

!    master receives local tables

        DO JROC=2,NPROC
          CALL MPE_RECV(NGLALIST(1,JROC),IBFLEN,MINTET,NPRCIDS(JROC),
     &     ITAG1,0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
          IF (IMSGLEN.NE.IBFLEN) THEN
            WRITE(NULERR,*)' MASTERRECV: IMSGLEN,IBFLEN ',IMSGLEN,
     &       IBFLEN 
            CALL ABOR1('DLADDH: RECEIVED'//
     &       ' MESSAGE LENGTH OF WRONG SIZE')
          ENDIF

        ENDDO
        IBFLEN=(NDHKD+1)*NPROC
        DO JROC=2,NPROC
          CALL MPE_SEND(NGLALIST,IBFLEN,MINTET,NPRCIDS(JROC),
     &     ITAG1,0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' DLADDH: ERROR IN MPE_SEND')
        ENDDO

      ELSE

!     IF NOT MASTER SEND LOCAL TABLE TO MASTER AND RECEIVE GLOBAL TABLE

        CALL MPE_SEND(KLALIST,IBFLEN,MINTET,NPRCIDS(1),ITAG1,0,0,0,
     &   IERR)
        IF (IERR.LT.0) CALL ABOR1(' DLADDH: ERROR IN MPE_SEND')
        IBFLEN=(NDHKD+1)*NPROC
        CALL MPE_RECV(NGLALIST,IBFLEN,MINTET,NPRCIDS(1),ITAG1,0,0,0,
     &   IMSGLEN,ISENDR,ITAGR,IERR)
        IF (IMSGLEN.NE.IBFLEN) THEN
          WRITE(NULERR,*)' MASTERRECV: IMSGLEN,IBFLEN ',IMSGLEN,IBFLEN 
          CALL ABOR1('DLADDH: RECEIVED'//
     &     ' MESSAGE LENGTH OF WRONG SIZE')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE DLADDH



