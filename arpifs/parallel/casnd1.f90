      SUBROUTINE CASND1(KLOC,KTOT,KDIM,KTAG)


!**** *CASND1*  Communicate one array to the first processor

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CASND1(ZLOC,ZTOT,KDIM)

!        Explicit arguments : 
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
!        MPP Group Meteo-France

!     Modifications.
!     --------------
!        Original: 98-02-12 
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC    ,LMESSP
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGGSUM
      USE YOMMPI   , ONLY : MINTET

      IMPLICIT LOGICAL (L)

      INTEGER KLOC(KDIM),KTOT(KDIM),KBUF(KDIM)
!     ------------------------------------------------------------------

      IBFLEN=KDIM

      IF ( NPROC.GT.1.AND. LMESSP ) THEN

        ITAG1=MTAGGSUM+KTAG
        IF (MYPROC.EQ.1) THEN
          KTOT=KLOC
          DO JROC=1,NPROC-1
            CALL MPE_RECV(KBUF,IBFLEN,MINTET,-1,ITAG1,0,0,0,IMSGLEN,
     &                    ISENDR,ITAGR,IERR)
            IF (IMSGLEN.NE.IBFLEN) CALL ABOR1('CASND1 : RECEIVED'//
     &                             ' MESSAGE LENGTH OF WRONG SIZE')
            KTOT=KTOT+KBUF
          ENDDO
        ELSE
          CALL MPE_SEND(KLOC,KDIM,MINTET,NPRCIDS(1),ITAG1,0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' CASND1 : ERROR IN MPE_SEND')
        ENDIF
      ELSE
        KTOT(:)=KLOC(:)
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE CASND1
