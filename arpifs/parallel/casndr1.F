      SUBROUTINE CASNDR1(PLOC,PTOT,KDIM,KTAG)


!**** *CASNDR1*  Communicate one real array to the first processor

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CASNDR1(PLOC,PTOT,KDIM,KTAG)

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
!        Original: 98-02-19 
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC    ,LMESSP
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGGSUM
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      REAL PLOC(KDIM),PTOT(KDIM),ZBUF(KDIM)
!     ------------------------------------------------------------------

      IBFLEN=KDIM

      IF ( NPROC.GT.1 .AND. LMESSP ) THEN

        ITAG1=MTAGGSUM+KTAG
        IF (MYPROC.EQ.1) THEN
          PTOT=PLOC
          DO JROC=1,NPROC-1
            CALL MPE_RECV(ZBUF,IBFLEN,MREALT,-1,ITAG1,0,0,0,IMSGLEN,
     &                    ISENDR,ITAGR,IERR)
            IF (IMSGLEN.NE.IBFLEN) CALL ABOR1('CASNDR1 : RECEIVED'//
     &                             ' MESSAGE LENGTH OF WRONG SIZE')
            PTOT=PTOT+ZBUF
          ENDDO
        ELSE
          CALL MPE_SEND(PLOC,KDIM,MREALT,NPRCIDS(1),ITAG1,0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' CASNDR1 : ERROR IN MPE_SEND')
        ENDIF
      ELSE
        PTOT(:)=PLOC(:)
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE CASNDR1
