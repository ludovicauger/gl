      SUBROUTINE BROMAX(PVMAX)

!**** *BROMAX*  Communicate and calculate global max.
!               Broadcast the global max.


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *BROMAX(PVMAX)

!        Explicit arguments : PVMAX    - MAX WIND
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
      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGBRMX
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      REAL PVMAX(NFLEVG)
      REAL ZVMAXREC(NFLEVG)

      IBFLEN=NFLEVG

      ITAG1=MTAGBRMX
      IF (MYPROC.EQ.1) THEN
        DO JROC=1,NPROC-1
          CALL MPE_RECV(ZVMAXREC,IBFLEN,MREALT,-1,ITAG1,0,0,0,IMSGLEN,
     &     ISENDR,ITAGR,IERR)
          IF (IMSGLEN.NE.IBFLEN) CALL ABOR1('BROMAX : RECEIVED'//
     &     ' MESSAGE LENGTH OF WRONG SIZE')

          DO JLEV=1,NFLEVG
            PVMAX(JLEV)=MAX(PVMAX(JLEV),ZVMAXREC(JLEV))
          ENDDO

        ENDDO    
      ELSE
        CALL MPE_SEND(PVMAX,NFLEVG,MREALT,NPRCIDS(1),ITAG1,0,0,0,IERR)
        IF (IERR.LT.0) CALL ABOR1(' BROMAX : ERROR IN MPE_SEND')
      ENDIF

! The global max is now available on the root node. Now it will be
! broadcasted back.

      ITAG2=MTAGBRMX+1
      IF (MYPROC.EQ.1) THEN
        DO JROC=2,NPROC
          CALL MPE_SEND(PVMAX,NFLEVG,MREALT,NPRCIDS(JROC),ITAG2,0,0,0,
     &     IERR)
          IF (IERR.LT.0) CALL ABOR1(' BROMAX : ERROR IN MPE_SEND')
        ENDDO
      ELSE
        CALL MPE_RECV(PVMAX,IBFLEN,MREALT,NPRCIDS(1),ITAG2,0,0,0,
     &   IMSGLEN,ISENDR,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' BROMAX : ERROR IN MPE_RECV')
        IF (IMSGLEN.NE.IBFLEN) CALL ABOR1('BROMAX : RECEIVED'//
     &   ' MESSAGE LENGTH OF WRONG SIZE')
      ENDIF

      RETURN
      END SUBROUTINE BROMAX
