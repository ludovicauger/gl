      SUBROUTINE GATHERSUM(PLOC,PTOT,KDIM)

!**** *GATHERSUM*  Communicate and calculate global sum on PE1.
!                  Broadcast the result back to all other PE's.
!                  Results are not reproducible (only used for 
!                  diagnostic purposes).


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *GATHERSUM(PLOC,PTOT,KDIM)

!        Explicit arguments : PLOC - input array with local data
!        -------------------- PTOT - array used for accumulating the
!                                    global sum
!                             KDIM - dimension of PLOC and PTOT

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-04-04 
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGGSUM
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN)    :: PLOC(KDIM)
      REAL,INTENT(INOUT) :: PTOT(KDIM)

      REAL ZBUF(KDIM)

      IBFLEN=KDIM
      PTOT(:)=PLOC(:)
      ZBUF(:)=PLOC(:)

      ITAG1=MTAGGSUM
      IF (MYPROC.EQ.1) THEN
        DO JROC=1,NPROC-1
          CALL MPE_RECV(ZBUF,IBFLEN,MREALT,-1,ITAG1,0,0,0,IMSGLEN,
     &     ISENDR,ITAGR,IERR)
          IF (IMSGLEN.NE.IBFLEN) CALL ABOR1('GATHERSUM : RECEIVED'//
     &     ' MESSAGE LENGTH OF WRONG SIZE')

!          Messages are received in random order     

          DO JL=1,KDIM
            PTOT(JL)=PTOT(JL)+ZBUF(JL)
          ENDDO

        ENDDO    
      ELSE
        CALL MPE_SEND(PLOC,KDIM,MREALT,NPRCIDS(1),ITAG1,0,0,0,IERR)
        IF (IERR.LT.0) CALL ABOR1(' GATHERSUM : ERROR IN MPE_SEND')
      ENDIF

! The global sum is now available on the root node. Now it will be
! broadcasted to all other PE's.

      ITAG2=MTAGGSUM+1
      IF (MYPROC.EQ.1) THEN
        DO JROC=2,NPROC
          CALL MPE_SEND(PTOT,KDIM,MREALT,NPRCIDS(JROC),ITAG2,0,0,0,
     &     IERR)
          IF (IERR.LT.0) CALL ABOR1(' GATHERSUM : ERROR IN MPE_SEND')
        ENDDO
      ELSE
        CALL MPE_RECV(PTOT,IBFLEN,MREALT,NPRCIDS(1),ITAG2,0,0,0,
     &   IMSGLEN,ISENDR,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' GATHERSUM : ERROR IN MPE_RECV')
        IF (IMSGLEN.NE.IBFLEN) CALL ABOR1('GATHERSUM : RECEIVED'//
     &   ' MESSAGE LENGTH OF WRONG SIZE')
      ENDIF

      RETURN
      END SUBROUTINE GATHERSUM
