      SUBROUTINE CAEXSO
!****-------------------------------------------------------------------
!**** *CAEXSO* - build up global mask to know if obs are selected or not
!****
!****-------------------------------------------------------------------
!     Interface.
!     ----------
!        *CALL* *CAEXSO

!     Method.  Build up global table to identify the rejected obs
!     ------- 

!     Externals.   
!     ---------- 

!     Author.
!     -------
!        Denis Paradis *MF*

!     Modifications.
!     --------------
!        Original   : 98-01-10
!****-------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULERR
      USE YOMCT0   , ONLY : NPROC
      USE YOMDIMO  , ONLY : NOBTOTM
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMMPI   , ONLY : MINTET
      USE YOMGLOBS , ONLY : NOBTOTP  ,NSTAGLOBS
      USE YOMGLOBS2, ONLY : NSELOBS
      USE YOMDIMHA , ONLY : NOBSTOTHA
      USE YOMTAG   , ONLY : MTAGGLOBSI

      IMPLICIT LOGICAL(L)

      INTEGER , ALLOCATABLE :: IBUFS(:) ! Integer send buffer
      INTEGER , ALLOCATABLE :: IBUFR(:) ! Integer recv buffer

!**---------------------------------------------------------------------
!**     1.   BUILD UP GLOBAL VIEW.
!**          --------------------

!*      1.1  Exchange information to build global view

      IF (NPROC.EQ.1) RETURN

      ALLOCATE(IBUFS(NOBTOTM))
      ALLOCATE(IBUFR(NOBTOTM))
      IBUFS = 0
      IOFF = NSTAGLOBS(MYPROC,1)
      IOBTOTMP = NOBTOTP(MYPROC)-NOBSTOTHA(MYPROC)
      DO JOBS = 1 , IOBTOTMP
        IBUFS(JOBS) = NSELOBS(IOFF+JOBS)
      ENDDO
!
      DO JROC = 1 , NPROC-1
        ISEND = MOD(MYPROC+JROC-1,NPROC)+1
        ILEN  = IOBTOTMP
        ITAG = MTAGGLOBSI
        CALL MPE_SEND(IBUFS,ILEN,MINTET,NPRCIDS(ISEND),ITAG,0,0,0,
     &                IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXSO: ERROR IN MPE_SEND 1')
        IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
        IOBTOTP = NOBTOTP(IRECV)-NOBSTOTHA(IRECV)
        IBUFLEN = IOBTOTP
        CALL MPE_RECV(IBUFR,IBUFLEN,MINTET,NPRCIDS(IRECV),
     &                ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
        IF (IERR.LT.0) CALL ABOR1(' CAEXSO: ERROR IN MPE_RECV 1')
        IF (IBUFLEN.NE.ILREC) THEN
          WRITE(NULERR,'(A,2I8)')' CAEXSO: IBUFLEN.NE.ILREC',
     &                           IBUFLEN,ILREC
          CALL ABOR1(' CAEXSO: DIM ERROR IN MPE_RECV 1')
        ENDIF
        IOFF = NSTAGLOBS(IRECV,1)
        DO JOBS = 1 , IOBTOTP
          NSELOBS(IOFF+JOBS) = IBUFR(JOBS)
        ENDDO
      ENDDO  
      DEALLOCATE(IBUFS)
      DEALLOCATE(IBUFR)

!**-----------------------------------------------------------------------
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN     
      END SUBROUTINE CAEXSO
