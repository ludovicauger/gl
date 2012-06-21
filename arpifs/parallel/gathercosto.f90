      SUBROUTINE GATHERCOSTO(PFJO,PFJOS,PFJOG,PFJOSG)

!**** *GATHERCOSTO*  - Gather Jo function contributions

!     Purpose.
!     --------
!           Build up global reproducible and diagnostic Jo cost function arrays

!**   Interface.
!     ----------
!        *CALL* *GATHERCOSTO(..)

!        Explicit arguments :
!        --------------------
!        PFJO    : Local diagnostic Jo (FJO)
!        PFJOS   : Local reproducible Jo cost function (FJOS)
!        PFJOG   : Global diagnostic Jo (FJO)
!        PFJOSG  : Global reproducible Jo cost function (FJOS)

!        Implicit arguments :
!        --------------------
!        None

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
!        Mats Hamrud ECMWF

!     Modifications.
!     --------------
!        Original  : 96-04-04
!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NACTIM   ,NOBTOTM
      USE YOMCT0   , ONLY : NPROC    ,LMESSP
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NCOSTLAG ,MYSENDG  ,
     &            MYRECVG
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGCOST
      USE YOMGLOBS , ONLY : NOBTOTP  ,NTSLTOBP ,NSTAGLOBS
      USE YOMECTAB , ONLY : NTSLTOB  ,NTSLTOBOFF

      IMPLICIT LOGICAL(L)
      REAL,INTENT(IN)  :: PFJO  (:,:,:,:,:)
      REAL,INTENT(IN)  :: PFJOS (:)
      REAL,INTENT(OUT) :: PFJOG (:,:,:,:,:)
      REAL,INTENT(OUT) :: PFJOSG(:)
! === END OF INTERFACE BLOCK ===

      REAL ZCOMSEND(SIZE(PFJO)+SIZE(PFJOS))
      REAL ZCOMRECV(SIZE(PFJOG)+NOBTOTM)
      REAL ZFJOBUF(SIZE(PFJO))
!     ------------------------------------------------------------------

      IBUFSEND = SIZE(ZCOMSEND)
      IBUFRECV = SIZE(ZCOMRECV)
      ISZFJO = SIZE(PFJO)

!     1.    Store this PE's cost function contributions in global array
!           -----------------------------------------------------------

      ZFJOBUF(:) = RESHAPE(PFJO,SHAPE(ZFJOBUF))
      DO JTSLOT=1,NACTIM
        IOFF  = NTSLTOBOFF(JTSLOT)
        INOBS = NTSLTOB(JTSLOT)
        IF (LMESSP) THEN
          IOFFG = NSTAGLOBS(MYPROC,JTSLOT)
        ELSE
          IOFFG = IOFF
        ENDIF
        PFJOSG(IOFFG+1:IOFFG+INOBS) = PFJOS(IOFF+1:IOFF+INOBS)
      ENDDO

!     2.    Send local arrays to all other PEs
!           ----------------------------------

      IF (NPROC.GT.1) THEN
        ITAG = MTAGCOST
        ZCOMSEND(1:ISZFJO) = ZFJOBUF(:)
        ZCOMSEND(ISZFJO+1:) = PFJOS(:)
        DO JROC=1,NPROC-1+NCOSTLAG

          IF (JROC.LT.NPROC) THEN
            ISEND = MYSENDG(JROC)
            CALL MPE_SEND(ZCOMSEND,IBUFSEND,MREALT,NPRCIDS(ISEND),
     &       ITAG,0,0,0,IERR)
            IF(IERR.LT.0) CALL ABOR1(' GATHERCOST1 : ERROR IN MPE_SEND')
          ENDIF

          IF (JROC.GT.NCOSTLAG) THEN
            IRECV = MYRECVG(JROC)
            CALL MPE_RECV(ZCOMRECV,IBUFRECV,MREALT,NPRCIDS(IRECV),
     &       ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
            IF(IERR.LT.0) CALL ABOR1(' GATHERCOST1 : ERROR IN MPE_RECV')

            IF (ILREC.NE.SIZE(PFJOG)+NOBTOTP(IRECV)) 
     &       CALL ABOR1
     &       ('GATHERCOSTO : RECEIVED MESSAGE HAS WRONG LENGTH')

            ZFJOBUF(:) = ZFJOBUF(:) + ZCOMRECV(1:ISZFJO)

            IOFF = ISZFJO
            DO JTSLOT=1,NACTIM
              IOFFG = NSTAGLOBS(IRECV,JTSLOT)
              INOBS = NTSLTOBP(IRECV,JTSLOT)
              PFJOSG(IOFFG+1:IOFFG+INOBS) = ZCOMRECV(IOFF+1:IOFF+INOBS)
              IOFF = IOFF+INOBS
            ENDDO

          ENDIF
        ENDDO
      ENDIF
      PFJOG(:,:,:,:,:) = RESHAPE(ZFJOBUF,SHAPE(PFJOG))
 
      RETURN
      END SUBROUTINE GATHERCOSTO
