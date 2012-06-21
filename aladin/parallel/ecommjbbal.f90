      SUBROUTINE ECOMMJBBAL(KLEV,KSMAX,KSPEC2,
     &                      PFACT,PSDIV,PSTPS,PSHUM)

!**** *ECOMMJBBAL* Communicates GSA data

!**   Interface.
!     ----------
!        *CALL* *ECOMMJBBAL(..)

!     Explicit arguments : PFACT,PSDIV,PSTPS,PSHUM - data
!     -------------------- KLEV,KSMAX,KSPEC2  - dimensions
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Siroka *GMAP/EXT* after COMMJBBAL

!     Modifications.
!     --------------
!        Original: 98-04-21
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGFCE
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      REAL PFACT(KSPEC2)
      REAL PSDIV(KLEV,KLEV,0:KSMAX),PSTPS(KLEV+1,2*KLEV,0:KSMAX),
     &     PSHUM(KLEV,3*KLEV+1,0:KSMAX)
      REAL,ALLOCATABLE :: ZBUF(:)

      IBFLENR=KSPEC2+KLEV*KLEV*(KSMAX+1)+(KLEV+1)*(2*KLEV)*(KSMAX+1)
     &              +KLEV*(3*KLEV+1)*(KSMAX+1)
      ALLOCATE(ZBUF(IBFLENR))

      ISZF = SIZE(PFACT)
      ISZD = SIZE(PSDIV)
      ISZT = SIZE(PSTPS)
      ISZH = SIZE(PSHUM)

      IOMASTER = 1
      ITAG1 = MTAGFCE+2

      IF (MYPROC.EQ.IOMASTER) THEN

        IOFF = 0
        ZBUF(IOFF+1:IOFF+ISZF) = PFACT(:)
        IOFF = IOFF+ISZF
        ZBUF(IOFF+1:IOFF+ISZD) =
     &     RESHAPE(PSDIV,SHAPE(ZBUF(IOFF+1:IOFF+ISZD)))
        IOFF = IOFF+ISZD
        ZBUF(IOFF+1:IOFF+ISZT) =
     &     RESHAPE(PSTPS,SHAPE(ZBUF(IOFF+1:IOFF+ISZT)))
        IOFF = IOFF+ISZT
        ZBUF(IOFF+1:IOFF+ISZH) =
     &     RESHAPE(PSHUM,SHAPE(ZBUF(IOFF+1:IOFF+ISZH)))
        IOFF = IOFF+ISZH

        IF(IOFF.NE.IBFLENR) THEN
          WRITE(NULOUT,*)' ECOMMJBBAL: IOFF.NE.IBFLENR ',IOFF,IBFLENR
          CALL ABOR1('ECOMMJBBAL: IOFF.NE.IBFLENR ')
        ENDIF

        DO JROC=2,NPROC
          CALL MPE_SEND(ZBUF,IBFLENR,MREALT,NPRCIDS(JROC),ITAG1,0,0,
     &     0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' ECOMMJBBAL : ERROR IN MPE_SEND')
        ENDDO
      ELSE
        CALL MPE_RECV(ZBUF,IBFLENR,MREALT,NPRCIDS(IOMASTER),ITAG1,0,
     &   0,0,IMSGLEN,ISENDR,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' ECOMMJBBAL : ERROR IN MPE_RECV')
        IF (IMSGLEN.NE.IBFLENR) CALL ABOR1('ECOMMJBBAL : '//
     &   ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')

        IOFF = 0
        PFACT(:) = ZBUF(IOFF+1:IOFF+ISZF)
        IOFF = IOFF+ISZF
        PSDIV(:,:,:) =
     &     RESHAPE(ZBUF(IOFF+1:IOFF+ISZD),SHAPE(PSDIV))
        IOFF = IOFF+ISZD
        PSTPS(:,:,:) =
     &     RESHAPE(ZBUF(IOFF+1:IOFF+ISZT),SHAPE(PSTPS))
        IOFF = IOFF+ISZT
        PSHUM(:,:,:) =
     &     RESHAPE(ZBUF(IOFF+1:IOFF+ISZH),SHAPE(PSHUM))
        IOFF = IOFF+ISZH
      ENDIF

      RETURN
      END SUBROUTINE ECOMMJBBAL

