      SUBROUTINE COMMJBBAL(KLEV,KSMAX,KSPEC2,
     &                     PFACT1,PFACT2,PSDIV,PSTPS,PSO3)

!**** *COMMJBBAL* Communicates GSA data

!**   Interface.
!     ----------
!        *CALL* *COMMJBBAL(..) 

!     Explicit arguments : CDJBTYPE                       - config string
!     -------------------- KLEV,KSMAX,KSPEC2              - dimensions
!                          PFACT1,PFACT2,PSDIV,PSTPS,PSO3 - data

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Externals:
!     ---------
!        MPE_SEND, MPE_RECV -  communication interface
!     Author.
!     -------
!        F. Bouttier and M. Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-11-13 
!        E. Holm   97-09-25: Included ozone
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC
      USE YOMDIM   , ONLY : LSPO3
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGFCE
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      REAL PFACT1(KSPEC2),PFACT2(KSPEC2)
      REAL PSDIV(KLEV,KLEV,0:KSMAX),PSO3(KLEV,KLEV,0:KSMAX)
      REAL PSTPS(KLEV+1,2*KLEV,0:KSMAX)
      REAL,ALLOCATABLE :: ZBUF(:)

      IF(LSPO3)THEN
        IBFLENR=KSPEC2+KSPEC2+2*KLEV*KLEV*(KSMAX+1)
     &                 +(KLEV+1)*(2*KLEV)*(KSMAX+1)
      ELSE
        IBFLENR=KSPEC2+KSPEC2+  KLEV*KLEV*(KSMAX+1)
     &                 +(KLEV+1)*(2*KLEV)*(KSMAX+1)
      ENDIF

      ALLOCATE(ZBUF(IBFLENR))

      ISZF = SIZE(PFACT1)
      ISZD = SIZE(PSDIV)
      ISZT = SIZE(PSTPS)

      IOMASTER = 1
      ITAG1 = MTAGFCE+2

      IF (MYPROC.EQ.IOMASTER) THEN

        IOFF = 0
        ZBUF(IOFF+1:IOFF+ISZF) = PFACT1(:)
        IOFF = IOFF+ISZF 
        ZBUF(IOFF+1:IOFF+ISZF) = PFACT2(:)
        IOFF = IOFF+ISZF 
        ZBUF(IOFF+1:IOFF+ISZD) =
     &     RESHAPE(PSDIV,SHAPE(ZBUF(IOFF+1:IOFF+ISZD)))
        IOFF = IOFF+ISZD
        ZBUF(IOFF+1:IOFF+ISZT) =
     &     RESHAPE(PSTPS,SHAPE(ZBUF(IOFF+1:IOFF+ISZT)))
        IOFF = IOFF+ISZT
        IF(LSPO3)THEN
          ZBUF(IOFF+1:IOFF+ISZD) =
     &       RESHAPE(PSO3,SHAPE(ZBUF(IOFF+1:IOFF+ISZD)))
          IOFF = IOFF+ISZD
        ENDIF

        IF(IOFF.NE.IBFLENR) THEN
          WRITE(NULOUT,*)' COMMJBBAL: IOFF.NE.IBFLENR ',IOFF,IBFLENR
          CALL ABOR1('COMMJBBAL: IOFF.NE.IBFLENR ')
        ENDIF

        DO JROC=2,NPROC
          CALL MPE_SEND(ZBUF,IBFLENR,MREALT,NPRCIDS(JROC),ITAG1,0,0,
     &     0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' COMMJBBAL : ERROR IN MPE_SEND')
        ENDDO
      ELSE
        CALL MPE_RECV(ZBUF,IBFLENR,MREALT,NPRCIDS(IOMASTER),ITAG1,0,
     &   0,0,IMSGLEN,ISENDR,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' COMMJBDAT : ERROR IN MPE_RECV')
        IF (IMSGLEN.NE.IBFLENR) CALL ABOR1('COMMJBDAT : '//
     &   ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')

        IOFF = 0
        PFACT1(:) = ZBUF(IOFF+1:IOFF+ISZF)
        IOFF = IOFF+ISZF 
        PFACT2(:) = ZBUF(IOFF+1:IOFF+ISZF)
        IOFF = IOFF+ISZF 
        PSDIV(:,:,:) =
     &     RESHAPE(ZBUF(IOFF+1:IOFF+ISZD),SHAPE(PSDIV))
        IOFF = IOFF+ISZD
        PSTPS(:,:,:) =
     &     RESHAPE(ZBUF(IOFF+1:IOFF+ISZT),SHAPE(PSTPS))
        IOFF = IOFF+ISZT
        IF(LSPO3)THEN
          PSO3(:,:,:) =
     &       RESHAPE(ZBUF(IOFF+1:IOFF+ISZD),SHAPE(PSO3))
          IOFF = IOFF+ISZD
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE COMMJBBAL
