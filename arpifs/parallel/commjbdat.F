      SUBROUTINE COMMJBDAT(CDJBTYPE,KLEV,KSMAX,PPDAT,
     &                     PFCOVTPS,PFCOVQ,PFCOVD,PFCOVP,PFCOVO3)

!**** *COMMJBDAT* Communicates GSA data

!**   Interface.
!     ----------
!        *CALL* *COMMJBDAT(..) 

!     Explicit arguments : CDJBTYPE               - config string
!     -------------------- KLEV,KSMAX             - dimensions
!                          PPDAT,PFCOVTPS,PFCOVQ,
!                          PFCOVD,PFCOVP,PFCOVO3  - data
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV -   communication interface

!     Author.
!     -------
!        M. Hamrud  *ECMWF*

!     Modifications.
!     --------------
!       Original : 96-07-26 
!       F.Bouttier 96-11-12 : cater for STABAL96 Jb configuration
!       E.Holm     97-09-25 : included ozone
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC
      USE YOMDIM   , ONLY : LSPO3
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGFCE
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      REAL PFCOVTPS(KLEV+1,KLEV+1,0:KSMAX)
      REAL PFCOVQ  (KLEV,KLEV,0:KSMAX),PFCOVD (KLEV,KLEV,0:KSMAX)
      REAL PFCOVP  (KLEV,KLEV,0:KSMAX),PFCOVO3(KLEV,KLEV,0:KSMAX)
      REAL PPDAT(KLEV+1)
      REAL,ALLOCATABLE :: ZBUF(:)

      IBFLENR=(KLEV+1)+(KLEV+1)*(KLEV+1)*(KSMAX+1)+KLEV*KLEV*(KSMAX+1)
      IF(CDJBTYPE=='STABAL96')THEN
        IF(LSPO3)THEN
          IBFLENR=IBFLENR+3*KLEV*KLEV*(KSMAX+1)
        ELSE
          IBFLENR=IBFLENR+2*KLEV*KLEV*(KSMAX+1)
        ENDIF
      ENDIF

      ALLOCATE(ZBUF(IBFLENR))

      ISZD = SIZE(PPDAT)
      ISZ1 = SIZE(PFCOVTPS)
      ISZ0 = SIZE(PFCOVQ)

      IOMASTER = 1
      ITAG1 = MTAGFCE+2

      IF (MYPROC.EQ.IOMASTER) THEN

        IOFF = 0
        ZBUF(IOFF+1:IOFF+ISZD) = PPDAT(:)
        IOFF = IOFF+ISZD 
        ZBUF(IOFF+1:IOFF+ISZ1) =
     &     RESHAPE(PFCOVTPS,SHAPE(ZBUF(IOFF+1:IOFF+ISZ1)))
        IOFF = IOFF+ISZ1
        ZBUF(IOFF+1:IOFF+ISZ0) =
     &     RESHAPE(PFCOVQ,SHAPE(ZBUF(IOFF+1:IOFF+ISZ0)))
        IOFF = IOFF+ISZ0
        IF(CDJBTYPE=='STABAL96') THEN
          ZBUF(IOFF+1:IOFF+ISZ0) =
     &       RESHAPE(PFCOVD,SHAPE(ZBUF(IOFF+1:IOFF+ISZ0)))
          IOFF = IOFF+ISZ0
          ZBUF(IOFF+1:IOFF+ISZ0) =
     &       RESHAPE(PFCOVP,SHAPE(ZBUF(IOFF+1:IOFF+ISZ0)))
          IOFF = IOFF+ISZ0
          IF(LSPO3)THEN
            ZBUF(IOFF+1:IOFF+ISZ0) =
     &         RESHAPE(PFCOVO3,SHAPE(ZBUF(IOFF+1:IOFF+ISZ0)))
            IOFF = IOFF+ISZ0
          ENDIF
        ENDIF

        IF(IOFF.NE.IBFLENR) THEN
          WRITE(NULOUT,*)' COMMJBDAT: IOFF.NE.IBFLENR ',IOFF,IBFLENR
          CALL ABOR1('COMMJBDAT: IOFF.NE.IBFLENR ')
        ENDIF

        DO JROC=2,NPROC
          CALL MPE_SEND(ZBUF,IBFLENR,MREALT,NPRCIDS(JROC),ITAG1,0,0,
     &     0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' COMMJBDAT : ERROR IN MPE_SEND')
        ENDDO
      ELSE
        CALL MPE_RECV(ZBUF,IBFLENR,MREALT,NPRCIDS(IOMASTER),ITAG1,0,
     &   0,0,IMSGLEN,ISENDR,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' COMMJBDAT : ERROR IN MPE_RECV')
        IF (IMSGLEN.NE.IBFLENR) CALL ABOR1('COMMJBDAT : '//
     &   ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')

        IOFF = 0
        PPDAT(:) = ZBUF(IOFF+1:IOFF+ISZD)
        IOFF = IOFF+ISZD 
        PFCOVTPS(:,:,:) =
     &     RESHAPE(ZBUF(IOFF+1:IOFF+ISZ1),SHAPE(PFCOVTPS))
        IOFF = IOFF+ISZ1
        PFCOVQ(:,:,:) =
     &     RESHAPE(ZBUF(IOFF+1:IOFF+ISZ0),SHAPE(PFCOVQ))
        IOFF = IOFF+ISZ0
        IF(CDJBTYPE=='STABAL96') THEN
          PFCOVD(:,:,:) =
     &       RESHAPE(ZBUF(IOFF+1:IOFF+ISZ0),SHAPE(PFCOVD))
          IOFF = IOFF+ISZ0
          PFCOVP(:,:,:) =
     &       RESHAPE(ZBUF(IOFF+1:IOFF+ISZ0),SHAPE(PFCOVP))
          IOFF = IOFF+ISZ0
          IF(LSPO3)THEN
            PFCOVO3(:,:,:) =
     &         RESHAPE(ZBUF(IOFF+1:IOFF+ISZ0),SHAPE(PFCOVO3))
            IOFF = IOFF+ISZ0
          ENDIF
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE COMMJBDAT
