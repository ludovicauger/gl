      SUBROUTINE SUJBKAL

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCVA   , ONLY : NVADIM,NVAFRE,RCOVK
      USE YOMKAL   , ONLY : LVORCOV
      USE YOMLUN   , ONLY : NULOUT

!**** *SUJBKAL* - Setup of the Jb operators implied by the Kalman filter.

!     Purpose. Set up the error covariance model.
!     --------

!     Interface. CALL SUJBKAL
!     ----------

!     Implicit arguments : parameters in common YOMJG (already set up in SUJB)
!     -------------------- and Jb-related files.

!     Method.
!     -------
!        Depending on the type of Kalman filter :
!         1) Non-preconditioned explicit Kalman filter :
!              a. Allocate nvadim x nvadim matrix
!              b. Read it from compressed file
!              It will be used in sim4d, not in the preconditioner.

!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     97-08-14 F.Bouttier : write original
!     ------------------------------------------------------------------

      IMPLICIT LOGICAL(L)
      REAL, ALLOCATABLE :: ZBUF(:,:)
      CHARACTER CLID*8,CLCOM*70
!     -----------------------------------------------------------------

!        1. Case of non-preconditioned explicit Kalman filter

!     gotta clean the GSA ID for Hessian
      WRITE(NULOUT,*) ' SUJBKAL, case LEXPJB : using',
     &      ' explicit background error covariance matrix'

!           Allocate covariance array

      IDIMCOV=NVADIM
      IF (LVORCOV) IDIMCOV=NVAFRE*NFLEVG
      ALLOCATE(RCOVK(IDIMCOV,IDIMCOV))
      WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 
     &            'RCOVK    ',SIZE(RCOVK    ),SHAPE(RCOVK    )

!           Read inverse covariance data

      WRITE(NULOUT,*) ' Reading data into matrix RCOVK, shape=',
     &      SHAPE(RCOVK)
      RCOVK(:,:)=0.
!     Read header & allocate buffer
      OPEN(NULTMP,FILE='jbinvcov.cv',FORM='UNFORMATTED')
      READ(NULTMP) CLID
      READ(NULTMP) CLCOM
      WRITE(NULOUT,*) 'Read GSA file ID=',CLID
      WRITE(NULOUT,*) 'Comment=',CLCOM
      READ(NULTMP) IORIG,IDATE,ITIME,INBSET
      WRITE(NULOUT,*) 'Time, date, nbset=',IDATE,ITIME,INBSET
      WRITE(NULOUT,*) 'Reading GSA set...'
      READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
      WRITE(NULOUT,*) 'nb buffers, typmat, distrib, def length=',
     &               INBMAT,ITYPMAT,ISETDIST,ILENDEF
      IF ((ITYPMAT/=6).OR.(ISETDIST/=5).OR.(ILENDEF/=1))
     &               CALL ABOR1('SUJBKAL - Bad GSA header for Hessian')
      READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ICORD1,ICORD2
      READ(NULTMP)
      READ(NULTMP)
      IDBUF=IDIM1
      IDCOV=IDIM2-1
      WRITE(NULOUT,*) 'buffer factor=',IDBUF
      WRITE(NULOUT,*) 'matrix dimension=',IDCOV
      IF (.NOT.LVORCOV.AND.(IDCOV/=NVADIM) )
     &        CALL ABOR1('SUJBKAL - IDCOV/=NVADIM')
      IF (LVORCOV.AND.(IDCOV/=NVAFRE*NFLEVG) )
     &        CALL ABOR1('SUJBKAL - IDCOV/=NVAFRE*NFLEVG')
      WRITE(NULOUT,*) '     I/O buffer factor=',IDBUF,
     &            ' buffer size=',(IDBUF*(IDCOV+1)*8)/1000,'Kbytes'
      IF (ALLOCATED(ZBUF)) DEALLOCATE(ZBUF)
      ALLOCATE(ZBUF(IDBUF,IDCOV+1))
      INREC=(IDCOV-1)/(2*IDBUF)+1
      WRITE(NULOUT,*) 'Reading Hessian matrix file, nb records=',INREC
      IF (INREC/=INBMAT) CALL ABOR1('RDHESS - Bad number of records')

!         Read matrix defs and despatch buffer into matrix
      DO JREC=1,INREC
!       Special I/O layer of 32-bit reals :
!       Read  GSA matrix definition = 1 real, 1 matrix, 1 integer
        CALL IOKIND4(NULOUT,NULTMP,'R',
     &                ZIND1,ZBUF,IDBUF,IDCOV+1,ICHKWD)
        IF(ICHKWD/=3141592) CALL ABOR1('SUJBKAL - Bad GSA check word')
!       Indices of lines to process
        IIND1=(JREC-1)*IDBUF+1
        IIND2=MIN(IIND1+IDBUF-1,(IDCOV/2)+1)
        IF ( INT(ZIND1)/=IIND1 ) THEN
          WRITE(NULOUT,*) ' Error zind1,iind1=',ZIND1,IIND1
          CALL ABOR1('SUJBKAL - GSA deflist/lineno inconsistency')
        ENDIF
        DO JL=IIND1,IIND2
!         Index inside buffer
          II=JL-IIND1+1
          RCOVK(JL,1:JL)=ZBUF(II,1:JL)
          RCOVK(1:JL,JL)=ZBUF(II,1:JL)
!         Symmetric to JL (we duplicate the middle line if idcov is even)
          IM=IDCOV-JL+1
          RCOVK(IM,1:IM)=ZBUF(II,JL+1:IDCOV+1)
          RCOVK(1:IM,IM)=ZBUF(II,JL+1:IDCOV+1)
        ENDDO
      ENDDO
      CLOSE(NULTMP)
      WRITE(NULOUT,*) ' Inverse cov checksum=',SUM(RCOVK(:,:))
      WRITE(NULOUT,*) ' SUJBKAL  inverse cov successfully read ok.'

      WRITE(NULOUT,*) ' 10x10 Corner of matrix :'
      DO JJ=1,10
        WRITE(NULOUT,'(10(1x,g11.4))') (RCOVK(JJ,JK),JK=1,10)
      ENDDO

!     Jb needs to be halved if the input matrix is the inverse Hessian
      RCOVK(:,:)=RCOVK(:,:)/2.

      RETURN
      END
