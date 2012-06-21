  PROGRAM GETPLT

! Reconstructs the "plt" files from the biascor_{sat}.out files.

  INTEGER, PARAMETER :: NBAND   = 6
  INTEGER, PARAMETER :: MAXCHAN = 20

  CHARACTER(LEN=100) :: line

  INTEGER :: nobs(NBAND)

  REAL :: unc_bias(MAXCHAN,NBAND), unc_std(MAXCHAN,NBAND)
  REAL :: cor_bias(MAXCHAN,NBAND), cor_std(MAXCHAN,NBAND)

  INTEGER :: i,j,k

  INTEGER :: NCHAN = 27
  NAMELIST /INPUTS/ NCHAN

! Start of Routine.
! -----------------

  READ(5,INPUTS,END=100)

  100 CONTINUE

  OPEN(10,FORM='FORMATTED')

  DO
    READ(10,*) line
!   PRINT *, line
    IF ( line(1:9) == 'CORRECTED' ) EXIT
  ENDDO

  READ(10,*)
  READ(10,*) nobs(1:NBAND)

  cor_bias(:,:) = 0.0
  cor_std(:,:)  = 0.0
  DO
    READ(10,*) j, ( cor_bias(j,k), cor_std(j,k), k=1, NBAND )
    IF (j == NCHAN) EXIT
  ENDDO

  DO
    READ(10,*) line
!   PRINT *, line
    IF ( line(1:11) == 'UNCORRECTED' ) EXIT
  ENDDO

  READ(10,*)
  READ(10,*) nobs(1:NBAND)

  unc_bias(:,:) = 0.0
  unc_std(:,:)  = 0.0
  DO
    READ(10,*) j, ( unc_bias(j,k), unc_std(j,k), k=1, NBAND )
    IF (j == NCHAN) EXIT
  ENDDO

  DO k=1, NBAND
    OPEN(UNIT=20+k,FORM='FORMATTED') ! Means
    OPEN(UNIT=30+k,FORM='FORMATTED') ! Std Devs.
    DO j=1, NCHAN
      WRITE(20+k,590) j, cor_bias(j,k), unc_bias(j,k)
      WRITE(30+k,590) j, cor_bias(j,k)+cor_std(j,k),  cor_bias(j,k)-cor_std(j,k)
    ENDDO
    CLOSE(20+k)
    CLOSE(30+k)
  ENDDO
  590 FORMAT(1X,I4,2F7.2)

  OPEN(UNIT=40,FORM='FORMATTED') ! Obs numbers
  WRITE(40,591) nobs(1:NBAND)
  CLOSE(40)
  591 FORMAT(1X,6I10)

! End of Routine
! --------------

  END PROGRAM GETPLT



