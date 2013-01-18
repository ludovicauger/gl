SUBROUTINE antenna_read(stat)

  USE parkind1
  USE mod_antenna_correct

  IMPLICIT NONE

  ! subroutine parameters

  INTEGER (KIND=jpim), INTENT(OUT) :: stat

  ! local constants

  INTEGER (KIND=jpim), parameter :: effunit = 10

  ! local variables

  INTEGER (KIND=jpim) :: fov,ich
  REAL (KIND=jprb)    :: v            ! channel central vawenumber
  REAL (KIND=jprb)    :: eftspace     ! band corrected cold space temperature

  CHARACTER (LEN=80)  :: inbuf
  CHARACTER (LEN=7)   :: noaaid
  LOGICAL             :: found_sat

  stat = 0

  OPEN (UNIT=effunit, FILE="antenna_cor.dat", STATUS="OLD", FORM="FORMATTED", ACCESS="SEQUENTIAL", IOSTAT=stat)
  IF (stat.NE.0) THEN
    PRINT *, "error opening infput file"
    GOTO 1000
  ENDIF

  ! Read version number of the coefficients
  DO
    READ (effunit,'(A80)',err=999) inbuf
    IF (inbuf(1:9).EQ.'# Version') EXIT
  ENDDO
  READ (effunit,*,err=999) antcor_version

  ! read amsu-a central wavenumbers and band correction coeffs;
  ! precompute constants used in Planck/Inverse Planck function
  DO
    READ (effunit,'(A80)',err=999) inbuf
    IF (inbuf(1:20).EQ.'## AMSU-A wavenumber') EXIT
  ENDDO
  DO ich = 1,15
    READ (effunit,*,ERR=999) v, amsua_bandcor1(ich), amsua_bandcor2(ich)
    amsua_C2v(ich)       = C_2 * v
    amsua_C1v3(ich)      = C_1 * v**3
    eftspace             = amsua_bandcor2(ich) * tspace + amsua_bandcor1(ich)
    amsua_spacerad(ich)  = amsua_C1v3(ich) / (exp(amsua_C2v(ich)/eftspace) - 1.)
  ENDDO

  ! read mhs central wavenumbers and band correction coeffs;
  ! precompute constants used in Planck/Inverse Planck function
  DO
    READ (effunit,'(A80)',err=999) inbuf
    IF (inbuf(1:17).EQ.'## MHS wavenumber') EXIT
  ENDDO
  DO ich = 1,5
    READ (effunit,*,ERR=999) v, mhs_bandcor1(ich), mhs_bandcor2(ich)
    mhs_C2v(ich)      = C_2 * v
    mhs_C1v3(ich)     = C_1 * v**3
    eftspace          = mhs_bandcor2(ich) * tspace + mhs_bandcor1(ich)
    mhs_spacerad(ich) = mhs_C1v3(ich) / (exp(mhs_C2v(ich)/eftspace) - 1.)
  ENDDO

  ! read AMSU-A antenna efficiencies

  DO
    READ (effunit,'(A80)',err=999) inbuf
    IF (inbuf(1:7).EQ.'# Earth') EXIT
  ENDDO

  DO ich = 1,15
    READ(effunit,*, ERR=999) !skip channel number
    READ(effunit, "(10F8.6)", ERR=999)   &
        (amsua_eff_earth(fov,ich), fov=1,30), &
        (amsua_eff_platf(fov,ich), fov=1,30), &
        (amsua_eff_space(fov,ich), fov=1,30)
  ENDDO

  ! read MHS antenna efficiencies

  DO ich = 1,5
    READ(effunit,*, ERR=999) !skip channel number
    READ(effunit, "(10F8.6)", ERR=999)   &
        (mhs_eff_earth(fov,ich), fov=1,90), &
        (mhs_eff_platf(fov,ich), fov=1,90), &
        (mhs_eff_space(fov,ich), fov=1,90)
  ENDDO

  PRINT *, 'Antenna pattern correction coefficients were read'

  CLOSE(effunit)
  RETURN


     ! I/O error
999  CONTINUE
     CLOSE(effunit)
     PRINT *, 'error reading input file'
     stat = 1
1000 CONTINUE
     RETURN

END SUBROUTINE
