  PROGRAM MERGE_BIAS

  USE RAD_BIAS

  IMPLICIT NONE

  TYPE(BIAS) :: tovs

  CHARACTER(LEN=2) :: dtxt

  INTEGER :: day, rec_num, tot_rec, ierr

  tot_rec = 0

  CALL OPEN_BIAS(UNIT=20,NAME='biasprep_206.d',MODE='NEW')
dayloop:&
  DO day=1, 11

    rec_num = 0

    IF (day < 10) THEN
      WRITE(dtxt,10) 0, day
    ELSE
      WRITE(dtxt,11) day
    ENDIF
    10 FORMAT(2I1)
    11 FORMAT(I2)

    CALL OPEN_BIAS(UNIT=21,NAME='biasprep_206.d'//dtxt)

readloop:&
    DO
      CALL READ_BIAS(UNIT=21,RADS=tovs,IERR=ierr)
      IF (ierr /= 0) EXIT readloop

      CALL WRITE_BIAS(UNIT=20,RADS=tovs)
      rec_num = rec_num + 1
      tot_rec = tot_rec + 1
    ENDDO readloop

  CALL CLOSE_BIAS(UNIT=21)
  CALL SYSTEM('rm biasprep_206.d'//dtxt)

  PRINT *, 'DAY '//dtxt//' RECORDS READ : ', rec_num
  ENDDO dayloop

  CALL CLOSE_BIAS(UNIT=20)
  PRINT *, 'MERGE COMPLETE, TOTAL RECORDS WRITTEN : ', tot_rec

  END PROGRAM MERGE_BIAS
