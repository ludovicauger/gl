  PROGRAM MERGE_TWO

  USE RAD_BIAS

  IMPLICIT NONE

  TYPE(BIAS) :: tovs

  CHARACTER(LEN=2) :: dtxt

  INTEGER :: day, rec_num, tot_rec, ierr

  tot_rec = 0

  CALL OPEN_BIAS(UNIT=20,MODE='NEW')

  CALL OPEN_BIAS(UNIT=21)
  rec_num = 0
readloop1:&
  DO
    CALL READ_BIAS(UNIT=21,RADS=tovs,IERR=ierr)
    IF (ierr /= 0) EXIT readloop1

    CALL WRITE_BIAS(UNIT=20,RADS=tovs)
    rec_num = rec_num + 1
    tot_rec = tot_rec + 1
  ENDDO readloop1
  CALL CLOSE_BIAS(UNIT=21)
  PRINT *, 'FILE 1: RECORDS READ : ', rec_num

  CALL OPEN_BIAS(UNIT=22)
  rec_num = 0
readloop2:&
  DO
    CALL READ_BIAS(UNIT=22,RADS=tovs,IERR=ierr)
    IF (ierr /= 0) EXIT readloop2

    IF (tovs%day == 16) CYCLE readloop2

    CALL WRITE_BIAS(UNIT=20,RADS=tovs)
    rec_num = rec_num + 1
    tot_rec = tot_rec + 1
  ENDDO readloop2
  CALL CLOSE_BIAS(UNIT=22)
  PRINT *, 'FILE 2: RECORDS READ : ', rec_num

  CALL CLOSE_BIAS(UNIT=20)
  PRINT *, 'MERGE COMPLETE, TOTAL RECORDS WRITTEN : ', tot_rec

  END PROGRAM MERGE_TWO
