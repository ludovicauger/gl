SUBROUTINE check_path(dtg,ll,path,fname)

 IMPLICIT NONE

 INTEGER,          INTENT(IN   ) :: dtg,ll

 CHARACTER(LEN=*), INTENT(IN   ) :: path
 CHARACTER(LEN=*), INTENT(INOUT) :: fname
 
 INTEGER :: yy,mm,dd,hh,ind

 !------------------------------------------------

 yy = dtg /1000000
 mm = MOD (dtg/10000,100)
 dd = MOD (dtg/100  ,100)
 hh = MOD (dtg      ,100)
 
 fname = TRIM(PATH)

 DO
   ind = INDEX(fname,'YYYY')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+3),'(I4.4)') yy
 ENDDO

 DO
   ind = INDEX(fname,'MM')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+1),'(I2.2)') mm
 ENDDO

 DO
   ind = INDEX(fname,'DD')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+1),'(I2.2)') dd
 ENDDO

 DO
   ind = INDEX(fname,'HH')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+1),'(I2.2)') hh
 ENDDO

 DO
   ind = INDEX(fname,'LLL')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+2),'(I3.3)') ll
 ENDDO

 WRITE(6,*)'Your filename is:',TRIM(fname)
 
 RETURN

END SUBROUTINE check_path
