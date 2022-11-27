SUBROUTINE check_path(dtg,ll,mbr,path,fname)

 USE glkind, ONLY: jpim,jpib
 IMPLICIT NONE

 INTEGER(KIND=jpib), INTENT(IN   ) :: dtg
 INTEGER(KIND=jpim), INTENT(IN   ) :: ll,mbr

 CHARACTER(LEN=*), INTENT(IN   ) :: path
 CHARACTER(LEN=*), INTENT(INOUT) :: fname
 
 INTEGER(KIND=jpim) :: yy,mm,dd,hh,mn,lh,lm,ind,plen

 !------------------------------------------------

 yy = dtg /100000000
 mm = MOD (dtg/1000000,100)
 dd = MOD (dtg/10000  ,100)
 hh = MOD (dtg/100    ,100)
 mn = MOD (dtg        ,100)

 lm = MOD(ll,60)
 lh = (ll-lm)/60
 
 fname = TRIM(PATH)
 plen  = LEN(TRIM(PATH))

 DO
   ind = INDEX(fname,'@YYYY@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+3),'(I4.4)') yy
   fname=fname(1:ind+3)//fname(ind+6:plen)
 ENDDO

 DO
   ind = INDEX(fname,'@MM@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+1),'(I2.2)') mm
   fname=fname(1:ind+1)//fname(ind+4:plen)
 ENDDO

 DO
   ind = INDEX(fname,'@DD@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+1),'(I2.2)') dd
   fname=fname(1:ind+1)//fname(ind+4:plen)
 ENDDO

 DO
   ind = INDEX(fname,'@HH@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+1),'(I2.2)') hh
   fname=fname(1:ind+1)//fname(ind+4:plen)
 ENDDO

 DO
   ind = INDEX(fname,'@mm@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+1),'(I2.2)') mn
   fname=fname(1:ind+1)//fname(ind+4:plen)
 ENDDO


 DO
   ind = INDEX(fname,'@LLL@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+2),'(I3.3)') lh
   fname=fname(1:ind+2)//fname(ind+5:plen)
 ENDDO

 DO
   ind = INDEX(fname,'@LLH@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+2),'(I3.3)') lh
   fname=fname(1:ind+2)//fname(ind+5:plen)
 ENDDO

 DO
   ind = INDEX(fname,'@LLLL@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+3),'(I4.4)') lh
   fname=fname(1:ind+3)//fname(ind+6:plen)
 ENDDO

 DO
   ind = INDEX(fname,'@LLLH@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+3),'(I4.4)') lh
   fname=fname(1:ind+3)//fname(ind+6:plen)
 ENDDO

 DO
   ind = INDEX(fname,'@LL@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+1),'(I2.2)') lh
   fname=fname(1:ind+1)//fname(ind+4:plen)
 ENDDO

 DO
   ind = INDEX(fname,'@LH@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+1),'(I2.2)') lh
   fname=fname(1:ind+1)//fname(ind+4:plen)
 ENDDO

 DO
   ind = INDEX(fname,'@LM@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+1),'(I2.2)') lm
   fname=fname(1:ind+1)//fname(ind+4:plen)
 ENDDO

 IF ( mbr /= -1 ) THEN
  DO
   ind = INDEX(fname,'@MBR@')
   IF ( ind == 0 ) EXIT
   WRITE(fname(ind:ind+2),'(I3.3)') mbr
   fname=fname(1:ind+2)//fname(ind+5:plen)
  ENDDO
 ENDIF

 RETURN

END SUBROUTINE check_path
