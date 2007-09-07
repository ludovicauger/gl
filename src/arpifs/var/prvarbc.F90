SUBROUTINE prvarbc (kversion)
!-----------------------------------------------------------------------
!   PRVARBC - Print table with variational bias parameter information
!
!   Purpose.
!   --------
!   Printing variational bias parameter information
!
!   Interface.
!   ----------
!   CALL prvarbc (kversion)
!
!   Input arguments:
!      kversion  - table version
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomvarbc, ONLY : YVARBC, NOBGROUP, JPMXNPRED, LCS
USE yomancs , ONLY : rmdi
USE yomlun  , ONLY : nulout

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: kversion 

INTEGER(KIND=JPIM) :: ibufrid, isensor, ichannl, incount, inparam
INTEGER(KIND=JPIM) :: jg, jp, ip
REAL(KIND=JPRB)    :: zobserr
CHARACTER(LEN=8)   :: clpred(0:JPMXNPRED)
REAL(KIND=JPRB)    :: zhook_handle

IF (lhook) CALL dr_hook('PRVARBC',0,zhook_handle)

DO ip = 0, JPMXNPRED
   
  IF (ip<10) THEN
    WRITE(clpred(ip),'(a1,i1,6x)') 'p', ip
  ELSE
    WRITE(clpred(ip),'(a1,i2,5x)') 'p', ip
  ENDIF
ENDDO

SELECT CASE (kversion)

CASE (1) ! parameter values

  WRITE(nulout,'(/,a,15x,a,4x,a)') &
   & 'Bias groups:','Active data:','Bias parameters:'  
  WRITE(nulout,'(5x,3(a6,1x),4x,a6,7x,99a8)') &
   & 'bufrid','sensor','channl',' count', clpred
  WRITE(nulout,'(a)') '(begin varbc table 1)'
  DO jg = 1, NOBGROUP
    ibufrid = YVARBC(jg)%NBUFRID
    isensor = YVARBC(jg)%NSENSOR
    ichannl = YVARBC(jg)%NCHANNL
    inparam = YVARBC(jg)%NPARAM
    incount = YVARBC(jg)%NCOUNT
    clpred(0:JPMXNPRED) = '   --   '
    DO jp = 1, inparam
      ip = YVARBC(jg)%NPREDCS(jp)
      IF (LCS(jg)) THEN
              clpred(ip) = '   TBD  '
      ELSEIF (YVARBC(jg)%APARAMS(jp)==rmdi) THEN
              clpred(ip) = '  RMDI  '
      ELSE
        WRITE(clpred(ip),'(f8.3)') YVARBC(jg)%APARAMS(jp)
      ENDIF
   ENDDO
    WRITE(nulout,'(i4,1x,3(i6,1x),2x,i8,4x,99a8)') &
     &    jg, ibufrid, isensor, ichannl, incount, clpred     
  ENDDO
  WRITE(nulout,'(a)') '(end varbc table 1)'

CASE (2) ! active data, background errors

  WRITE(nulout,'(/,a,20x,a,8x,a)') &
   & 'Bias groups:','Active data:','Background errors:'  
  WRITE(nulout,'(5x,3(a6,1x),5x,a6,2x,a6,7x,99a8)') &
   & 'bufrid','sensor','channl',' count','obserr', clpred
  WRITE(nulout,'(a)') '(begin varbc table 2)'
  DO jg = 1, NOBGROUP
    ibufrid = YVARBC(jg)%NBUFRID
    isensor = YVARBC(jg)%NSENSOR
    ichannl = YVARBC(jg)%NCHANNL
    inparam = YVARBC(jg)%NPARAM
    incount = YVARBC(jg)%NCOUNT
    IF (incount>0) THEN
      zobserr = YVARBC(jg)%OBSERR
      clpred(0:JPMXNPRED) = '    --  '
      DO jp = 1, inparam
        ip = YVARBC(jg)%NPREDCS(jp)
        IF (YVARBC(jg)%BKGERR(jp)>=0) THEN
          WRITE(clpred(ip),'(f8.4)') YVARBC(jg)%BKGERR(jp)
        ELSE
          clpred(ip) = '   Inf  '
        ENDIF
      ENDDO
      WRITE(nulout,'(i4,1x,3(i6,1x),3x,i8,f8.2,3x,99a8)') &
       & jg, ibufrid, isensor, ichannl, incount, zobserr, clpred            
    ENDIF
  ENDDO
  WRITE(nulout,'(a)') '(end varbc table 2)'

END SELECT
IF (lhook) CALL dr_hook('PRVARBC',1,zhook_handle)

END SUBROUTINE prvarbc
