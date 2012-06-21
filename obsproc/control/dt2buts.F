      SUBROUTINE DT2BUTS(KDATE,KTIME,KSLOT)

!**** SUBROUTINE DT2BUTS - FIND OUT BUFR TIME SLOT                             

!        D. VASILJEVIC   ECMWF     30/9/94                                      

!**   PURPOSE                                                                   
!     -------                                                                   

!        FIND OUT BUFR TIME SLOT FROM DATE AND TIME 

!**   INTERFACE                                                                 
!     ---------                                                                 

!        CALL DT2BUTS(KNOSLTS,KDATE,KTIME,KSLOT)
!     WHERE:
!           KNOSLTS = TOTAL NO. OF TIME SLOTS

!        DT2BUTS IS CALLED BY

!**   METHOD                                                                    
!     ------                                                                    

!**   EXTERNALS
!     ---------

!        TIMDIF -
!        ENDRUN -


!-----------------------------------------------------------------------        


      USE COMBUFR  , ONLY : NBFDATE  ,NBFTIME
      USE YOMGLP   , ONLY : NANCDY   ,NANMIN   ,NOBF
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        1.             FIND OUT BUFR TIME SLOT                               
!                       -----------------------                               

 1    
     &  CONTINUE                                                                  

!*          1.0         KEEP SOME PARAMETERS

      IANCDY = NANCDY
      IANMIN = NANMIN


!*          1.1         LOOP OVER ALL BUFR TIME SLOTS

      ITMO100= KTIME / 100
      DO JT = 1 , NOBF
        NANCDY = IYMD2C(NBFDATE(JT))
        IANHOU = NBFTIME(JT) / 10000
        NANMIN = IANHOU * 60
        CALL TIMDIF(KDATE,ITMO100,ZTIMDIF)
        IF(ABS(ZTIMDIF).GT.180.)                   GO TO 1101
        KSLOT  = JT  
        GO TO 112
 1101   continue
      ENDDO

!*          1.1.1       NO TIME SLOT FOUND

      WRITE(NOUT,'(''0ERROR IN DT2BUTS'')')
      WRITE(NOUT,'('' NO BUFR TIME SLOT FOUND'')')
      CALL ENDRUN

!*          1.1.2       CHECK LIMITS

 112  CONTINUE
      IF(KSLOT.LT.   0.OR.
     &   KSLOT.GT.NOBF    ) THEN
        WRITE(NOUT,'(''0ERROR IN DT2BUTS'')')
        WRITE(NOUT,'('' FOUND BUFR TIME SLOT OUT OF RANGE'')')
        CALL ENDRUN
      ENDIF

!*          1.2         RESTORE SAVED PARAMETERS

      NANCDY = IANCDY
      NANMIN = IANMIN
!*                                                                              
!-----------------------------------------------------------------------        

!        2.             RETURN
!                       ------

 2    
     &  CONTINUE                                                                  
      RETURN
      END SUBROUTINE DT2BUTS
