C..................................................................
C
      SUBROUTINE WRIPRO (X) 
C
C Write the background profile and the retrieved profile            
C
C...................................................................
      USE YOMCHAN
      IMPLICIT NONE
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "dimens.h"
#include "level.h"
#include "profil.h"
#include "rtpara.h"
#include "obs.h"
#include "modtb.h"
#include "xbsat.h"
#include "debug.h"
C
      REAL X(*)
C Local:
      REAL ZTPW
      REAL ZRH(JPFIXL), ZQWSAT(JPFIXL)
      REAL ZQ(JPFIXL),ZQL(JPFIXL),ZQLB(JPFIXL)
      INTEGER I,IOBS,NBNIV     
C...................................................................
C
      IF (DEBUG.LT.0.) GOTO 9999
C      
      NBNIV=JPFIXL
C
C Convert X to profil
      CALL COPYX ( -1, X )
C
C Reform the humidity profile      
      DO I=1,JPTOPQ-1
        ZQ(I)=QUP(I)
      ENDDO
      DO I=JPTOPQ,JPBOTQ
        ZQ(I)=Q(I)
      ENDDO
        
C TPW for 1DVAR
C     Use QTOTPW with a single observation (dimension IOBS = 1)
      IOBS=1
      CALL QTOTPW ( IOBS, NBNIV, PF, ZQ, ZTPW )
C        
      CALL PSATWAT ( 2, IOBS, NBNIV, PF, TA, ZQ, ZQWSAT, ZRH )
C      
      IF (DEBUG.GE.2) THEN
        DO I=1,NBNIV
          ZQL(I)=CLS(I)*CLW
          ZQLB(I)=CLS(I)*CLWB
        ENDDO
C          
        WRITE (6,'( A3, A10, A10, 2A14, 2A10, 2A10 )' )
     .    'i','P mBar','T Kelvin',
     .    'Q kg/kg','Q background','RH','RH back','Ql ','Ql back'
C
        DO I=1,NBNIV
          WRITE (6,'( I3, F10.2, F10.2, 2E14.4, 2F10.3, 2E10.3 )')
     .    I,PF(I),TA(I),Q(I),QB(I),ZRH(I),RHB(I),ZQL(I),ZQLB(I)
        ENDDO
      ENDIF
C      
      IF (DEBUG.GE.0) THEN
        WRITE (6,1000) '***WRIPRO ',
     .  'TPW:',ZTPW,'CLW:',CLW,'Wind:',WINDSP
      ENDIF
1000  FORMAT (A10,A5,F8.3,A5,F8.3,A6,F8.3,A7,F7.2,A8,F8.3)      
C
      IF (DEBUG.GE.2) THEN
        WRITE (6,'(''***WRIPRO   Tb obs: '',9F8.2)') 
     .            (TBOBS(NUMOBS,I),I=1,NCHAN)
        WRITE (6,'(''***WRIPRO   Tb mod: '',9F8.2)')
     .            (TBMOD(I),I=1,NCHAN)
      ENDIF
C      
9999  CONTINUE      
      RETURN
      END      

