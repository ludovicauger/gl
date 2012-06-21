C.....................................................................
C
      SUBROUTINE COPYX ( OPT, X )
C
C Copy and perform variable change
C of profile <-> X depending on the option
C
C OPT=2 copy the background profile into X 
C OPT=1 copy the profile into X 
C OPT=-1 copy X into the profile 
C
C Author: L.Phalippou ECMWF
C Revised: 13/03/96
C Revised: 28/08/98 E.Gerard
C...................................................................
C
      IMPLICIT NONE
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "dimens.h"
#include "level.h"
#include "obs.h"
#include "rtpara.h"
#include "scale.h"
#include "profil.h"
C
C Input
      INTEGER OPT
C      
C Input/ouput      
      REAL X(JPNX)            
C      
C Local
      INTEGER IAUX, I
C      
C...................................................................
C
      IF ( OPT .EQ. -1 ) THEN
C      
C       write X in RT variables
C       Humidity (X=LN(Q))
        DO I=1,JPNXQ
          IAUX=I-1+JPTOPQ
          Q(IAUX)=EXP( X(I)*SCAX(I)-XOFF(I) )
        ENDDO
C       Scalar
        WINDSP=  X(JPNXQ+1)*SCAX(JPNXQ+1) - XOFF(JPNXQ+1)
        CLW=     X(JPNXQ+2)*SCAX(JPNXQ+2) - XOFF(JPNXQ+2) 
C        
      ELSE IF ( OPT .EQ. 1 ) THEN
C
C       Write current RT variables in X
C       Humidity
        DO I=1,JPNXQ
          IAUX=I-1+JPTOPQ
          X(I)=( LOG(Q(IAUX)) + XOFF(I) )/SCAX(I)
        ENDDO
C       Scalar
        X(JPNXQ+1)=(WINDSP+XOFF(JPNXQ+1))/SCAX(JPNXQ+1)
        X(JPNXQ+2)=(CLW+XOFF(JPNXQ+2))/SCAX(JPNXQ+2)
C
      ELSE IF ( OPT .EQ. 2 ) THEN
C
C       Write background RT variables in X
C       Humidity
        DO I=1,JPNXQ
          IAUX=I-1+JPTOPQ
          X(I)=( LOG(QB(IAUX)) + XOFF(I) )/SCAX(I)
        ENDDO
C       Scalar
        X(JPNXQ+1)=(WINDSPB+XOFF(JPNXQ+1))/SCAX(JPNXQ+1)
        X(JPNXQ+2)=( CLWB+XOFF(JPNXQ+2) )/SCAX(JPNXQ+2)
C
      ELSE
        WRITE (6,*) 'INVALID OPTION IN COPYX, OPT= ', OPT
        WRITE (6,*) 'PROGRAM STOP ...'
        STOP
      ENDIF
C
      RETURN 
      END            
