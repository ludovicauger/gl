SUBROUTINE LWPRNUAGE &
      &(KLON,IR,NBATM,NBNEUR,NCOU,NBNEURMAX,NBR, &
      & WNELN,PYNXN1,PSORTIENO )

!**** *LWPRNUAGE*   - COMPUTATION FOR LW RADIATION
!                         (CLOUDY ATMOSPHERE)

!     PURPOSE.
!     --------  

!**   INTERFACE.
!     ----------

!        *LWPRNUAGE* IS CALLED FROM LWINTERF

!        EXPLICIT ARGUMENTS :
!        --------------------

!     INPUT PARAMETERS (REAL):

! PYNXN1 : (KLON,0:NBNEURMAX,0:NCOU)

!     OUTPUT PARAMETERS (REAL):

! PSORTIENO : (KLON,NBNEURMAX)


!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!        

!     REFERENCE.
!     ----------
!

!     AUTHORS.
!     --------
!        F. CHEVALLIER          *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-05
!-----------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KLON
INTEGER_M :: IR
INTEGER_M :: NCOU,NBNEURMAX,NBR,NBATM
INTEGER_M :: NBNEUR(0:NCOU,NBR) 

!-------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

REAL_B :: WNELN(0:NBNEURMAX,NBNEURMAX,NCOU,NBR)
REAL_B :: PYNXN1(KLON,0:NBNEURMAX,0:NCOU)
REAL_B :: PSORTIENO(KLON,NBNEURMAX)
REAL_B :: ZSN(KLON)

INTEGER_M :: ILN,INN,IATM,N,NMOD


!     ------------------------------------------------------------------

!*         1.

N=1
DO ILN=1,NBNEUR(N,IR)
  ZSN=_ZERO_
  DO INN=0,NBNEUR(N-1,IR)-1,2
    DO IATM = 1,NBATM
      ZSN(IATM)=ZSN(IATM)&
       &+WNELN(INN,ILN,N,IR)*PYNXN1(IATM,INN,N-1)&
       &+WNELN(INN+1,ILN,N,IR)*PYNXN1(IATM,INN+1,N-1)
    ENDDO
  ENDDO
  
  NMOD = MOD(NBNEUR(N-1,IR)+1,2)
  IF (NMOD /= 0) THEN
    INN = NBNEUR(N-1,IR)
    DO IATM = 1,NBATM
      ZSN(IATM)=ZSN(IATM) &
       &       +WNELN(INN,ILN,N,IR)*PYNXN1(IATM,INN,N-1)
    ENDDO
  ENDIF
  
  DO IATM = 1,NBATM
    PYNXN1(IATM,ILN,N)=TANH(ZSN(IATM))
  ENDDO
ENDDO


!     ------------------------------------------------------------------

!*         2.

N=2
DO ILN=1,NBNEUR(N,IR)
  ZSN=_ZERO_
  DO INN=0,NBNEUR(N-1,IR)-1,2
    DO IATM = 1,NBATM
      ZSN(IATM)=ZSN(IATM)&
       &+WNELN(INN,ILN,N,IR)*PYNXN1(IATM,INN,N-1)&
       &+WNELN(INN+1,ILN,N,IR)*PYNXN1(IATM,INN+1,N-1)
    ENDDO
  ENDDO
  
  NMOD = MOD(NBNEUR(N-1,IR)+1,2)
  IF (NMOD /= 0) THEN
    INN = NBNEUR(N-1,IR)
    DO IATM = 1,NBATM
      ZSN(IATM)=ZSN(IATM)+WNELN(INN,ILN,N,IR)*PYNXN1(IATM,INN,N-1)
    ENDDO
  ENDIF
  
  IF (NBNEUR(0,1) == 98) THEN

! 31-level model

    DO IATM = 1,NBATM
      PSORTIENO(IATM,ILN) = TANH(ZSN(IATM))
    ENDDO
  ELSE
    DO IATM = 1,NBATM
      PSORTIENO(IATM,ILN) = (ZSN(IATM))
    ENDDO
  ENDIF
ENDDO

!     --------------------------------------------------------------

RETURN
END SUBROUTINE LWPRNUAGE
