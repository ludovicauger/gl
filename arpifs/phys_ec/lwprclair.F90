SUBROUTINE LWPRCLAIR &
      &(IR1,IR2,KIDIA,KFDIA,KLON,NCOU,NBNEURMAX,NBR, &
      & NBNEUR,WNELN,PYNXN1T, &
      & PSORTIENO1,PSORTIENO2 )

!**** *LWPRCLAIR*   - COMPUTATION FOR LW RADIATION
!                         (CLEAR SKY)

!     PURPOSE.
!     --------  

!**   INTERFACE.
!     ----------

!        *LWPRCLAIR* IS CALLED FROM LWINTERF

!        EXPLICIT ARGUMENTS :
!        --------------------

!     INPUT PARAMETERS (REAL):

! PYNXN1T : (KLON,0:NBNEURMAX,0:NCOU)

!     OUTPUT PARAMETERS (REAL):

! PSORTIENO1 : (KLON,NBNEURMAX)
! PSORTIENO2 : (KLON,NBNEURMAX)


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
INTEGER_M :: KIDIA
INTEGER_M :: KFDIA
INTEGER_M :: IR1
INTEGER_M :: IR2
INTEGER_M :: NCOU,NBNEURMAX,NBR
INTEGER_M :: NBNEUR(0:NCOU,NBR)

!-------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

REAL_B :: WNELN(0:NBNEURMAX,NBNEURMAX,NCOU,NBR)
REAL_B :: PYNXN1T(KLON,0:NBNEURMAX,0:NCOU)
REAL_B :: PSORTIENO1(KLON,NBNEURMAX)
REAL_B :: PSORTIENO2(KLON,NBNEURMAX)

REAL_B :: ZSN(2,KLON)
REAL_B :: ZYNXN1(2,KLON,0:NBNEURMAX,0:NCOU)

INTEGER_M :: ILN,INN,IATM,N


!     ------------------------------------------------------------------

!*         1.     INITIALIZATION.
!                 ---------------

ZYNXN1=_ONE_

!     ------------------------------------------------------------------

!*         2.

!-- ir1 flux montants
!-- ir2 flux descendants


N=1
DO ILN=1,NBNEUR(N,IR1)
  ZSN=_ZERO_
  INN = 0
  
  DO IATM = KIDIA,KFDIA
    ZSN(IR1,IATM)=ZSN(IR1,IATM)+WNELN(INN,ILN,N,IR1) &
     &           *PYNXN1T(IATM,INN,N-1)
    ZSN(IR2,IATM)=ZSN(IR2,IATM)+WNELN(INN,ILN,N,IR2) &
     &           *PYNXN1T(IATM,INN,N-1)
  ENDDO
  
  DO INN=1,NBNEUR(N-1,IR1)-2,3
    DO IATM = KIDIA,KFDIA
      ZSN(IR1,IATM)=ZSN(IR1,IATM)&
       &+WNELN(INN,ILN,N,IR1)*PYNXN1T(IATM,INN,N-1)&
       &+WNELN(INN+1,ILN,N,IR1)*PYNXN1T(IATM,INN+1,N-1)&
       &+WNELN(INN+2,ILN,N,IR1)*PYNXN1T(IATM,INN+2,N-1)
      ZSN(IR2,IATM)=ZSN(IR2,IATM)&
       &+WNELN(INN,ILN,N,IR2)*PYNXN1T(IATM,INN,N-1)&
       &+WNELN(INN+1,ILN,N,IR2)*PYNXN1T(IATM,INN+1,N-1)&
       &+WNELN(INN+2,ILN,N,IR2)*PYNXN1T(IATM,INN+2,N-1)
    ENDDO
  ENDDO
  
  DO IATM = KIDIA,KFDIA
    ZYNXN1(IR1,IATM,ILN,N)=TANH(ZSN(IR1,IATM))
    ZYNXN1(IR2,IATM,ILN,N)=TANH(ZSN(IR2,IATM))
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         3.


N=2
DO ILN=1,NBNEUR(N,IR1)
  ZSN=_ZERO_
  DO INN=0,NBNEUR(N-1,IR1)-2,3
    DO IATM = KIDIA,KFDIA
      ZSN(IR1,IATM)=ZSN(IR1,IATM)&
       &+WNELN(INN,ILN,N,IR1)*ZYNXN1(IR1,IATM,INN,N-1)&
       &+WNELN(INN+1,ILN,N,IR1)*ZYNXN1(IR1,IATM,INN+1,N-1)&
       &+WNELN(INN+2,ILN,N,IR1)*ZYNXN1(IR1,IATM,INN+2,N-1)
      ZSN(IR2,IATM)=ZSN(IR2,IATM)&
       &+WNELN(INN,ILN,N,IR2)*ZYNXN1(IR2,IATM,INN,N-1)&
       &+WNELN(INN+1,ILN,N,IR2)*ZYNXN1(IR2,IATM,INN+1,N-1)&
       &+WNELN(INN+2,ILN,N,IR2)*ZYNXN1(IR2,IATM,INN+2,N-1)
    ENDDO
  ENDDO
  
  DO IATM = KIDIA,KFDIA
    PSORTIENO1(IATM,ILN)=(ZSN(IR1,IATM))
    PSORTIENO2(IATM,ILN)=(ZSN(IR2,IATM))
  ENDDO
ENDDO

!     --------------------------------------------------------------

RETURN
END SUBROUTINE LWPRCLAIR
