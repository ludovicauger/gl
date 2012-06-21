SUBROUTINE LWPRCLAIR &
 & (K_IR1,K_IR2,KIDIA,KFDIA,KLON,K_NCOU,K_NBNEURMAX,K_NBR, &
 & K_NBNEUR,P_WNELN,PYNXN1T, &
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

!     REFERENCE.
!     ----------

!     AUTHORS.
!     --------
!        F. CHEVALLIER          *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-05
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-----------------------------------------------------------------------
       
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_NCOU 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_NBNEURMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_NBR 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IR1 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IR2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_NBNEUR(0:K_NCOU,K_NBR) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_WNELN(0:K_NBNEURMAX,K_NBNEURMAX,K_NCOU,K_NBR) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PYNXN1T(KLON,0:K_NBNEURMAX,0:K_NCOU) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSORTIENO1(KLON,K_NBNEURMAX) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSORTIENO2(KLON,K_NBNEURMAX) 
!-------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

REAL(KIND=JPRB) :: ZSN(2,KLON)
REAL(KIND=JPRB) :: ZYNXN1(2,KLON,0:K_NBNEURMAX,0:K_NCOU)

INTEGER(KIND=JPIM) :: ILN,INN,IATM,I_N
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*         1.     INITIALIZATION.
!                 ---------------

IF (LHOOK) CALL DR_HOOK('LWPRCLAIR',0,ZHOOK_HANDLE)
ZYNXN1=1.0_JPRB

!     ------------------------------------------------------------------

!*         2.

!-- ir1 flux montants
!-- ir2 flux descendants

I_N=1
DO ILN=1,K_NBNEUR(I_N,K_IR1)
  ZSN=0.0_JPRB
  INN = 0
  
  DO IATM = KIDIA,KFDIA
    ZSN(K_IR1,IATM)=ZSN(K_IR1,IATM)+P_WNELN(INN,ILN,I_N,K_IR1) &
     & *PYNXN1T(IATM,INN,I_N-1)  
    ZSN(K_IR2,IATM)=ZSN(K_IR2,IATM)+P_WNELN(INN,ILN,I_N,K_IR2) &
     & *PYNXN1T(IATM,INN,I_N-1)  
  ENDDO
  
  DO INN=1,K_NBNEUR(I_N-1,K_IR1)-2,3
    DO IATM = KIDIA,KFDIA
      ZSN(K_IR1,IATM)=ZSN(K_IR1,IATM)&
       & +P_WNELN(INN,ILN,I_N,K_IR1)*PYNXN1T(IATM,INN,I_N-1)&
       & +P_WNELN(INN+1,ILN,I_N,K_IR1)*PYNXN1T(IATM,INN+1,I_N-1)&
       & +P_WNELN(INN+2,ILN,I_N,K_IR1)*PYNXN1T(IATM,INN+2,I_N-1)  
      ZSN(K_IR2,IATM)=ZSN(K_IR2,IATM)&
       & +P_WNELN(INN,ILN,I_N,K_IR2)*PYNXN1T(IATM,INN,I_N-1)&
       & +P_WNELN(INN+1,ILN,I_N,K_IR2)*PYNXN1T(IATM,INN+1,I_N-1)&
       & +P_WNELN(INN+2,ILN,I_N,K_IR2)*PYNXN1T(IATM,INN+2,I_N-1)  
    ENDDO
  ENDDO
  
  DO IATM = KIDIA,KFDIA
    ZYNXN1(K_IR1,IATM,ILN,I_N)=TANH(ZSN(K_IR1,IATM))
    ZYNXN1(K_IR2,IATM,ILN,I_N)=TANH(ZSN(K_IR2,IATM))
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         3.

I_N=2
DO ILN=1,K_NBNEUR(I_N,K_IR1)
  ZSN=0.0_JPRB
  DO INN=0,K_NBNEUR(I_N-1,K_IR1)-2,3
    DO IATM = KIDIA,KFDIA
      ZSN(K_IR1,IATM)=ZSN(K_IR1,IATM)&
       & +P_WNELN(INN,ILN,I_N,K_IR1)*ZYNXN1(K_IR1,IATM,INN,I_N-1)&
       & +P_WNELN(INN+1,ILN,I_N,K_IR1)*ZYNXN1(K_IR1,IATM,INN+1,I_N-1)&
       & +P_WNELN(INN+2,ILN,I_N,K_IR1)*ZYNXN1(K_IR1,IATM,INN+2,I_N-1)  
      ZSN(K_IR2,IATM)=ZSN(K_IR2,IATM)&
       & +P_WNELN(INN,ILN,I_N,K_IR2)*ZYNXN1(K_IR2,IATM,INN,I_N-1)&
       & +P_WNELN(INN+1,ILN,I_N,K_IR2)*ZYNXN1(K_IR2,IATM,INN+1,I_N-1)&
       & +P_WNELN(INN+2,ILN,I_N,K_IR2)*ZYNXN1(K_IR2,IATM,INN+2,I_N-1)  
    ENDDO
  ENDDO
  
  DO IATM = KIDIA,KFDIA
    PSORTIENO1(IATM,ILN)=(ZSN(K_IR1,IATM))
    PSORTIENO2(IATM,ILN)=(ZSN(K_IR2,IATM))
  ENDDO
ENDDO

!     --------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LWPRCLAIR',1,ZHOOK_HANDLE)
END SUBROUTINE LWPRCLAIR
