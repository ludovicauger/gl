SUBROUTINE LWPRNUAGE &
 & (KLON,K_IR,K_NBATM,K_NBNEUR,K_NCOU,K_NBNEURMAX,K_NBR, &
 & P_WNELN,PYNXN1,PSORTIENO )  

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
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IR 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_NBATM 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_NBNEUR(0:K_NCOU,K_NBR) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_WNELN(0:K_NBNEURMAX,K_NBNEURMAX,K_NCOU,K_NBR) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PYNXN1(KLON,0:K_NBNEURMAX,0:K_NCOU) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSORTIENO(KLON,K_NBNEURMAX) 
!-------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

REAL(KIND=JPRB) :: ZSN(KLON)

INTEGER(KIND=JPIM) :: ILN,INN,IATM,I_N,I_NMOD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*         1.

IF (LHOOK) CALL DR_HOOK('LWPRNUAGE',0,ZHOOK_HANDLE)
I_N=1
DO ILN=1,K_NBNEUR(I_N,K_IR)
  ZSN=0.0_JPRB
  DO INN=0,K_NBNEUR(I_N-1,K_IR)-1,2
    DO IATM = 1,K_NBATM
      ZSN(IATM)=ZSN(IATM)&
       & +P_WNELN(INN,ILN,I_N,K_IR)*PYNXN1(IATM,INN,I_N-1)&
       & +P_WNELN(INN+1,ILN,I_N,K_IR)*PYNXN1(IATM,INN+1,I_N-1)  
    ENDDO
  ENDDO
  
  I_NMOD = MOD(K_NBNEUR(I_N-1,K_IR)+1,2)
  IF (I_NMOD /= 0) THEN
    INN = K_NBNEUR(I_N-1,K_IR)
    DO IATM = 1,K_NBATM
      ZSN(IATM)=ZSN(IATM) &
       & +P_WNELN(INN,ILN,I_N,K_IR)*PYNXN1(IATM,INN,I_N-1)  
    ENDDO
  ENDIF
  
  DO IATM = 1,K_NBATM
    PYNXN1(IATM,ILN,I_N)=TANH(ZSN(IATM))
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         2.

I_N=2
DO ILN=1,K_NBNEUR(I_N,K_IR)
  ZSN=0.0_JPRB
  DO INN=0,K_NBNEUR(I_N-1,K_IR)-1,2
    DO IATM = 1,K_NBATM
      ZSN(IATM)=ZSN(IATM)&
       & +P_WNELN(INN,ILN,I_N,K_IR)*PYNXN1(IATM,INN,I_N-1)&
       & +P_WNELN(INN+1,ILN,I_N,K_IR)*PYNXN1(IATM,INN+1,I_N-1)  
    ENDDO
  ENDDO
  
  I_NMOD = MOD(K_NBNEUR(I_N-1,K_IR)+1,2)
  IF (I_NMOD /= 0) THEN
    INN = K_NBNEUR(I_N-1,K_IR)
    DO IATM = 1,K_NBATM
      ZSN(IATM)=ZSN(IATM)+P_WNELN(INN,ILN,I_N,K_IR)*PYNXN1(IATM,INN,I_N-1)
    ENDDO
  ENDIF
  
  IF (K_NBNEUR(0,1) == 98) THEN

! 31-level model

    DO IATM = 1,K_NBATM
      PSORTIENO(IATM,ILN) = TANH(ZSN(IATM))
    ENDDO
  ELSE
    DO IATM = 1,K_NBATM
      PSORTIENO(IATM,ILN) = (ZSN(IATM))
    ENDDO
  ENDIF
ENDDO

!     --------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LWPRNUAGE',1,ZHOOK_HANDLE)
END SUBROUTINE LWPRNUAGE
