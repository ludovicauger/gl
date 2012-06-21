SUBROUTINE FMULTAD(KFLEV,KSMAX,KSPEC2,KM,P_ZFPLUS,P_ZFMINUS,P_SPECIN,P_SPECOUT)

!     PURPOSE.
!     --------
!     Multiply spectral data by Coriolis matrix

!     Author : M.Cullen ECMWF May 99
!     Modification :
!              O.Spaniel    : 03-04-15 cleaning-ordering of declaration
!     ------ 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEC2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZFPLUS(0:KSMAX+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZFMINUS(0:KSMAX+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_SPECIN(KFLEV,KSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_SPECOUT(KFLEV,KSPEC2) 
INTEGER(KIND=JPIM) :: JLEV,JSP,IRSP,IMSP,JN,JLEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FMULTAD',0,ZHOOK_HANDLE)
P_SPECOUT(:,:)=0.
JLEN=KSMAX-KM+1

DO JLEV=1,KFLEV

! Multiply spectral data by F

  DO JSP=2,JLEN
    IRSP=JSP
    IMSP=IRSP+JLEN
    JN=KM+JSP-1
    P_SPECOUT(JLEV,IRSP)=P_SPECOUT(JLEV,IRSP)&
     & + P_ZFPLUS(JN-1)*P_SPECIN(JLEV,IRSP-1)  
    P_SPECOUT(JLEV,IMSP)=P_SPECOUT(JLEV,IMSP)&
     & + P_ZFPLUS(JN-1)*P_SPECIN(JLEV,IMSP-1)  
  ENDDO
  DO JSP=1,JLEN-1
    IRSP=JSP
    IMSP=IRSP+JLEN
    JN=KM+JSP-1
    P_SPECOUT(JLEV,IRSP)=P_SPECOUT(JLEV,IRSP)&
     & + P_ZFMINUS(JN+1)*P_SPECIN(JLEV,IRSP+1)  
    P_SPECOUT(JLEV,IMSP)=P_SPECOUT(JLEV,IMSP)&
     & + P_ZFMINUS(JN+1)*P_SPECIN(JLEV,IMSP+1)  
  ENDDO

ENDDO

!     ------------------------------------------------------------------
 
IF (LHOOK) CALL DR_HOOK('FMULTAD',1,ZHOOK_HANDLE)
END SUBROUTINE FMULTAD
