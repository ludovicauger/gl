SUBROUTINE EVJCDFI(KULOUT)
#ifdef DOC
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *EVJCDFI

!        Explicit arguments :
!        --------------------
!        KULOUT:  logical unit used for output

!     ----------

!     Reference.
!     ----------
!     Author.
!     -------
!        P. Gauthier   *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 98-10-21
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        B.Chapnik:    22-sep-2008 adaptation for lelam case
!     ------------------------------------------------------------------
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM  , ONLY  :  NFD2D, NFLEVL,NSPEC2, NS3D, NSMAX, NUMP ,&
 & NFLEVG, NVARMAX  
USE YOMCT0   , ONLY : LELAM
USE YOMLAP   , ONLY : NASM0, MYMS
USE YOMMP    , ONLY : MYSETV   ,NBSETSP
USE YOMVAR   , ONLY : ALPHAG

USE YOMJCDFI  , ONLY: RACCSPA3, RACCSPA2, RACCSPA1 &
 & , RSTOSPA3, RSTOSPA2, RSTOSPA1 &
 & , QNORM3, QNORM2, QNORM1, RSUMJCDFI , RSUMJCDFI1D 
USE YEMLAP   ,ONLY  :NESM0
USE YEMDIM   ,ONLY  :NISMAX

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
!     Local variables
REAL(KIND=JPRB) :: ZJCDFI3(NFLEVL,NS3D,NUMP), ZJCDFI2(NFD2D,NUMP)
REAL(KIND=JPRB) :: ZJCDFI3G(NFLEVG,NS3D,0:NVARMAX), ZJCDFI2G(NFD2D,0:NVARMAX), ZJCDFI1G(NFLEVL,2)
INTEGER(KIND=JPIM) :: J, JF, JK, JMLOC, IM, JN, INM, JIR, JM, JSTOP
REAL(KIND=JPRB) :: ZFM, ZTOTALJCDFI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gathercost2.intfb.h"
#include "multqnorm.intfb.h"
!        ------------------------------------------------------------------

!     1. Computing the departure from the filtered state at time NSTDFI
!     .  and store the result in YOMSP

IF (LHOOK) CALL DR_HOOK('EVJCDFI',0,ZHOOK_HANDLE)
WRITE(KULOUT, 9000)NSPEC2,ALPHAG
9000 FORMAT(//,4X,'EVJCDFI2- Evaluation of the Jc cost function when'&
 & ,' the digital filter is used',4x,' NSPEC2 = ',I8 &
 & ,3X,'ALPHAG = ',G12.6)  

IF (LELAM) THEN
  DO JK=1,NFLEVL
    RSTOSPA1(JK,1) = ALPHAG*(RSTOSPA1(JK,1) - RACCSPA1(JK,1))
    RSTOSPA1(JK,2) = ALPHAG*( RSTOSPA1(JK,2) - RACCSPA1(JK,2))
  ENDDO
ENDIF

CALL GSTATS(1812,0)
IF (MYSETV  ==  NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      RSTOSPA2(J,JF)= ALPHAG*(RSTOSPA2(J,JF) - RACCSPA2(J,JF))
    ENDDO
  ENDDO
ENDIF

DO JF=1,NS3D
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      RSTOSPA3(JK,J,JF) = ALPHAG*(RSTOSPA3(JK,J,JF)- RACCSPA3(JK,J,JF))
    ENDDO
  ENDDO
ENDDO

!     2. Computing Jc (energy norm)

!     3D/2D contributions

DO JMLOC = 1, NUMP
  ZJCDFI3 (:,:,JMLOC) = 0.0_JPRB
  ZJCDFI2 (:,JMLOC)   = 0.0_JPRB
  IM = MYMS(JMLOC)
  ZFM = 1.0_JPRB + REAL(MIN(1,IM),JPRB)
  IF (LELAM) THEN
   JSTOP=(NISMAX(IM))
   DO JN =0,JSTOP
   DO JIR=1,4 !!!magic loop for aladin 4coefs/merid wave numb
   INM=NESM0(IM)+4*JN+JIR-1
   DO JF = 1, NS3D
         DO JK = 1, NFLEVL
           ZJCDFI3(JK,JF,JMLOC) = ZJCDFI3(JK,JF,JMLOC)&
            & + ZFM*QNORM3(JK,JN,JF)*RSTOSPA3(JK,INM,JF)**2
         ENDDO
       ENDDO
       IF (MYSETV  ==  NBSETSP) THEN
         DO JF = 1, NFD2D
           ZJCDFI2(JF,JMLOC) = ZJCDFI2(JF,JMLOC)&
            & + ZFM*QNORM2(JN,JF)*RSTOSPA2(INM,JF)**2
         ENDDO
       ENDIF
      ENDDO
     ENDDO
   write(kulout,*) 'max INM= ', INM,' NSPEC2= ',NSPEC2
  ELSE
  DO JN = IM, NSMAX
    DO JIR = 0, MIN(1,IM)
      INM = NASM0(IM) + (JN-IM)*2 + JIR
      DO JF = 1, NS3D
        DO JK = 1, NFLEVL
          ZJCDFI3(JK,JF,JMLOC) = ZJCDFI3(JK,JF,JMLOC)&
           & + ZFM*QNORM3(JK,JN,JF)*RSTOSPA3(JK,INM,JF)**2  
        ENDDO
      ENDDO
      IF (MYSETV  ==  NBSETSP) THEN
        DO JF = 1, NFD2D
          ZJCDFI2(JF,JMLOC) = ZJCDFI2(JF,JMLOC)&
           & + ZFM*QNORM2(JN,JF)*RSTOSPA2(INM,JF)**2  
        ENDDO
      ENDIF
    ENDDO
  ENDDO
 ENDIF
ENDDO

IF (LELAM) THEN
!! contributions of 1D mean wind field components
ZJCDFI1G(:,:)=0.0_JPRB
DO JK=1, NFLEVL
ZJCDFI1G(JK,1)=QNORM1(JK,1)*RSTOSPA1(JK,1)**2
ZJCDFI1G(JK,2)=QNORM1(JK,2)*RSTOSPA1(JK,2)**2
ENDDO
ENDIF
CALL GSTATS(1812,1)

!     Gather contributions to the Jc-DFI

CALL GATHERCOST2(ZJCDFI3,ZJCDFI2,ZJCDFI3G,ZJCDFI2G)

RSUMJCDFI(:)=0.0_JPRB
DO JF = 1, NS3D
  DO JK = 1, NFLEVG
    RSUMJCDFI(:)=RSUMJCDFI(:)+ZJCDFI3G(JK,JF,:)
  ENDDO
ENDDO
DO JF = 1, NFD2D
  RSUMJCDFI(:)=RSUMJCDFI(:)+ZJCDFI2G(JF,:)
ENDDO
! to account for 1/2 Jc
DO JM = 0, NVARMAX
  RSUMJCDFI(JM)=0.5_JPRB*RSUMJCDFI(JM)/ALPHAG
ENDDO

ZTOTALJCDFI = SUM(RSUMJCDFI(:))

IF (LELAM) THEN
! add 1D contribution for mean wind components
 DO JK=1,NFLEVL
 RSUMJCDFI1D=RSUMJCDFI1D +ZJCDFI1G(JK,1)
 RSUMJCDFI1D=RSUMJCDFI1D +ZJCDFI1G(JK,2)
 ENDDO
ENDIF
RSUMJCDFI1D=RSUMJCDFI1D/ALPHAG

ZTOTALJCDFI = SUM(RSUMJCDFI(:))+RSUMJCDFI1D




WRITE(KULOUT,*) '        Global value of the '&
 & ,'Jc-DFI/ALPHAG cost function = ',ZTOTALJCDFI/ALPHAG  

!!WRITE(KULOUT,*)'Jc-DFI Global:', (RSUMJCDFI(J),J=0,NVARMAX)

CALL MULTQNORM(RSTOSPA3,RSTOSPA2,RSTOSPA1)

! To account for correct gradient of 1/2Jc
IF (LELAM) THEN
  DO JK=1,NFLEVL
    RSTOSPA1(JK,1) = 0.5_JPRB*RSTOSPA1(JK,1)
    RSTOSPA1(JK,2) = 0.5_JPRB*RSTOSPA1(JK,2)
  ENDDO
ENDIF

IF (MYSETV  ==  NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      RSTOSPA2(J,JF)= 0.5_JPRB*RSTOSPA2(J,JF)
    ENDDO
  ENDDO
ENDIF

DO JF=1,NS3D
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      RSTOSPA3(JK,J,JF) = 0.5_JPRB*RSTOSPA3(JK,J,JF)
    ENDDO
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('EVJCDFI',1,ZHOOK_HANDLE)
END SUBROUTINE EVJCDFI
