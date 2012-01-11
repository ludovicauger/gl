SUBROUTINE EVJCDFI(KULOUT,LDPRT)

!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *EVJCDFI

!        Explicit arguments :
!        --------------------
!        KULOUT:  logical unit used for output
!        LDPRT :  additional prints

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
!        Y.Tremolet    21-Nov-2008 Jc-DFI diagnostics
!        N.Gustafsson  07-Mar-2011 Bug-fixing for the lelam case
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM  , ONLY  : NFD2D, NFLEVL,NSPEC2, NS3D, NSMAX, NUMP ,&
 & NFLEVG, NVARMAX  , NFLSUR
USE YOMCT0   , ONLY : LELAM
USE YOMLAP   , ONLY : NASM0, MYMS
USE YOMMP    , ONLY : MYSETV,NBSETSP,MYLEVS
USE YOMVAR   , ONLY : ALPHAG
USE YOMDYN   , ONLY : SIDELP,SITR,SIRPRG,SIRPRN
USE YOMCST   , ONLY : RCPD, RLVTT
USE YOMLCZ   , ONLY : COEQTERM
USE YOMJCDFI , ONLY : RACCSPA3, RACCSPA2, RACCSPA1, NSUBDFI, DFICHECK, &
                    & QNORM3, QNORM2, QNORM1, RSUMJCDFI, LDIVONLY,RSUMJCDFI1D
USE YOMLUN   , ONLY : NULERR
USE YEMLAP   , ONLY : NCPL4M, NESM0, NPNE, RLEPINN
USE YEMDIM   , ONLY : NISMAX



IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
LOGICAL, INTENT(IN) :: LDPRT
!     Local variables
REAL(KIND=JPRB) :: ZJCDFI3(NFLEVL,NS3D,NUMP), ZJCDFI2(NFD2D,NUMP)
REAL(KIND=JPRB) :: ZJCDFI3G(NFLEVG,NS3D,0:NVARMAX), ZJCDFI2G(NFD2D,0:NVARMAX), ZJCDFI1G(NFLEVL,2)
REAL(KIND=JPRB) :: ZJC3(NFLEVG,NS3D), ZJC2(NFD2D)
REAL(KIND=JPRB) :: ZSPA3(NFLSUR,NSPEC2,NS3D),ZSPA2(NSPEC2,NFD2D),ZSPA1(NFLEVL,2)
INTEGER(KIND=JPIM) :: JF, JK, JMLOC, IM, JN, INM, JIR, JM, JSTOP, JSUB, ILEV
REAL(KIND=JPRB) :: ZFM, ZTOTALJCDFI
REAL(KIND=JPRB) :: ZINVLAP,ZQNORM3VOR,ZQNORM3DIV,ZQNORM3TEM,ZQNORM3HUM
REAL(KIND=JPRB) :: ZQNORM2,ZQNORM1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gathercost2.intfb.h"

!        ------------------------------------------------------------------

!     1. Computing the departure from the filtered state at time NSTDFI
!     .  and store the result in YOMSP

IF (LHOOK) CALL DR_HOOK('EVJCDFI',0,ZHOOK_HANDLE)
WRITE(KULOUT, 9000)NSPEC2,ALPHAG
9000 FORMAT(//,4X,'EVJCDFI2- Evaluation of the Jc cost function when'&
 & ,' the digital filter is used',4x,' NSPEC2 = ',I8 &
 & ,3X,'ALPHAG = ',G12.6)  

RSUMJCDFI(:)=0.0_JPRB
RSUMJCDFI1D=0.0_JPRB

DO JSUB=1,NSUBDFI
  WRITE(KULOUT,*)'EVJCDFI: DFI check, sum of coefs=',DFICHECK(JSUB)
  IF (ABS(DFICHECK(JSUB))>100.0_JPRB*EPSILON(DFICHECK)) THEN
    CALL ABOR1('EVJCDFI: Error in DFI accumulation')
  ENDIF

  CALL GSTATS(1812,0)

  ZSPA3(:,:,:)=0.0_JPRB
  ZSPA2(:,:)  =0.0_JPRB
  ZSPA1(:,:)  =0.0_JPRB

  ZFM = 0.5_JPRB*ALPHAG
  IF (.NOT.LELAM) THEN
    DO JMLOC = 1, NUMP
      IM = MYMS(JMLOC)
      DO JN = IM, NSMAX
        DO JIR = 0, MIN(1,IM)
          INM = NASM0(IM) + (JN-IM)*2 + JIR
          DO JF = 1, NS3D
            DO JK = 1, NFLEVL
              ZSPA3(JK,INM,JF) = ZFM*QNORM3(JK,JN,JF)*RACCSPA3(JK,INM,JF,JSUB)
            ENDDO
          ENDDO
          IF (MYSETV==NBSETSP) THEN
            DO JF = 1, NFD2D
              ZSPA2(INM,JF) = ZFM*QNORM2(JN,JF)*RACCSPA2(INM,JF,JSUB)
            ENDDO
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ELSE
  ! lelam case, local calculation of total energy norm coefficients
    DO JMLOC = 1, NUMP
      IM = MYMS(JMLOC)
      DO JN = 0,NCPL4M(IM)-1
        INM=NESM0(IM)+JN
        ZINVLAP= RLEPINN(NPNE(JN/4)+IM)
        ZQNORM3VOR = -ZFM*ZINVLAP/2.0_JPRB
        ZQNORM3DIV = -ZFM*ZINVLAP/2.0_JPRB
        ZQNORM3TEM = ZFM*RCPD/(SITR*2.0_JPRB)
        ZQNORM3HUM = ZFM*COEQTERM*((RLVTT**2)/(RCPD*SITR))/2.0_JPRB
        DO JK = 1, NFLEVL
          ILEV = MYLEVS(JK)
          ZSPA3(JK,INM,1) = ZQNORM3VOR*SIDELP(ILEV)*RACCSPA3(JK,INM,1,JSUB)
          ZSPA3(JK,INM,2) = ZQNORM3DIV*SIDELP(ILEV)*RACCSPA3(JK,INM,2,JSUB)
          ZSPA3(JK,INM,3) = ZQNORM3TEM*SIDELP(ILEV)*RACCSPA3(JK,INM,3,JSUB)
          ZSPA3(JK,INM,4) = ZQNORM3HUM*SIDELP(ILEV)*RACCSPA3(JK,INM,4,JSUB)
        ENDDO
        IF (MYSETV==NBSETSP) THEN
          ZQNORM2 = ZFM*SIRPRG/SIRPRN/2.0_JPRB
          DO JF = 1, NFD2D
            ZSPA2(INM,JF) = ZQNORM2*RACCSPA2(INM,JF,JSUB)
          ENDDO
        ENDIF
      ENDDO
    ENDDO
    ZQNORM1=ZFM/2.0_JPRB
    DO JK=1,NFLEVL
      ILEV = MYLEVS(JK)
      ZSPA1(JK,1) = ZQNORM1*SIDELP(ILEV)*RACCSPA1(JK,1)
      ZSPA1(JK,2) = ZQNORM1*SIDELP(ILEV)*RACCSPA1(JK,2)
    ENDDO
  ENDIF

!     2. Computing Jc (energy norm)

  ZJCDFI3 = 0.0_JPRB
  ZJCDFI2 = 0.0_JPRB

!     3D/2D contributions
  IF (LELAM) THEN
    DO JMLOC = 1, NUMP
      IM = MYMS(JMLOC)
      ZFM = 1.0_JPRB + REAL(MIN(1,IM),JPRB)
      DO JN = 0,NCPL4M(IM)-1
        INM=NESM0(IM)+JN
        DO JF = 1, NS3D
          DO JK = 1, NFLEVL
            ZJCDFI3(JK,JF,JMLOC) = ZJCDFI3(JK,JF,JMLOC)&
             & + ZFM*RACCSPA3(JK,INM,JF,JSUB)*ZSPA3(JK,INM,JF)
          ENDDO
        ENDDO
        IF (MYSETV==NBSETSP) THEN
          DO JF = 1, NFD2D
           ZJCDFI2(JF,JMLOC) = ZJCDFI2(JF,JMLOC)&
            & + ZFM*RACCSPA2(INM,JF,JSUB)*ZSPA2(INM,JF)
          ENDDO
        ENDIF
      ENDDO
    ENDDO
    IF (LDIVONLY) THEN
      RACCSPA1(:,:)       =  0.0_JPRB
      RACCSPA2(:,:,JSUB)  =  0.0_JPRB
      RACCSPA3(:,:,:,JSUB)=  0.0_JPRB
      RACCSPA3(:,:,2,JSUB)=  ZSPA3(:,:,2)
    ELSE
      RACCSPA3(:,:,:,JSUB)=ZSPA3(:,:,:)
      IF (MYSETV==NBSETSP) RACCSPA2(:,:,JSUB) = ZSPA2(:,:)
      RACCSPA1(:,:) = ZSPA1(:,:)
    ENDIF
  ELSE
    DO JMLOC = 1, NUMP
      IM = MYMS(JMLOC)
      ZFM = 1.0_JPRB + REAL(MIN(1,IM),JPRB)
      DO JN = IM, NSMAX
        DO JIR = 0, MIN(1,IM)
          INM = NASM0(IM) + (JN-IM)*2 + JIR
          DO JF = 1, NS3D
            DO JK = 1, NFLEVL
              ZJCDFI3(JK,JF,JMLOC) = ZJCDFI3(JK,JF,JMLOC)&
               & + ZFM*RACCSPA3(JK,INM,JF,JSUB)*ZSPA3(JK,INM,JF)
            ENDDO
          ENDDO
          IF (MYSETV==NBSETSP) THEN
            DO JF = 1, NFD2D
              ZJCDFI2(JF,JMLOC) = ZJCDFI2(JF,JMLOC)&
               & + ZFM*RACCSPA2(INM,JF,JSUB)*ZSPA2(INM,JF)
            ENDDO
          ENDIF
        ENDDO
      ENDDO
    ENDDO

    IF (LDIVONLY) THEN
      IF (MYSETV==NBSETSP) RACCSPA2(:,:,JSUB)  =0.0_JPRB
      RACCSPA3(:,:,:,JSUB)=0.0_JPRB
      RACCSPA3(:,:,2,JSUB)=ZSPA3(:,:,2)
    ELSE
      RACCSPA3(:,:,:,JSUB)=ZSPA3(:,:,:)
      IF (MYSETV==NBSETSP) RACCSPA2(:,:,JSUB)=ZSPA2(:,:)
    ENDIF

  ENDIF

!! contributions of 1D mean wind field components
IF (LELAM) THEN
  ZJCDFI1G(:,:)=0.0_JPRB
  DO JK=1, NFLEVL
    ZJCDFI1G(JK,1)=RACCSPA1(JK,1)*ZSPA1(JK,1)
    ZJCDFI1G(JK,2)=RACCSPA1(JK,2)*ZSPA1(JK,2)
  ENDDO
ENDIF

  CALL GSTATS(1812,1)

!     Gather contributions to the Jc-DFI

  ZJCDFI3G = 0.0_JPRB
  ZJCDFI2G = 0.0_JPRB
  CALL GATHERCOST2(ZJCDFI3,ZJCDFI2,ZJCDFI3G,ZJCDFI2G)
  
  CALL GSTATS(1812,0)

  IF (LDIVONLY) THEN
    DO JK = 1, NFLEVG
      RSUMJCDFI(:)=RSUMJCDFI(:)+ZJCDFI3G(JK,2,:)
    ENDDO
    ELSE
    DO JF = 1, NS3D
      DO JK = 1, NFLEVG
        RSUMJCDFI(:)=RSUMJCDFI(:)+ZJCDFI3G(JK,JF,:)
      ENDDO
    ENDDO
    DO JF = 1, NFD2D
      RSUMJCDFI(:)=RSUMJCDFI(:)+ZJCDFI2G(JF,:)
    ENDDO
  ENDIF

  IF (LELAM) THEN
! add 1D contribution for mean wind components
    IF (.NOT.LDIVONLY) THEN
      DO JK=1,NFLEVL
        RSUMJCDFI1D=RSUMJCDFI1D +ZJCDFI1G(JK,1)
        RSUMJCDFI1D=RSUMJCDFI1D +ZJCDFI1G(JK,2)
      ENDDO
    ENDIF
  ENDIF

  IF (LDPRT) THEN
    ZJC3(:,:)=0.0_JPRB
    DO JM=0,NVARMAX
      DO JF=1,NS3D
        DO JK=1,NFLEVG
          ZJC3(JK,JF)=ZJC3(JK,JF)+ZJCDFI3G(JK,JF,JM)
        ENDDO
      ENDDO
    ENDDO
    ZJC2(:)=0.0_JPRB
    DO JM=0,NVARMAX
      DO JF=1,NFD2D
        ZJC2(JF)=ZJC2(JF)+ZJCDFI2G(JF,JM)
      ENDDO
    ENDDO
  
    IF (NSUBDFI>1) THEN
      WRITE(kulout,*)'Jc-DFI Diagnostic Table ',JSUB
    ELSE
      WRITE(kulout,*)'Jc-DFI Diagnostic Table'
    ENDIF
    DO JK=1,NFLEVG
      WRITE(kulout,999)JK,ZJC3(JK,:)
    ENDDO
    WRITE(kulout,888)ZJC2(:)
    WRITE(kulout,*)'Jc-DFI Diagnostic Table End'
    999 FORMAT(I4,9(2X,ES10.3))
    888 FORMAT('Surf',9(2X,ES10.3))
  ENDIF
  CALL GSTATS(1812,1)
ENDDO

ZTOTALJCDFI = SUM(RSUMJCDFI(:))+RSUMJCDFI1D

WRITE(KULOUT,*) '        Global value of the '&
 & ,'Jc-DFI/ALPHAG cost function = ',ZTOTALJCDFI/ALPHAG  

IF (LHOOK) CALL DR_HOOK('EVJCDFI',1,ZHOOK_HANDLE)
END SUBROUTINE EVJCDFI
