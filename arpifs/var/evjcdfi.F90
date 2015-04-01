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

!     Modifications:
!     --------------
!       21-Oct-1998   Original    :
!       01-Oct-2003   M.Hamrud    :   CY28 Cleaning
!       10-Jan-2004   M.Hamrud    :   CY28R1 Cleaning
!       22-sep-2008   B.Chapnik   :   adaptation for lelam case
!       21-Nov-2008   Y.Tremolet  :   Jc-DFI diagnostics
!       07-Mar-2011   N.Gustafsson:   Bug-fixing for the lelam case
!     End Modifications
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LELAM
USE YOMLAP   , ONLY : YRLAP
USE YOMMP0   , ONLY : MYSETV
USE YOMMP    , ONLY : YRMP
USE YOMVAR   , ONLY : ALPHAG
USE YOMDYN   , ONLY : YRDYN
USE YOMCST   , ONLY : RCPD, RLVTT
USE YOMLCZ   , ONLY : COEQTERM
USE YOMJCDFI , ONLY : RACCSPA3, RACCSPA2, RACCSPA1, NSUBDFI, DFICHECK, &
 & QNORM3, QNORM2, RSUMJCDFI, RSUMJCDFI1D
USE YEMLAP   , ONLY : YRLEP



IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
LOGICAL, INTENT(IN) :: LDPRT
!     Local variables
REAL(KIND=JPRB) :: ZJCDFI3(YRDIMV%NFLEVL,YRDIMF%NS3D,YRDIM%NUMP), ZJCDFI2(YRDIMF%NFD2D,YRDIM%NUMP)
REAL(KIND=JPRB) :: ZJCDFI3G(YRDIMV%NFLEVG,YRDIMF%NS3D,0:YRDIM%NVARMAX)
REAL(KIND=JPRB) :: ZJCDFI2G(YRDIMF%NFD2D,0:YRDIM%NVARMAX), ZJCDFI1G(YRDIMV%NFLEVL,2)
REAL(KIND=JPRB) :: ZJC3(YRDIMV%NFLEVG,YRDIMF%NS3D), ZJC2(YRDIMF%NFD2D)
REAL(KIND=JPRB) :: ZSPA3(YRDIMV%NFLSUR,YRDIM%NSPEC2,YRDIMF%NS3D)
REAL(KIND=JPRB) :: ZSPA2(YRDIM%NSPEC2,YRDIMF%NFD2D)
REAL(KIND=JPRB) :: ZSPA1(YRDIMV%NFLEVL,2)
INTEGER(KIND=JPIM) :: JF, JK, JMLOC, IM, JN, INM, JIR, JM, JSUB, ILEV
REAL(KIND=JPRB) :: ZFM, ZTOTALJCDFI
REAL(KIND=JPRB) :: ZINVLAP,ZQNORM3VOR,ZQNORM3DIV,ZQNORM3TEM,ZQNORM3HUM
REAL(KIND=JPRB) :: ZQNORM2,ZQNORM1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gathercost2.intfb.h"

!        ------------------------------------------------------------------

!     1. Computing the departure from the filtered state at time NSTDFI
!     .  and store the result in YOMSP

IF (LHOOK) CALL DR_HOOK('EVJCDFI',0,ZHOOK_HANDLE)
ASSOCIATE(NSMAX=>YRDIM%NSMAX, NSPEC2=>YRDIM%NSPEC2, NUMP=>YRDIM%NUMP, &
 & NVARMAX=>YRDIM%NVARMAX, &
 & NFD2D=>YRDIMF%NFD2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, NFLSUR=>YRDIMV%NFLSUR, &
 & SIDELP=>YRDYN%SIDELP, SIRPRG=>YRDYN%SIRPRG, SIRPRN=>YRDYN%SIRPRN, &
 & SITR=>YRDYN%SITR, &
 & MYMS=>YRLAP%MYMS, NASM0=>YRLAP%NASM0, &
 & MYLEVS=>YRMP%MYLEVS, NBSETSP=>YRMP%NBSETSP)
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
      DO JN = 0,YRLEP%NCPL4M(IM)-1
        INM=YRLEP%NESM0(IM)+JN
        ZINVLAP= YRLEP%RLEPINN(YRLEP%NPNE(JN/4)+IM)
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
      DO JN = 0,YRLEP%NCPL4M(IM)-1
        INM=YRLEP%NESM0(IM)+JN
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
    RACCSPA3(:,:,:,JSUB) = ZSPA3(:,:,:)
    IF (MYSETV==NBSETSP) RACCSPA2(:,:,JSUB) = ZSPA2(:,:)
    RACCSPA1(:,:) = ZSPA1(:,:)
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

    RACCSPA3(:,:,:,JSUB)=ZSPA3(:,:,:)
    IF (MYSETV==NBSETSP) RACCSPA2(:,:,JSUB)=ZSPA2(:,:)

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

  DO JF = 1, NS3D
    DO JK = 1, NFLEVG
      RSUMJCDFI(:)=RSUMJCDFI(:)+ZJCDFI3G(JK,JF,:)
    ENDDO
  ENDDO
  DO JF = 1, NFD2D
    RSUMJCDFI(:)=RSUMJCDFI(:)+ZJCDFI2G(JF,:)
  ENDDO

  IF (LELAM) THEN
! add 1D contribution for mean wind components
    DO JK=1,NFLEVL
      RSUMJCDFI1D=RSUMJCDFI1D +ZJCDFI1G(JK,1)
      RSUMJCDFI1D=RSUMJCDFI1D +ZJCDFI1G(JK,2)
    ENDDO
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

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EVJCDFI',1,ZHOOK_HANDLE)
END SUBROUTINE EVJCDFI
