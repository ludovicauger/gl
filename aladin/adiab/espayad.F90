SUBROUTINE ESPAYAD(CDCONF)

!**** *ESPAYAD* - Update of R.H.S. for S.-I. solver in non hydrostatic (Adjoint)
!     Purpose :  It computes the sensitivity to the corrective Y term
!                from the sensitivity to the original R.H.S.


!** Interface :
!   ----------
!              *CALL* *ESPAYAD(CDCONF)
!              Explicit arguments :   None
!              -------------------
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------
!     Externals.
!     ---------
!            None

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        C. Fischer    *CNRM/GMAP/EXT*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 99-12-21
!        C. Fischer 00-04-10 change CDCONF='Y' to 'S' + ncurrent_iter
!----------------------------------------------------------------------
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLSUR   ,NS2D     ,NS3D     ,NSPEC2   ,&
                    & NUMP     ,NFLEVL
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPSPD   ,&
                      &SPSP     ,SPEVELT1
USE YEMSP    , ONLY : SPA1
USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC   ,SPEVELT0,SPEVELT9
USE YOMDYN   , ONLY : SITR     ,TDT      ,BETADT   ,SITLAF  ,&
                      &SIRPRN   ,SITRUB   ,SIPRUB   ,NRUBC  ,&
                      &NSITER   ,NCURRENT_ITER
USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD     ,RKAPPA
USE YOMCT0   , ONLY : LNHDYN
USE YOMCT3   , ONLY : NSTEP
USE YEMDYN   , ONLY : XKCOEF
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPLM    ,NPME

IMPLICIT NONE

CHARACTER*1 CDCONF
!* local arrays
REAL_B :: ZYITER (NFLSUR,NSPEC2)
REAL_B :: ZGPT   (       NSPEC2)
REAL_B :: ZEVITER(       NSPEC2)
REAL_B :: ZSPGPT3(NSPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDUM, IM, IN, ISPFIELDS, JA, JB, JLEV, JMLOC, JN, JSE, KTIMLEV

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLGP

!     LOCAL REAL SCALARS
REAL_B :: ZBDT

!----------------------------------------------------------------------
ZYITER=_ZERO_
ZGPT=_ZERO_
ZEVITER=_ZERO_
ZSPGPT3=_ZERO_

IF (CDCONF == 'A' .OR. CDCONF == 'I' .OR. CDCONF == 'S') THEN
!*   6. Adjoint of deallocations (=allocations !?)
!    ---------------------------

  IF (NCURRENT_ITER == NSITER) THEN
    ALLOCATE(SPA3BC(NFLSUR,NSPEC2,NS3D))
    SPA3BC = _ZERO_
    ALLOCATE(SPA2BC(NSPEC2,NS2D))
    SPA2BC = _ZERO_
    ALLOCATE(SPA1BC(NFLSUR,2))
    SPA1BC = _ZERO_
  ENDIF
!*    5. Make corrections for NH case.
!    ----------------------

  IF (LNHDYN) THEN
    ZYITER(:,:) = ZYITER(:,:) - RCPD *SPSPD(:,:)/RCVD
    ZYITER(:,:) = ZYITER(:,:) - RD*SITR*SPT(:,:)/RCVD
  ENDIF

!----------------------------------------------------------------------
!     3. Comput. of (m*Eta_top_dot) spectr. coef.
!     ------------------------------------------
  IF (NRUBC > 0) THEN
    
!*    4. Make corrections related to RUBC
!    ----------------------

    DO JLEV = 1, NFLEVL
      DO JSE  = 1, NSPEC2
        ZEVITER(JSE)=ZEVITER(JSE)+SIPRUB*SPSP(JSE)*SIRPRN
        ZEVITER(JSE)=ZEVITER(JSE)+SITRUB*RKAPPA*SPT(JLEV,JSE)/SITLAF(JLEV)
      ENDDO
    ENDDO

    ZBDT=_HALF_*TDT*BETADT
    JA=1
    IF (NSTEP==0) THEN
      SPEVELT1=SPEVELT1+SPEVELT0
      SPEVELT0=_ZERO_
      SPEVELT1=SPEVELT1+SPEVELT9
      SPEVELT9=_ZERO_
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPLM(IM)-1
          IN=NPME(IM)+JN
          DO JB=0,3
            ZEVITER (ja+jb)=_ZERO_
            ZGPT(JA+JB)=ZGPT(JA+JB)+SIGN(_ONE_,TDT)*SPEVELT1(JA+JB)*XKCOEF(IN)
            ZSPGPT3(JA+JB)=ZSPGPT3(JA+JB)-&
             &SIGN(_ONE_,TDT)*SPEVELT1(JA+JB)*XKCOEF(IN)
            SPEVELT1(JA+JB)=_ZERO_
          ENDDO
          JA=JA+4
        ENDDO
      ENDDO
    ELSE
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPLM(IM)-1
          IN=NPME(IM)+JN
          DO JB=0,3
            SPEVELT1(JA+JB)=SPEVELT1(JA+JB)+ZBDT*ZEVITER (JA+JB)
            SPEVELT0(JA+JB)=SPEVELT0(JA+JB)-_TWO_*ZBDT*ZEVITER (JA+JB)
            SPEVELT9(JA+JB)=SPEVELT9(JA+JB)+ZBDT*ZEVITER (JA+JB)
            ZEVITER (JA+JB)=_ZERO_
            ZGPT(JA+JB)=ZGPT(JA+JB)+SIGN(_ONE_,TDT)*SPEVELT1(JA+JB)*XKCOEF(IN)
            ZSPGPT3(JA+JB)=ZSPGPT3(JA+JB)-&
             &SIGN(_ONE_,TDT)*SPEVELT1(JA+JB)*XKCOEF(IN)
            SPEVELT1(JA+JB)=_ZERO_
          ENDDO
          JA=JA+4
        ENDDO
      ENDDO
      SPEVELT1=SPEVELT1+SPEVELT0
      SPEVELT0=_ZERO_
      SPEVELT0=SPEVELT0+SPEVELT9
      SPEVELT9=_ZERO_
    ENDIF
    IF (NRUBC == 1) THEN
      ZSPGPT3(:)=_ZERO_
    ELSE
      LLGP=.FALSE.
      KTIMLEV=1
      ISPFIELDS=1
      CALL ESC2RAD(KTIMLEV,LLGP,IDUM,ISPFIELDS,ZSPGPT3,NSPEC2)
    ENDIF
  ENDIF
!----------------------------------------------------------------------
!*    2. Retrieve original R.H.S.
!    -----------------------------
  SPA3BC(:,:,:) = SPA3BC(:,:,:) + SPA3(:,:,:)
  SPA3(:,:,:) = _ZERO_

  SPA2BC(:,:) = SPA2BC(:,:) + SPA2(:,:)
  SPA2(:,:) = _ZERO_

  SPA1BC(:,:) = SPA1BC(:,:) + SPA1(:,:)
  SPA1(:,:) = _ZERO_
!*    1. Copy "Y" to local array
!    -----------------------------------
  IF (LNHDYN) THEN
    SPSPD(:,:) = SPSPD(:,:) + ZYITER (:,:)
    ZYITER (:,:) = _ZERO_
  ELSEIF (NRUBC > 0) THEN
    SPSP(:) = SPSP(:) + ZGPT (:)
    ZGPT (:) = _ZERO_
  ENDIF
ENDIF
RETURN
END SUBROUTINE ESPAYAD
