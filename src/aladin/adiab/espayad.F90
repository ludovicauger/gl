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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R.ZAABOUL     08-Dec-2003 Spectral fields not coded
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLSUR   ,NS2D     ,NS3D     ,NSPEC2   ,&
 & NUMP     ,NFLEVL  
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPSPD   ,&
 & SPSP     ,SPEVELT1 ,SPA1  
USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC   ,SPEVELT0,SPEVELT9
USE YOMDYN   , ONLY : SITR     ,TDT      ,BETADT   ,SITLAF  ,&
 & SIRPRN   ,SITRUB   ,SIPRUB   ,NRUBC  ,&
 & NSITER   ,NCURRENT_ITER  
USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD     ,RKAPPA
USE YOMCT0   , ONLY : LNHDYN
USE YOMCT3   , ONLY : NSTEP
USE YEMDYN   , ONLY : XKCOEF
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPLM    ,NPME

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB) :: ZYITER (NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZGPT   (       NSPEC2)
REAL(KIND=JPRB) :: ZEVITER(       NSPEC2)
REAL(KIND=JPRB) :: ZSPGPT3(NSPEC2)

INTEGER(KIND=JPIM) :: IDUM, IM, IN, ISPFIELDS, JA, JB, JLEV, JMLOC, JN, JSE, I_KTIMLEV

LOGICAL :: LLGP

REAL(KIND=JPRB) :: ZBDT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! #include "esc2rad.intfb.h" ! removed since esc2rad is not used yet !
#include "abor1.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPAYAD',0,ZHOOK_HANDLE)
ZYITER=0.0_JPRB
ZGPT=0.0_JPRB
ZEVITER=0.0_JPRB
ZSPGPT3=0.0_JPRB

IF (CDCONF == 'A' .OR. CDCONF == 'I' .OR. CDCONF == 'S') THEN
!*   6. Adjoint of deallocations (=allocations !?)
!    ---------------------------

  IF (NCURRENT_ITER == NSITER) THEN
    ALLOCATE(SPA3BC(NFLSUR,NSPEC2,NS3D))
    SPA3BC = 0.0_JPRB
    ALLOCATE(SPA2BC(NSPEC2,NS2D))
    SPA2BC = 0.0_JPRB
    ALLOCATE(SPA1BC(NFLSUR,2))
    SPA1BC = 0.0_JPRB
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

    ZBDT=0.5_JPRB*TDT*BETADT
    JA=1
    IF (NSTEP==0) THEN
      SPEVELT1=SPEVELT1+SPEVELT0
      SPEVELT0=0.0_JPRB
      SPEVELT1=SPEVELT1+SPEVELT9
      SPEVELT9=0.0_JPRB
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPLM(IM)-1
          IN=NPME(IM)+JN
          DO JB=0,3
            ZEVITER (ja+jb)=0.0_JPRB
            ZGPT(JA+JB)=ZGPT(JA+JB)+SIGN(1.0_JPRB,TDT)*SPEVELT1(JA+JB)*XKCOEF(IN)
            ZSPGPT3(JA+JB)=ZSPGPT3(JA+JB)-&
             & SIGN(1.0_JPRB,TDT)*SPEVELT1(JA+JB)*XKCOEF(IN)  
            SPEVELT1(JA+JB)=0.0_JPRB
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
            SPEVELT0(JA+JB)=SPEVELT0(JA+JB)-2.0_JPRB*ZBDT*ZEVITER (JA+JB)
            SPEVELT9(JA+JB)=SPEVELT9(JA+JB)+ZBDT*ZEVITER (JA+JB)
            ZEVITER (JA+JB)=0.0_JPRB
            ZGPT(JA+JB)=ZGPT(JA+JB)+SIGN(1.0_JPRB,TDT)*SPEVELT1(JA+JB)*XKCOEF(IN)
            ZSPGPT3(JA+JB)=ZSPGPT3(JA+JB)-&
             & SIGN(1.0_JPRB,TDT)*SPEVELT1(JA+JB)*XKCOEF(IN)  
            SPEVELT1(JA+JB)=0.0_JPRB
          ENDDO
          JA=JA+4
        ENDDO
      ENDDO
      SPEVELT1=SPEVELT1+SPEVELT0
      SPEVELT0=0.0_JPRB
      SPEVELT0=SPEVELT0+SPEVELT9
      SPEVELT9=0.0_JPRB
    ENDIF
    IF (NRUBC == 1) THEN
      ZSPGPT3(:)=0.0_JPRB
    ELSE
      LLGP=.FALSE.
      I_KTIMLEV=1
      ISPFIELDS=1
!      CALL ESC2RAD(I_KTIMLEV,LLGP,IDUM,ISPFIELDS,ZSPGPT3,NSPEC2)
       CALL ABOR1('ESPAYAD : SPECTRAL FIELDS NOT CODED')
    ENDIF
  ENDIF
!----------------------------------------------------------------------
!*    2. Retrieve original R.H.S.
!    -----------------------------
  SPA3BC(:,:,:) = SPA3BC(:,:,:) + SPA3(:,:,:)
  SPA3(:,:,:) = 0.0_JPRB

  SPA2BC(:,:) = SPA2BC(:,:) + SPA2(:,:)
  SPA2(:,:) = 0.0_JPRB

  SPA1BC(:,:) = SPA1BC(:,:) + SPA1(:,:)
  SPA1(:,:) = 0.0_JPRB
!*    1. Copy "Y" to local array
!    -----------------------------------
  IF (LNHDYN) THEN
    SPSPD(:,:) = SPSPD(:,:) + ZYITER (:,:)
    ZYITER (:,:) = 0.0_JPRB
  ELSEIF (NRUBC > 0) THEN
    SPSP(:) = SPSP(:) + ZGPT (:)
    ZGPT (:) = 0.0_JPRB
  ENDIF
ENDIF
IF (LHOOK) CALL DR_HOOK('ESPAYAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPAYAD
