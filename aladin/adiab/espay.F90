SUBROUTINE ESPAY(CDCONF)

!**** *ESPAY* - Update of R.H.S. for S.-I. solver in non hydrostatic
!     Purpose :  It retrieves the temporarily saved original R.H.S.
!     -------    from SPABCx tables and makes correction by Y term

!** Interface :
!   ----------
!              *CALL* *ESPAY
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
!        R. Bubnova    *CNRM/GMAP/EXT*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 95-02-26
!        Modified : 95-06-07  F90-LD
!        R. El Khatib 99-04-07 : NRUBC=2
!        C. Fischer 00-04-10  change CDCONF='Y' to 'S' + ncurrent_iter
!        03-2002 J.Vivoda PC schemes for NH dynamics (LPC_XXXX keys)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R.ZAABOUL     08-Dec-2003 Spectral fields not coded in esc2r
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,NUMP     ,NFLEVL
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPSPD   ,&
 & SPSP     ,SPEVELT1,SPDIV    ,SPSVD   ,SPA1  
USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC   ,SPEVELT0,SPEVELT9
USE YOMDYN   , ONLY : SITR     ,TDT      ,BETADT   ,SITLAF  ,&
 & SIRPRN   ,SITRUB   ,SIPRUB   ,NRUBC  ,&
 & NSITER   ,NCURRENT_ITER  
USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD     ,RKAPPA
USE YOMCT0   , ONLY : LNHDYN   ,LPC_OLD  , LPC_NOTR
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

REAL(KIND=JPRB) :: ZPCDIV(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZPCT  (NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZPCSPD(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZPCSVD(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZPCSP (NSPEC2)

INTEGER(KIND=JPIM) :: IDUM, IM, IN, ISPFIELDS, JA, JB, JLEV, JMLOC, JN, JSE, I_KTIMLEV

LOGICAL :: LLGP

REAL(KIND=JPRB) :: ZBDT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! #include "esc2r.intfb.h" ! removed since esc2r is not used yet !
#include "abor1.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPAY',0,ZHOOK_HANDLE)
IF (CDCONF == 'A' .OR. CDCONF == 'I' .OR. CDCONF == 'S') THEN
!*    1. Copy "Y" to local array
!    -----------------------------------
  IF (LNHDYN.AND.LPC_OLD) THEN
    ZYITER (:,:) = SPSPD(:,:)
  ELSEIF( LPC_NOTR )THEN
    ZPCDIV(:,:) = SPDIV(:,:)
    ZPCT  (:,:) = SPT  (:,:)
    ZPCSP (:)   = SPSP (:)
    IF( LNHDYN )THEN
      ZPCSVD(:,:) = SPSVD(:,:)
      ZPCSPD(:,:) = SPSPD(:,:)
    ENDIF
  ENDIF
  IF (NRUBC > 0) THEN
    ZGPT (:)     = SPSP(:)
  ENDIF
!----------------------------------------------------------------------
!*    2. Retrieve original R.H.S.
!    -----------------------------
  SPA3(:,:,:) = SPA3BC(:,:,:)
  SPA2(:,:)   = SPA2BC(:,:)
  SPA1(:,:)   = SPA1BC(:,:)
!----------------------------------------------------------------------
!     3. Comput. of (m*Eta_top_dot) spectr. coef.
!     ------------------------------------------
  IF (NRUBC > 0) THEN
    IF (NRUBC == 1) THEN
      ZSPGPT3(:)=0.0_JPRB
    ELSE
      LLGP=.FALSE.
      I_KTIMLEV=1
      ISPFIELDS=1
!      CALL ESC2R(I_KTIMLEV,LLGP,IDUM,ISPFIELDS,ZSPGPT3,NSPEC2)
       CALL ABOR1('ESPAY : SPECTRAL FIELDS NOT CODED')
    ENDIF
    ZBDT=0.5_JPRB*TDT*BETADT
    JA=1
    IF (NSTEP==0) THEN
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPLM(IM)-1
          IN=NPME(IM)+JN
          DO JB=0,3
            SPEVELT1(JA+JB)=&
             & SIGN(1.0_JPRB,TDT)*(ZGPT(JA+JB)-ZSPGPT3(JA+JB))*XKCOEF(IN)  
            ZEVITER (ja+jb)=0.0_JPRB
          ENDDO
          JA=JA+4
        ENDDO
      ENDDO
      SPEVELT9=SPEVELT1
      SPEVELT0=SPEVELT1
    ELSE
      SPEVELT9=SPEVELT0
      SPEVELT0=SPEVELT1
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPLM(IM)-1
          IN=NPME(IM)+JN
          DO JB=0,3
            SPEVELT1(JA+JB)=&
             & SIGN(1.0_JPRB,TDT)*(ZGPT(JA+JB)-ZSPGPT3(JA+JB))*XKCOEF(IN)  
            ZEVITER (JA+JB)=ZBDT*(SPEVELT1(JA+JB)-&
             & 2.0_JPRB*SPEVELT0(JA+JB)+SPEVELT9(JA+JB))  
          ENDDO
          JA=JA+4
        ENDDO
      ENDDO
    ENDIF

!*    4. Make corrections related to RUBC
!    ----------------------

    DO JLEV = 1, NFLEVL
      DO JSE  = 1, NSPEC2
        SPT(JLEV,JSE)=SPT(JLEV,JSE)+SITRUB*RKAPPA*ZEVITER(JSE)/SITLAF(JLEV)
        SPSP(JSE)=SPSP(JSE)+SIPRUB*ZEVITER(JSE)*SIRPRN
      ENDDO
    ENDDO
  ENDIF

!*    5. Make corrections for NH case.
!    ----------------------

  IF( LPC_OLD.AND.LNHDYN )THEN           
    SPT(:,:)   = SPT(:,:)   - RD*SITR*ZYITER(:,:)/RCVD
    SPSPD(:,:) = SPSPD(:,:) - RCPD *  ZYITER(:,:)/RCVD
  ELSEIF( LPC_NOTR )THEN
    SPDIV(:,:) = SPDIV(:,:) + ZPCDIV(:,:) 
    SPT  (:,:) = SPT  (:,:) + ZPCT  (:,:) 
    SPSP (:)   = SPSP (:)   + ZPCSP (:) 
    IF( LNHDYN )THEN
      SPSVD(:,:) = SPSVD(:,:) + ZPCSVD(:,:) 
      SPSPD(:,:) = SPSPD(:,:) + ZPCSPD(:,:) 
    ENDIF
  ENDIF

  IF (NCURRENT_ITER == NSITER) THEN
    DEALLOCATE(SPA3BC)
    DEALLOCATE(SPA2BC)
    DEALLOCATE(SPA1BC)
  ENDIF
ENDIF
IF (LHOOK) CALL DR_HOOK('ESPAY',1,ZHOOK_HANDLE)
END SUBROUTINE ESPAY
