SUBROUTINE ESPAY(CDCONF)

! ESPAY - Update of R.H.S. for S.-I. solver in non hydrostatic

! Purpose
! -------
!   It retrieves the temporarily saved original R.H.S.
!   from SPABCx tables and makes correction by Y term

!   This routine is called only for the corrector step of lpc_old=true.

! Interface
! ---------
!   CDCONF - ??

! Externals
! ---------
!   None

! Method
! ------

! Reference
! ---------
!   Documentation of ARPEGE/ALADIN

! Author
! ------
!   26-Feb-1995 R. Bubnova (CNRM/GMAP/EXT, METEO-FRANCE)

! Modifications
! -------------
!   07-Jun-1995 F90-LD
!   07-Apr-1999 R. El Khatib  NRUBC=2
!   10-Apr-2004 C. Fischer    change CDCONF='Y' to 'S' + ncurrent_iter
!      Mar-2002 J. Vivoda     PC schemes for NH dynamics (LPC_XXXX keys)
!   01-Oct-2003 M. Hamrud     CY28 Cleaning
!   08-Dec-2003 R. ZAABOUL    Spectral fields not coded in esc2r
!   10-Jun-2004 J. Masek      NH cleaning (LPC_NOTR)
!   01-Jul-2004 K. Yessad     Make clearer the tests for PC scheme.
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YEMDYN   , ONLY : XKCOEF
USE YEMLAP   , ONLY : NCPLM    ,NPME
USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC   ,SPEVELT0 ,SPEVELT9
USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD     ,RKAPPA
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,NUMP     ,NFLEVL
USE YOMDYN   , ONLY : SITR     ,TDT      ,BETADT   ,SITLAF   ,SIRPRN   , &
 &                    SITRUB   ,SIPRUB   ,NRUBC    ,NSITER   ,           &
 &                    NCURRENT_ITER  
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMLAP   , ONLY : MYMS
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPSPD    ,SPSP     , &
 &                    SPEVELT1 ,SPA1  

!------------------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZYITER (NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZGPT   (       NSPEC2)
REAL(KIND=JPRB) :: ZEVITER(       NSPEC2)
REAL(KIND=JPRB) :: ZSPGPT3(NSPEC2)

INTEGER(KIND=JPIM) :: IDUM, IM, IN, ISPFIELDS, IJA, JB, JLEV, JMLOC, JN, JSE
INTEGER(KIND=JPIM) :: I_KTIMLEV

LOGICAL :: LLGP

REAL(KIND=JPRB) :: ZBDT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

! #include "esc2r.intfb.h" ! removed since esc2r is not used yet !
#include "abor1.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPAY',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

IF (CDCONF == 'A' .OR. CDCONF == 'I' .OR. CDCONF == 'S') THEN

!*    1. Copy "Y" to local array.
!     ---------------------------

  ZYITER (:,:) = SPSPD(:,:)
  IF (NRUBC > 0) THEN
    ZGPT (:)     = SPSP(:)
  ENDIF

!------------------------------------------------------------------------------

!*    2. Retrieve original R.H.S.
!     ---------------------------

  SPA3(:,:,:) = SPA3BC(:,:,:)
  SPA2(:,:)   = SPA2BC(:,:)
  SPA1(:,:)   = SPA1BC(:,:)

!------------------------------------------------------------------------------

!     3. Comput. of (m*Eta_top_dot) spectr. coef.
!     -------------------------------------------

  IF (NRUBC > 0) THEN
    IF (NRUBC == 1) THEN
      ZSPGPT3(:)=0.0_JPRB
    ELSE
      LLGP=.FALSE.
      I_KTIMLEV=1
      ISPFIELDS=1
!     CALL ESC2R(I_KTIMLEV,LLGP,IDUM,ISPFIELDS,ZSPGPT3,NSPEC2)
      CALL ABOR1('ESPAY : SPECTRAL FIELDS NOT CODED')
    ENDIF
    ZBDT=0.5_JPRB*TDT*BETADT
    IJA=1
    IF (NSTEP==0) THEN
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPLM(IM)-1
          IN=NPME(IM)+JN
          DO JB=0,3
            SPEVELT1(IJA+JB)=&
             & SIGN(1.0_JPRB,TDT)*(ZGPT(IJA+JB)-ZSPGPT3(IJA+JB))*XKCOEF(IN)  
            ZEVITER (IJA+JB)=0.0_JPRB
          ENDDO
          IJA=IJA+4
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
            SPEVELT1(IJA+JB)=&
             & SIGN(1.0_JPRB,TDT)*(ZGPT(IJA+JB)-ZSPGPT3(IJA+JB))*XKCOEF(IN)  
            ZEVITER (IJA+JB)=ZBDT*(SPEVELT1(IJA+JB)-&
             & 2.0_JPRB*SPEVELT0(IJA+JB)+SPEVELT9(IJA+JB))  
          ENDDO
          IJA=IJA+4
        ENDDO
      ENDDO
    ENDIF

!------------------------------------------------------------------------------

!*    4. Make corrections related to RUBC.
!     ------------------------------------

    DO JLEV = 1, NFLEVL
      DO JSE  = 1, NSPEC2
        SPT(JLEV,JSE)=SPT(JLEV,JSE)+SITRUB*RKAPPA*ZEVITER(JSE)/SITLAF(JLEV)
        SPSP(JSE)=SPSP(JSE)+SIPRUB*ZEVITER(JSE)*SIRPRN
      ENDDO
    ENDDO
  ENDIF

!------------------------------------------------------------------------------

!*    5. Make corrections for NH case.
!    ----------------------

  DO JLEV = 1, NFLEVL
    DO JSE  = 1, NSPEC2
      SPT(JLEV,JSE)=SPT(JLEV,JSE)-(RD*SITR/RCVD)*ZYITER(JLEV,JSE)
      SPSPD(JLEV,JSE)=SPSPD(JLEV,JSE)-(RCPD/RCVD)*ZYITER(JLEV,JSE)
    ENDDO
  ENDDO

  IF (NCURRENT_ITER == NSITER) THEN
    DEALLOCATE(SPA3BC)
    DEALLOCATE(SPA2BC)
    DEALLOCATE(SPA1BC)
  ENDIF

ENDIF

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPAY',1,ZHOOK_HANDLE)
END SUBROUTINE ESPAY
