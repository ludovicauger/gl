!----------------------------------------------------------------------------
SUBROUTINE RRTM_TAUMOL15 (KIDIA,KFDIA,KLEV,P_TAU,&
 & P_TAUAERL,P_FAC00,P_FAC01,P_FAC10,P_FAC11,K_JP,K_JT,K_JT1,P_ONEMINUS,&
 & P_COLH2O,P_COLCO2,P_COLN2O,K_LAYTROP,P_SELFFAC,P_SELFFRAC,K_INDSELF,PFRAC)  

!     BAND 15:  2380-2600 cm-1 (low - N2O,CO2; high - nothing)

!     AUTHOR.
!     -------
!      JJMorcrette, ECMWF

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      NEC           25-Oct-2007 Optimisations
!      JJMorcrette 20110613 flexible number of g-points
! ---------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARRRTM  , ONLY : JPBAND
USE YOERRTM  , ONLY : JPGPT  ,NGS14  ,NG15
USE YOERRTWN , ONLY : NSPA   
USE YOERRTA15, ONLY : ABSA   ,FRACREFA,SELFREF,STRRAT
USE YOMDIM , ONLY : NFLEVG

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_TAU(KIDIA:KFDIA,JPGPT,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TAUAERL(KIDIA:KFDIA,NFLEVG,JPBAND) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_FAC00(KIDIA:KFDIA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_FAC01(KIDIA:KFDIA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_FAC10(KIDIA:KFDIA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_FAC11(KIDIA:KFDIA,NFLEVG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_JP(KIDIA:KFDIA,NFLEVG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_JT(KIDIA:KFDIA,NFLEVG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_JT1(KIDIA:KFDIA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ONEMINUS
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_COLH2O(KIDIA:KFDIA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_COLCO2(KIDIA:KFDIA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_COLN2O(KIDIA:KFDIA,NFLEVG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_LAYTROP(KIDIA:KFDIA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_SELFFAC(KIDIA:KFDIA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_SELFFRAC(KIDIA:KFDIA,NFLEVG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_INDSELF(KIDIA:KFDIA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRAC(KIDIA:KFDIA,JPGPT,NFLEVG) 

! ---------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IG, IND0, IND1, INDS, JS, JLAY
INTEGER(KIND=JPIM) :: JLON

REAL(KIND=JPRB) :: Z_FAC000, Z_FAC001, Z_FAC010, Z_FAC011, Z_FAC100, Z_FAC101,&
 & Z_FAC110, Z_FAC111, Z_FS, Z_SPECCOMB, Z_SPECMULT, Z_SPECPARM  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     Compute the optical depth by interpolating in ln(pressure), 
!     temperature, and appropriate species.  Below LAYTROP, the water
!     vapor self-continuum is interpolated (in temperature) separately. 
 
IF (LHOOK) CALL DR_HOOK('RRTM_TAUMOL15',0,ZHOOK_HANDLE)

DO JLAY = 1, KLEV
  DO JLON = KIDIA, KFDIA
    IF (JLAY <= K_LAYTROP(JLON)) THEN
      Z_SPECCOMB = P_COLN2O(JLON,JLAY) + STRRAT*P_COLCO2(JLON,JLAY)
      Z_SPECPARM = P_COLN2O(JLON,JLAY)/Z_SPECCOMB
      Z_SPECPARM = MIN(Z_SPECPARM,P_ONEMINUS)
      Z_SPECMULT = 8._JPRB*(Z_SPECPARM)
      JS = 1 + INT(Z_SPECMULT)
      Z_FS = MOD(Z_SPECMULT,1.0_JPRB)
!-----jjm        
      Z_FAC000 = (1.0_JPRB - Z_FS) * P_FAC00(JLON,JLAY)
      Z_FAC010 = (1.0_JPRB - Z_FS) * P_FAC10(JLON,JLAY)
      Z_FAC100 = Z_FS * P_FAC00(JLON,JLAY)
      Z_FAC110 = Z_FS * P_FAC10(JLON,JLAY)
      Z_FAC001 = (1.0_JPRB - Z_FS) * P_FAC01(JLON,JLAY)
      Z_FAC011 = (1.0_JPRB - Z_FS) * P_FAC11(JLON,JLAY)
      Z_FAC101 = Z_FS * P_FAC01(JLON,JLAY)
      Z_FAC111 = Z_FS * P_FAC11(JLON,JLAY)
!------         
      IND0 = ((K_JP(JLON,JLAY)-1)*5+(K_JT(JLON,JLAY)-1))*NSPA(15) + JS
      IND1 = (K_JP(JLON,JLAY)*5+(K_JT1(JLON,JLAY)-1))*NSPA(15) + JS
      INDS = K_INDSELF(JLON,JLAY)
!-- DS_990714  
!-- jjm20110728 re-establishing the loop instead of specified IG to allow a flexible number of NG15
      DO IG = 1, NG15
!      IG=1
        P_TAU(JLON,NGS14+IG,JLAY) = Z_SPECCOMB *&
   !     &((1. - Z_FS)*(P_FAC00(JLON,JLAY) * ABSA(IND0,IG) +
   !     &            P_FAC10(JLON,JLAY) * ABSA(IND0+9,IG) +
   !     &            P_FAC01(JLON,JLAY) * ABSA(IND1,IG) + 
   !     &            P_FAC11(JLON,JLAY) * ABSA(IND1+9,IG)) +
   !     &     Z_FS *  (P_FAC01(JLON,JLAY) * ABSA(IND1+1,IG) +
   !     &            P_FAC10(JLON,JLAY) * ABSA(IND0+10,IG) +
   !     &            P_FAC00(JLON,JLAY) * ABSA(IND0+1,IG) +
   !     &            P_FAC11(JLON,JLAY) * ABSA(IND1+10,IG))) +
        & (Z_FAC000 * ABSA(IND0   ,IG) +&
        & Z_FAC100 * ABSA(IND0+ 1,IG) +&
        & Z_FAC010 * ABSA(IND0+ 9,IG) +&
        & Z_FAC110 * ABSA(IND0+10,IG) +&
        & Z_FAC001 * ABSA(IND1   ,IG) +&
        & Z_FAC101 * ABSA(IND1+ 1,IG) +&
        & Z_FAC011 * ABSA(IND1+ 9,IG) +&
        & Z_FAC111 * ABSA(IND1+10,IG))+&
        & P_COLH2O(JLON,JLAY) * &
        & P_SELFFAC(JLON,JLAY) * (SELFREF(INDS,IG) + &
        & P_SELFFRAC(JLON,JLAY) *&
        & (SELFREF(INDS+1,IG) - SELFREF(INDS,IG)))&
        & + P_TAUAERL(JLON,JLAY,15)  
       PFRAC(JLON,NGS14+IG,JLAY) = FRACREFA(IG,JS) + Z_FS *&
        & (FRACREFA(IG,JS+1) - FRACREFA(IG,JS))  
!      IG=2
!      P_TAU(JLON,NGS14+IG,JLAY) = Z_SPECCOMB *&
!   !     &((1. - Z_FS)*(P_FAC00(JLON,JLAY) * ABSA(IND0,IG) +
!   !     &            P_FAC10(JLON,JLAY) * ABSA(IND0+9,IG) +
!   !     &            P_FAC01(JLON,JLAY) * ABSA(IND1,IG) +
!   !     &            P_FAC11(JLON,JLAY) * ABSA(IND1+9,IG)) +
!   !     &     Z_FS *  (P_FAC01(JLON,JLAY) * ABSA(IND1+1,IG) +
!   !     &            P_FAC10(JLON,JLAY) * ABSA(IND0+10,IG) +
!   !     &            P_FAC00(JLON,JLAY) * ABSA(IND0+1,IG) +
!   !     &            P_FAC11(JLON,JLAY) * ABSA(IND1+10,IG))) +
!       & (Z_FAC000 * ABSA(IND0   ,IG) +&
!       & Z_FAC100 * ABSA(IND0+ 1,IG) +&
!       & Z_FAC010 * ABSA(IND0+ 9,IG) +&
!!       & Z_FAC110 * ABSA(IND0+10,IG) +&
!       & Z_FAC001 * ABSA(IND1   ,IG) +&
!       & Z_FAC101 * ABSA(IND1+ 1,IG) +&
!       & Z_FAC011 * ABSA(IND1+ 9,IG) +&
!       & Z_FAC111 * ABSA(IND1+10,IG))+&
!       & P_COLH2O(JLON,JLAY) *&
!       & P_SELFFAC(JLON,JLAY) * (SELFREF(INDS,IG) +&
!       & P_SELFFRAC(JLON,JLAY) *&
!       & (SELFREF(INDS+1,IG) - SELFREF(INDS,IG)))&
!       & + P_TAUAERL(JLON,JLAY,15)  
!        PFRAC(JLON,NGS14+IG,JLAY) = FRACREFA(IG,JS) + Z_FS *&
!         & (FRACREFA(IG,JS+1) - FRACREFA(IG,JS))  
      ENDDO
!-- jjm20110728
!-- DS_990714  
    ENDIF

    IF (JLAY > K_LAYTROP(JLON)) THEN
      DO IG = 1, NG15
!-- jjm20110728 re-establishing the loop instead of specified IG to allow a flexible number of NG15
!-- DS_990714  
!      IG=1
        P_TAU(JLON,NGS14+IG,JLAY) = P_TAUAERL(JLON,JLAY,15)
        PFRAC(JLON,NGS14+IG,JLAY) = 0.0_JPRB
!      IG=2
!      P_TAU(JLON,NGS14+IG,JLAY) = P_TAUAERL(JLON,JLAY,15)
!      PFRAC(JLON,NGS14+IG,JLAY) = 0.0_JPRB
      ENDDO
!-- jjm20110728
!-- DS_990714  
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('RRTM_TAUMOL15',1,ZHOOK_HANDLE)

END SUBROUTINE RRTM_TAUMOL15
