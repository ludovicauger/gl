SUBROUTINE TM5_REACBUD(KIDIA, KFDIA, KLON, KLEV, KL, KNSTEP, PAIRD, PCR2, PCR3, PBUDRJ, PBUDRR )


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!--------------------------------------------------------------------------
!
!*** CALCULATION OF REACTION BUDGETS due to gas-phase chemistry and photolysis
!
!--------------------------------------------------------------------------
!
!
!
!**   INTERFACE.
!     ----------
!          *TM5_bdug* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KL    :  Current level  
! KNSTEP:  number of time steps for which individual budget terms are accumulated 
! PCR2 (KLON,NPHOTO)    : budget contribution due to photolysis           
! PCR3 (KLON,NCHEM)     : budget contribution due to chem          !
!
!
! OUTPUTS:
! -------
! PBUDRJ, PBUDRR (KLON,KLEV,NCHEM)  : splitted tendencies due to photolysis/oxidation (kg/kg/s)
!
! LOCAL:
! -------
!
! ZFAC
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2010-10-08



USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : NCHEM, YCHEM
USE TM5_CHEM_MODULE , ONLY : NREAC, IOH, IO3, NRR, NRJ, &
 & N_O3_PROD_LOSS, O3_PROD_LOSS, O3_TRACE_STORE 
USE TM5_PHOTOLYSIS_NEW , ONLY : NPHOTO

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON, KLEV, KL
INTEGER(KIND=JPIM),INTENT(IN) :: KNSTEP
REAL(KIND=JPRB),INTENT(IN)    :: PAIRD(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PCR2(KLON,NPHOTO)
REAL(KIND=JPRB),INTENT(IN)    :: PCR3(KLON,NREAC)
REAL(KIND=JPRB),INTENT(INOUT) :: PBUDRJ(KLON,KLEV,NCHEM)
REAL(KIND=JPRB),INTENT(INOUT) :: PBUDRR(KLON,KLEV,NCHEM)

! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! * counters
INTEGER(KIND=JPIM) :: JL, JR,JT, JH
REAL(KIND=JPRB)    :: ZFAC


IF (LHOOK) CALL DR_HOOK('TM5_REACBUD',0,ZHOOK_HANDLE )


      ! Fill reaction tendencies for reaction with OH and photolysis 
      ! arrays nrr and nrj are used to determine which species are
      ! involved in a reaction 
      !
      DO JL=KIDIA,KFDIA
        DO JT=1,NCHEM
          ZFAC=YCHEM(JT)%RMOLMASS/(PAIRD(JL)*KNSTEP)
          ! search for all corresponding photolysis rates that contribute to loss of tracer JT
          DO JR=1_JPIM,NPHOTO
            IF (NRJ(JR) == JT) THEN
              PBUDRJ(JL,KL,JT)=PBUDRJ(JL,KL,JT)+ PCR2(JL,JR)*ZFAC  !units kg/kg/s  
            ENDIF
          ENDDO
          ! search for reactions of species JT with OH ...
          DO JR=1_JPIM,NREAC
            IF   ((NRR(JR,1) == JT .AND. NRR(JR,2) == IOH) & 
         &  .OR.  (NRR(JR,2) == JT .AND. NRR(JR,1) == IOH)) THEN
              PBUDRR(JL,KL,JT)=PBUDRR(JL,KL,JT)+ PCR3(JL,JR)*ZFAC  !units  kg/kg/s 
            ENDIF
          ENDDO !nj
        ENDDO
      ENDDO
      !
      ! fill a couple of empty entries in photolysis budget
      ! with reaction budgets for O3 prod / loss (terms that are not yet
      ! provided above)
      !
      DO JL=KIDIA,KFDIA
        DO JH = 1,N_O3_PROD_LOSS
          JT=O3_TRACE_STORE(JH)
          JR=O3_PROD_LOSS(JH)
          ZFAC=YCHEM(IO3)%RMOLMASS/(PAIRD(JL)*KNSTEP)
          PBUDRJ(JL,KL,JT)=PBUDRJ(JL,KL,JT)+ PCR3(JL,JR)*ZFAC  !units kg/kg/s 
        ENDDO
      ENDDO
      
      

IF (LHOOK) CALL DR_HOOK('TM5_REACBUD',1,ZHOOK_HANDLE )

END SUBROUTINE TM5_REACBUD

