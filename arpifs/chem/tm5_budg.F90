SUBROUTINE TM5_INCBUD(KIDIA, KFDIA, KLON, PRR, PRJ, PY, PCR2, PCR3)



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
!          *TM5_incbud* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! PRR   :  gas phase reaction rates at current level
! PRJ   :  photolysis rates at current level
! PY(KLON,NCHEM)        : concentrations after reaction  (molec/cm3?)
!
!
! OUTPUTS:
! -------
! PCR2 (KLON,NPHOTO)    : budget contribution due to photolysis           
! PCR3 (KLON,NCHEM)     : budget contribution due to chem          
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2010-10-08



USE PARKIND1 , ONLY : JPIM,    JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR 
USE YOM_YGFL , ONLY : NCHEM , YCHEM
USE TM5_CHEM_MODULE , ONLY : NRJ, NRR, NPHOTO, NREAC

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON
REAL(KIND=JPRB),INTENT(IN)    :: PY(KLON,NCHEM+3)  ! concentrations
REAL(KIND=JPRB),INTENT(IN)    :: PRJ(KLON,NPHOTO)  ! photolysis reaction rates at specific level
REAL(KIND=JPRB),INTENT(IN)    :: PRR(KLON,NREAC)   ! chemistry reaction rates at specific level
REAL(KIND=JPRB),INTENT(INOUT) :: PCR2(KLON,NPHOTO) ! photolysis budget accumulators
REAL(KIND=JPRB),INTENT(INOUT) :: PCR3(KLON,NREAC)  ! chemistry  budget accumulators
! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! * counters
INTEGER(KIND=JPIM) :: JL, JR, J1, J2


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TM5_INCBUD',0,ZHOOK_HANDLE )



      DO JR=1_JPIM,NPHOTO !photolysis rates
         J1=nrj(JR)
         DO JL=KIDIA,KFDIA
               IF(J1 > 0_JPIM) PCR2(JL,JR)=PCR2(JL,JR)+PRJ(JL,JR)*PY(JL,J1)
         ENDDO
      ENDDO!JR=1,nj


      DO JR=1_JPIM,NREAC !reactions
         J1=nrr(JR,1) !make sure J1 > 0
         J2=nrr(JR,2)
         IF (J2 > 0_JPIM) THEN
           DO JL=KIDIA,KFDIA
             PCR3(JL,JR)= PCR3(JL,JR)+PY(JL,J1)*PY(JL,J2)*PRR(JL,JR)
           ENDDO
         ELSE
           DO JL=KIDIA,KFDIA
             PCR3(JL,JR)= PCR3(JL,JR)+PY(JL,J1)*PRR(JL,JR)
           ENDDO
         ENDIF
      ENDDO  !JR=1,nreac



IF (LHOOK) CALL DR_HOOK('TM5_INCBUD',1,ZHOOK_HANDLE )

end subroutine TM5_INCBUD


subroutine TM5_REACBUD(KIDIA, KFDIA, KLON, KLEV, KJK, KNSTEP, PAIRD, PCR2, PCR3, PBUDRJ, PBUDRR ) 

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
USE YOMLUN   , ONLY : NULOUT, NULERR 
USE YOM_YGFL , ONLY : NCHEM, YCHEM
USE TM5_CHEM_MODULE , ONLY : NREAC, NPHOTO, IOH, IO3, NRR, NRJ, &
 & N_O3_PROD_LOSS, O3_PROD_LOSS, O3_TRACE_STORE 

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON, KLEV, KJK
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
              PBUDRJ(JL,KJK,JT)=PBUDRJ(JL,KJK,JT)+ PCR2(JL,JR)*ZFAC  !units kg/kg/s  
            ENDIF
          ENDDO
          ! search for reactions of species JT with OH ...
          DO JR=1_JPIM,NREAC
            IF   ((NRR(JR,1) == JT .AND. NRR(JR,2) == IOH) & 
         &  .OR.  (NRR(JR,2) == JT .AND. NRR(JR,1) == IOH)) THEN
              PBUDRR(JL,KJK,JT)=PBUDRR(JL,KJK,JT)+ PCR3(JL,JR)*ZFAC  !units  kg/kg/s 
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
          PBUDRJ(JL,KJK,JT)=PBUDRJ(JL,KJK,JT)+ PCR3(JL,JR)*ZFAC  !units kg/kg/s 
        ENDDO
      ENDDO
      
      

IF (LHOOK) CALL DR_HOOK('TM5_REACBUD',1,ZHOOK_HANDLE )

END SUBROUTINE TM5_REACBUD

