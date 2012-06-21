 SUBROUTINE GRG_TENDCTM &
 &    (LDSTART, KIDIA  , KFDIA  , KLON  , KLEV , KTRAC, KGRG,  &
 &     PTSTEP ,PDELP,  PRS1, PRSF1, PTP, PTENDGRG, PCEN ,PTENC , & 
 &     PTDIFF,  PTCONV)

!**  GRG_TENDCTM - converts CTM tendecy information to GRG
!**   INTERFACE.
!     ----------
!          *GRG_TENDCTM* IS CALLED FROM *CALLPAR*.

! INPUTS:
! -------
! PTENDGRG (KLON,KLEV,NGRG)   : CTM TENDENCY RATE  OF GRG TRACERS in kg/kg/s 
! PCEN    (KLON,KLEV,KTRAC)    : CONCENTRATION OF TRACERS           (kg/kg)
! PTENC    (KLON,KLEV,KTRAC)   : TOTAL TENDENCY OF CONCENTRATION OF TRACERS BEFORE(kg/kg s-1)
! PTDIFF   (KLON,KLEV,KTRAC)   : TENDENCY OF CONCENTRATION OF TRACERS due to DIFFUSION (kg/kg s-1)
! PTCONV   (KLON,KLEV,KTRAC)   : TENDENCY OF CONCENTRATION OF TRACERS due to CONVECTION(kg/kg s-1)
! PDELP(KLON,KLEV)             : PRESSURE DELTA in PRESSURE UNITES      (Pa)
! PRS1 (KLON,0:KLEV)  : HALF-LEVEL PRESSURE           (Pa)
! PRSF1(KLON,KLEV)             : FULL-LEVEL PRESSURE           (Pa)
! PTP(KLON,KLEV)               : FULL-LEVEL TEMPERATURE (W. DYN.TEND.) (K)
! PTSTEP                       : TIME-STEP LENGTH                   (s)

! OUTPUTS
! -------
! PTENC  (KLON,KLEV,KTRAC)     : TENDENCY OF CONCENTRATION OF TRACERS (kg/kg s-1)
! PTCGRG  (KLON,KTRAC)         : TOTAL COLUMNS OF CTM TRACERS (kg/m2)
!     AUTHOR.
!     -------
!        JOHANNES FLEMMING  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2005-12-10

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RD
USE YOM_YGFL , ONLY : NGRG, NGRG_CPLO4, YGRG 
USE YOMCOUPLO4, ONLY : LCOUPLO4_CTM, LDIFFGRG, LCONVGRG

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KLEV
INTEGER(KIND=JPIM),INTENT(IN) :: KTRAC
INTEGER(KIND=JPIM),INTENT(IN)  :: KGRG(NGRG)

REAL(KIND=JPRB),INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB),INTENT(IN)    :: PDELP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRS1(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)   
REAL(KIND=JPRB),INTENT(IN)    :: PTENDGRG(KLON,KLEV,NGRG_CPLO4)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENC(KLON,KLEV,KTRAC)
REAL(KIND=JPRB),INTENT(IN)    :: PCEN(KLON,KLEV,KTRAC) 
REAL(KIND=JPRB),INTENT(IN)    :: PTDIFF(KLON,KLEV,KTRAC)
REAL(KIND=JPRB),INTENT(IN)    :: PTCONV(KLON,KLEV,KTRAC)

!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: JK, JL, JT, JT1
REAL(KIND=JPRB)    :: ZRHO ! Air density, should be wet air since T-s t virtual
LOGICAL, INTENT(IN) :: LDSTART 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRG_TENDCTM',0,ZHOOK_HANDLE)
! naj for diagnostocs use IGRG=5 concen for IFS diff+conv tendecies 

IF (.NOT. LCOUPLO4_CTM)  THEN
  IF (LHOOK) CALL DR_HOOK('GRG_TENDCTM',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!*       1.     CALCULATE TENDECIES 
!              -------------------
!  currently we assume chemical production and loss only 
!  no rates,  meaning the concentrations itself do not matter

!  air density (as in aer_phy2)
!  PRS1 (KLON,0:KLEV)  : HALF-LEVEL PRESSURE           (Pa)
!  PRSF1(KLON,KLEV)    : FULL-LEVEL PRESSURE           (Pa)
!  PTP(KLON,KLEV)      : FULL-LEVEL TEMPERATURE (W. DYN.TEND.) (K)
!  ZRHO(JL,JK)=PRSF1(JL,JK)/(RD*PTP(JL,JK))

!    ZRHO(JL,JK) = - DELTA p / delta fhi 

IF (LCOUPLO4_CTM) THEN
 JT1=0 
 DO JT=1,NGRG
   DO JK=1,KLEV
     DO JL=KIDIA,KFDIA
!       ZRHO = PRSF1(JL,JK)/(RD*PTP(JL,JK))
        IF (YGRG(JT)%NCOUPLO4 < 1 ) CYCLE 
        JT1=JT1+1
        PTENC(JL,JK,KGRG(JT))  =  PTENC(JL,JK,KGRG(JT)) + &
       &                  (PTENDGRG (JL,JK,JT1))  ! currently the total tendecy is expressed as loss 
!      &                   / ZRHO 
     ENDDO
   ENDDO
 ENDDO

ENDIF

! If Diffusion or Convection is already included in CTM tendency remove IFS contribution

DO JT=1,NGRG
  IF (YGRG(JT)%NCOUPLO4 < 1 ) CYCLE 
  IF (.NOT. LDIFFGRG(JT)) THEN
   DO JK=1,KLEV
     DO JL=KIDIA,KFDIA
       PTENC(JL,JK,KGRG(JT)) = PTENC(JL,JK,KGRG(JT)) - PTDIFF(JL,JK,KGRG(JT))  
    ENDDO
  ENDDO 
 ENDIF
ENDDO

! PPROGRG contains CTM convection tendency 
 DO JT=1,NGRG
 IF (YGRG(JT)%NCOUPLO4 < 1 ) CYCLE 
 IF (.NOT. LCONVGRG(JT)  ) THEN
   DO JK=1,KLEV
     DO JL=KIDIA,KFDIA
      PTENC(JL,JK,KGRG(JT)) = PTENC(JL,JK,KGRG(JT)) - PTCONV (JL,JK,KGRG(JT)) 
     ENDDO
   ENDDO
  ENDIF
 ENDDO

! cut tendencies leading to negative values
 DO JT=1,NGRG
   DO JK=1,KLEV
     DO JL=KIDIA,KFDIA
      PTENC(JL,JK,KGRG(JT)) = MAX(PTENC(JL,JK,KGRG(JT)),(-1.0_JPRB*PCEN(JL,JK,KGRG(JT))/PTSTEP))
     ENDDO
   ENDDO
 ENDDO

IF (LHOOK) CALL DR_HOOK('GRG_TENDCTM',1,ZHOOK_HANDLE )
END SUBROUTINE GRG_TENDCTM 

