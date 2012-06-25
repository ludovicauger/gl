SUBROUTINE CO2CLD &
  & (KLEVS, PAP, PT, PRADOV, KSAT, KPF, KNPF, &
   & PTBOBS, PCLRTEM, &
   & PCT, PFN) 

  Use parkind1, Only : jpim     ,jprb
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


  Use rttov_types, only : &
       & rttov_coef 

  USE MOD_CPARAM, ONLY : &
       & coef 

IMPLICIT NONE

!
!   CALCULATE CLOUD TOP PRESSURE AND EFFECTIVE EMISSIVITY FROM HIRS AND VTPR
!
!   INPUTS:
!     KLEVS= NUMBER OF VERTICAL LEVELS
!     PAP(R)= LEVEL PRESSURE PROFILE (HPA)
!     PT(R)= TEMPERATURE PROFILE 
!     PRADOV (R) = ARCHIVE OF RADIATIVE TRANSFER COMPUTATIONS
!     KPF = INDEX OF PROFILE IN RTTOV ARRAYS
!     KSAT = SATELLITE INDEX (SEE RTTVI)
!     PTBOBS(R)= HIRS BRIGHTNESS TEMPERATURES 1-19
!     PCLRTEM(R) CHANNEL CLEAR BRIGHTNESS TEMPERATURES 
!        MAY COME FROM MODEL GUESS
!        OR FROM SPATIAL ANALYSIS OF THE OBSERVATIONS
!
!   OUTPUTS:
!     PCT (R)  = FINAL CLOUD HEIGHT PRESSURE
!     PFN  (R)  = EFFECTIVE EMISSIVITY (FRACTION)
!
!   WE COULD ALSO HAVE AS OUPUT:
!     KPW   = RATIO OR WINDOW SELECTED (1-5=RATIO'S,  6=WINDOW)
!     KLEV (I)  = PRESSURE OF CLOUD TOP FOR EACH RATIO SOLUTION (1-5),
!             THE LEVEL OF THE WINDOW CLD HGT, & MIN TEMP (TRP) LEVEL
!
!   Note that the input radiation arrays (including the RTTOV coefficients) start from HIRS/VTPR channel #1
!   Since only 5 channels, starting from #4, are actually used, all local arrays correspond to 5 channels only
!
!   Original version from 
!   ---------------------
!   D. P. Wylie and W. P. Menzel, 1999, J. Climate, 12, 170-184.
!
!   MODIFICATIONS
!   -------------
!   F. Chevallier   17/05/2000 : Adaptation to IFS
!   M. HAMRUD          09/2003 : Clean-up
!   F. Chevallier      11/2003 : Further clean-up + adaptation to RTTOV-8
!
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

Integer(Kind=jpim), PARAMETER :: NCHAN  = 4   ! Number of non-window channels
Integer(Kind=jpim), PARAMETER :: NRATIO = 4   ! Number of ratios

!
! Input variables
!
Integer(Kind=jpim) :: KLEVS, KPF, KSAT, KNPF
Real(Kind=jprb) :: PAP(KNPF,KLEVS), PT(KNPF,KLEVS)
Real(Kind=jprb) :: PRADOV(8,KLEVS), PTBOBS(8), PCLRTEM(8)
!
! Output variables
!
Real(Kind=jprb) :: PCT, PFN

!
! Local Variables
!
Integer(Kind=jpim) :: KPW, KLEV(7)
Integer(Kind=jpim) :: ICH(5,2)
Integer(Kind=jpim) :: IRTO(5)
Integer(Kind=jpim) :: JK, ITRP, JLL, IW1, IV1, IC, II, JD, I1, I2, JID, III,ILL
Integer(Kind=jpim) :: IL,IE
Integer(Kind=jpim) :: INS
Integer(Kind=jpim) :: IMS
!
! Local versions of input radiative quantities (VTPR channel #7 interpolated)
Real(Kind=jprb) :: ZRADOV(5,KLEVS), ZTBOBS(5), ZCLRTEM(5)
!
Real(Kind=jprb) :: ZRA(KLEVS,5),ZROBS(5),ZRCLR(5)
Real(Kind=jprb) :: ZAMO(5),ZTERMS(5)
Real(Kind=jprb) :: ZDELR(5), ZWIN
Real(Kind=jprb) :: ZTMIN, ZTW, ZDELTM, ZXF, ZTEMIN, ZRATIO
Real(Kind=jprb) :: ZTOP, ZBOT, ZRCLD, ZFM, ZFM2, ZFM1, ZFMSAV
Real(Kind=jprb) :: ZT_EFFECTIVE
Real(Kind=jprb) :: ZTBRADOV(KLEVS)

TYPE( rttov_coef ),pointer :: coef_pointer
REAL(KIND=JPRB) :: ZHOOK_HANDLE

DATA ICH/ 4,5,5,6,7,5,6,7,7,8/

!----------------------------------

IF (LHOOK) CALL DR_HOOK('CO2CLD',0,ZHOOK_HANDLE)
coef_pointer => coef(KSAT)%coef

!
! ONLY 5 CHANNELS OUT OF 8 ARE ACTUALLY USED
!

ZTBOBS(1:5)   = PTBOBS(4:8)
ZCLRTEM(1:5)  = PCLRTEM(4:8)
ZRADOV(1:5,:) = PRADOV(4:8,:)
!
! CALCULATE RADIANCES
!
DO II = 1,NCHAN+1
  IC = II + 3
  ZT_EFFECTIVE = coef_pointer%ff_bco(IC) + coef_pointer%ff_bcs(IC) * ZTBOBS(II)
  ZROBS(II)    = coef_pointer%planck1(IC) / ( Exp( coef_pointer%planck2(IC)/ZT_EFFECTIVE ) - 1.0 )
  ZT_EFFECTIVE = coef_pointer%ff_bco(IC) + coef_pointer%ff_bcs(IC) * ZCLRTEM(II)
  ZRCLR(II)    = coef_pointer%planck1(IC) / ( Exp( coef_pointer%planck2(IC)/ZT_EFFECTIVE ) - 1.0 )
ENDDO

!
! COMPUTE DUMMY HIRS CHANNEL #7 FOR VTPR
!

IF ( coef_pointer %id_inst == 7 .OR. coef_pointer %id_inst == 8) THEN

  ZROBS(4)     = (ZROBS(3) + ZROBS(5)) * 0.5_JPRB
  ZT_EFFECTIVE = coef_pointer %planck2(8) / Log( 1+coef_pointer %planck1(8)/ ZROBS(4) )
  ZTBOBS(4)    = ( ZT_EFFECTIVE - coef_pointer %ff_bco(8) ) / coef_pointer %ff_bcs(8)

  ZRCLR(4)     = (ZRCLR(3) + ZRCLR(5)) * 0.5_JPRB
  ZT_EFFECTIVE = coef_pointer %planck2(8) / Log( 1+coef_pointer %planck1(8)/ ZRCLR(4) )
  ZCLRTEM(4)   = ( ZT_EFFECTIVE - coef_pointer %ff_bco(8) ) / coef_pointer %ff_bcs(8)

  ZRADOV(4,:) = (ZRADOV(3,:) + ZRADOV(5,:)) * 0.5_JPRB

ENDIF

!
! COMPUTE TBS FOR ZRADOV IN WINDOW CHANNEL
!
DO ILL = 1, KLEVS
  ZT_EFFECTIVE = coef_pointer %planck2(8) / Log( 1+coef_pointer %planck1(8)/ ZRADOV(5,ILL) )
  ZTBRADOV(ILL) = ( ZT_EFFECTIVE - coef_pointer %ff_bco(8) ) / coef_pointer %ff_bcs(8)
ENDDO

!
! SET DEFAULT HEIGHT TO WINDOW, CLR-OBS RAD TO MISSING, & LEV TO SFC
!
KPW=6
IMS=KLEVS
KLEV(1:6) = KLEVS
ZDELR(1:5) = 1.E+06_JPRB

!
! FIND THE LEVEL OF COLDEST TEMP (TROPOPAUSE)
!
ZTMIN=360.0_JPRB
ITRP=20
DO JLL=1,KLEVS
  IF (PAP(KPF,JLL).LT. 35._JPRB .OR. PAP(KPF,JLL) .GT. 500._JPRB) CYCLE
  IF(PT(KPF,JLL).GT.ZTMIN) CYCLE
  ZTMIN=PT(KPF,JLL)
  ITRP=JLL
ENDDO
!
KLEV(7)=ITRP

!
! CALCULATE INFRARED WINDOW CLOUD HEIGHT
!
PFN=1.
ZTW=ZTBOBS(5)
KLEV(6)=ITRP
DO JLL=ITRP,KLEVS
  IF(ZTBRADOV(JLL).GE.ZTW) CYCLE
  KLEV(6)=JLL
ENDDO
IMS=KLEV(6)
ZWIN=PAP(KPF,IMS)
!     IW1 IS USED FOR ELIMINATING CO2 SOLUTIONS BELOW THE WINDOW
IW1=KLEV(6)

!
! CALC WINDOW TO NEAREST MB
!
IV1=KLEV(6)+1
IF(IV1.LE.KLEVS) THEN
! Test case where ZTW > ZTBRADOV(ITRP)
  IF(ZTW.GT.ZTBRADOV(KLEV(6))) THEN
    ZDELTM=(ZTBRADOV(IV1)-ZTBRADOV(KLEV(6)))
    IF(ABS(ZDELTM) .GT. 0.1_JPRB) THEN
      ZXF=(ZTW-ZTBRADOV(KLEV(6)))/ZDELTM
      ZWIN=ZXF*(PAP(KPF,IV1)-PAP(KPF,KLEV(6))) + PAP(KPF,KLEV(6))
    ENDIF
  ENDIF
ENDIF
PCT=ZWIN

!
! MOVE DOWN ONE LEVEL IF WINDOW TEMP IS CLOSER TO LOWER LEVEL
!
IF (KLEV(6).LT.KLEVS) THEN
  IF(ABS(ZTW-ZTBRADOV(KLEV(6))).GT.ABS(ZTBRADOV(KLEV(6)+1)-ZTW)) THEN
    KLEV(6)=KLEV(6)+1
    IMS=KLEV(6)
  ENDIF
ENDIF

!
! RTE CALCULATIONS FOR CO2 HEIGHTS
!
DO JK=1,NCHAN+1
!  ZDELR IS CLDY-CLR RADIANCE.  
  ZDELR(JK)=ZROBS(JK)-ZRCLR(JK)
!  CALC. INTEGRALS
  ZRA(:,JK) = 0._JPRB
  DO JLL= 1,KLEVS-1
    ZRA(JLL,JK) = ZRADOV(JK,JLL) - ZRADOV(JK,KLEVS)
  ENDDO
ENDDO

!
! IF CLOUD SIGNAL IN WINDOW IS BELOW NOISE DETECTION, THEN SET CLEAR
!
ZTOP=ZDELR(5)

IF(ZTOP.GT.-1.0_JPRB) THEN

  PFN=0.
  IMS=KLEVS
  KPW=6
  PCT=1000.0_JPRB
  ZWIN=1000.0_JPRB

ELSE

!
! CALCULATE CLOUD TOP PRESSURE FOR EACH RATIO
!
  DO JID=1,NRATIO
    ZFMSAV=1000._JPRB
    IRTO(JID)=0
    I1=ICH(JID,1)-3
    I2=ICH(JID,2)-3
    IF(ZDELR(I1).GT.-1.0) CYCLE
    IF(ZDELR(I2).GT.-1.0) CYCLE
    DO JLL=IW1,ITRP,-1
      ZFM1=ZDELR(I1)*ZRA(JLL,I2)
      ZFM2=ZDELR(I2)*ZRA(JLL,I1)
      ZFM=ABS(ZFM1-ZFM2)
      IF(ZFM.GT.ZFMSAV) CYCLE
      ZFMSAV=ZFM
      KLEV(JID)=JLL
    ENDDO
    IF(ZFMSAV.LT.1000._JPRB) IRTO(JID)=1
    !     ELIMINATE SOLUTIONS 1 LEVEL FROM THE WINDOW
    IF(KLEV(JID).GE.IW1) IRTO(JID)=0
  ENDDO
!
! CALCULATE CLOUD AMOUNT FOR EACH RATIO
!
  DO JID=1,NRATIO
    ILL=KLEV(JID)
    ZAMO(JID)=0._JPRB
    IF(IRTO(JID).EQ.0) CYCLE
    !initial version : 
    !  use atmospheric temperature (neglect atmosphere absorption)
    !alternate version : use RTTOV computation
    ZRCLD=ZRADOV(5,ILL)
    ZBOT=ZRCLD-ZRCLR(5)
    IF(ABS(ZBOT).LT.0.1_JPRB) CYCLE
    ZRATIO=ZTOP/ZBOT
    IF(ZRATIO.LT.1.2_JPRB) ZAMO(JID)=ZRATIO
  ENDDO

!
! SELECT THE MOST APPROPRIATE CLOUD TOP PRESSURE FROM RATIOS
!
!  FIND THE ERROR FOR THE HEIGHT FROM EACH RATIO
  DO JID=1,NRATIO
    IF(IRTO(JID).EQ.0) CYCLE
    ZTERMS(JID)=1000000._JPRB
!   IS THE CLOUD AMOUNT REALISTIC ??
    IF(ZAMO(JID).LT.0.01_JPRB) CYCLE
    ILL=KLEV(JID)
!   IS THE HEIGHT REALISTIC ??
    IF(PAP(KPF,ILL).LT.10._JPRB) CYCLE
    ZTERMS(JID)=0._JPRB
    DO JD=1,NCHAN
      ZTERMS(JID)=ZTERMS(JID)+(ZROBS(JD)-ZRCLR(JD)-ZAMO(JID)*ZRA(ILL,JD)) **2
    ENDDO
  ENDDO

!
! FIND THE HEIGHT THAT SATISFIES THE RADIATIVE TRANSFER THE BEST
!
  ZTEMIN=999999._JPRB
  DO JID=1,NRATIO
    IF(IRTO(JID).EQ.0) CYCLE
    IF(ZAMO(JID).LT.0.01_JPRB) CYCLE
    IF(ZTERMS(JID).GE.ZTEMIN) CYCLE
    ZTEMIN=ZTERMS(JID)
    IMS=KLEV(JID)
    PFN=ZAMO(JID)
    PCT=PAP(KPF,IMS)
!     LIMIT CLOUD AMOUNT TO 100%
    IF(PFN.GT.1.0_JPRB) PFN=1.0_JPRB
    KPW=JID
  ENDDO

!
! SET HEIGHT TO WINDOW IF CO2 HGT LOWER THAN WINDOW HGT
!
  IF(PCT.GT.ZWIN) THEN
    PCT=ZWIN
    IMS=KLEV(6)
    KPW=6
    PFN=1._JPRB
  ENDIF

!
! SET HEIGHT TO WINDOW IF PCT>700 AND CLOUD AMOUNT <0.96
!
  IF(PCT.GT.700._JPRB .AND. PFN.LE.0.95_JPRB) THEN
    PCT=ZWIN
    IMS=KLEV(6)
    KPW=6
    PFN=1._JPRB
  ENDIF
!

ENDIF   ! IF(ZTOP.GT.-1.0_JPRB) 

IF (LHOOK) CALL DR_HOOK('CO2CLD',1,ZHOOK_HANDLE)
 END SUBROUTINE CO2CLD
