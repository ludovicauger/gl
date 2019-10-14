SUBROUTINE BASCOETM5_CHEM_INI(YGFL)

!**   DESCRIPTION 
!     ----------
!
!   TM5 and BASCOE routines for IFS chemistry: Checking tracer indices,
!      and initialization of 
!      - chem-rates lookup-table
!      - photolysis lookup-table
!      - stratospheric boundary conditions for CH4
!      - stratospheric HNO3 BC  
!      - preparation of computation of heterogeneous rates for n2o5 (outdated).
!
!
!**   INTERFACE.
!     ----------
!          *BASCOETM5_CHEM_INI* IS CALLED FROM *CHEM_INIT*.

! INPUTS: none
! -------
!
! OUTPUTS: none
! -------
!
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-10
!        Inclusion of BASCOE : 2013-04-26



USE YOM_YGFL , ONLY : TYPE_GFLD
USE PARKIND1  ,ONLY : JPIM, JPRM, JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK



IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

!INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KLEV


! * LOCAL 
TYPE(TYPE_GFLD),INTENT(INOUT)   :: YGFL
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

! chemistry scheme name - this will later also come from external input

IF (LHOOK) CALL DR_HOOK('BASCOETM5_CHEM_INI',0,ZHOOK_HANDLE )

! Some checking
 CALL TRACER_IDX_CHECK_BASCOETM5(YGFL)
 
  ! ----------------------------------------------------
  ! Tropospheric chemistry
  ! ----------------------------------------------------
 
  ! Prepare / READ in photolysis table
 CALL PHOTOLYSIS_INI

 ! initialize table needed for budget evaluation
 CALL BASCOETM5_INI_BUDGET(YGFL)

 ! Calculate look up tables rate constants/henry coefficients:
 CALL BASCOETM5_RATES

 ! climatological stratospheric boundary conditions for HNO3 and CH4
 ! No longer needed ! 
 ! CALL BOUNDARY_HNO3
 ! CALL BOUNDARY_CH4STRAT

  ! ----------------------------------------------------
  ! Stratospheric chemistry
  ! ----------------------------------------------------
 
  ! Prepare / read in photolysis table
 CALL BASCOE_J_TABLES_READ

  ! Prepare strat. aerosol particle size distribution 
 CALL BASCOE_SETBIN
 
 ! SAGE initialization
 CALL BASCOE_SAGE_INIT

 ! Tropopause pressure level initialization
 CALL BASCOE_TROPOPAUSE_INIT



IF (LHOOK) CALL DR_HOOK('BASCOETM5_CHEM_INI',1,ZHOOK_HANDLE )

CONTAINS

!       CHeck correct tracer indices
!       -----------------------------------------------------------
SUBROUTINE TRACER_IDX_CHECK_BASCOETM5(YGFL)


USE BASCOETM5_MODULE    , ONLY : &
 & IO3,  IH2O2,  ICH4, ICO, INO3_A,IPSC, IPB210,  &
 &  IHNO3,  ICH3O2H,  ICH2O,  IPAR, IETH, IOLE, IALD2,  IPAN, &
 &  IROOH,  IORGNTR,  IISOP,  ISO2, IDMS, INH3, ISO4, INH4, &
 &  IMSA, IMGLY , IO3S, IRN222, INO,  IHO2, ICH3O2,&
 &  ICH3, ICH3O, IHCO, &
 &  IOH,  INO2, INO3, IN2O5,  IHO2NO2,  IC2O3,  IROR, IRXPAR,&
 &  IXO2, IXO2N,  INH2, ICH3OH,IHCOOH,IMCOOH,IC2H6, &
 &  IETHOH,IC3H8,IC3H6,ITERP,IISPD,IACET,IACO2,IHYPROPO2,IIC3H7O2, &
 &  IN2O ,IH2O ,IOCLO ,IHCL ,ICLONO2 ,IHOCL , &
 &  ICL2 ,IHBR ,IBRONO2,ICL2O2,IHOBR,IBRCL ,ICFC11 ,ICFC12 ,&
 &  ICFC113 ,ICFC114 ,ICFC115 ,&
 &  ICCL4 ,ICLNO2 ,ICH3CCL3 ,ICH3CL ,IHCFC22 ,ICH3BR ,IHF ,IHA1301 ,&
 &  IHA1211 ,ICHBR3 ,ICLOO ,IO ,IO1D ,IN ,ICLO ,ICL ,&
 &  IBR ,IBRO ,IH ,IH2 ,ICO2 ,IBR2, ICH2BR2, ISTRATAER 
 
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM  , JPRB
USE YOM_YGFL           , ONLY : TYPE_GFLD
USE YOMHOOK            ,ONLY  : LHOOK,   DR_HOOK
IMPLICIT NONE

! Local parameters

! * counters
TYPE(TYPE_GFLD),INTENT(INOUT):: YGFL
INTEGER(KIND=JPIM) :: JL
LOGICAL            :: LLFOUND
REAL(KIND=JPRB)                :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRACER_IDX_CHECK_BASCOETM5',0,ZHOOK_HANDLE )

ASSOCIATE(NCHEM=>YGFL%NCHEM, YCHEM=>YGFL%YCHEM)
   DO JL = 1,NCHEM  
      LLFOUND = .FALSE.
     SELECT CASE ( TRIM( YCHEM(JL)%CNAME ) ) 
! Tracers mainly of interest in troposphere:
       CASE ('O3')    ; LLFOUND = ( IO3 == JL )
       CASE ('H2O2')  ; LLFOUND = (IH2O2 == JL ) 
       CASE ('CH4')   ; LLFOUND = (ICH4 == JL )
       CASE ('CO')    ; LLFOUND = (ICO == JL )
       CASE ('HNO3')  ; LLFOUND = (IHNO3 == JL )
       CASE ('CH3OOH'); LLFOUND = (ICH3O2H == JL )
       CASE ('CH2O')  ; LLFOUND = (ICH2O == JL )
       CASE ('PAR')   ; LLFOUND = (IPAR == JL )
       CASE ('ETH','C2H4')   ; LLFOUND = (IETH == JL )
       CASE ('OLE')   ; LLFOUND = (IOLE == JL )
       CASE ('ALD2')  ; LLFOUND = (IALD2 == JL)
       CASE ('PAN')   ; LLFOUND = (IPAN == JL )
       CASE ('ROOH')  ; LLFOUND = (IROOH == JL)
       CASE ('ORGNTR','ONIT'); LLFOUND = (IORGNTR == JL )
       CASE ('ISOP','C5H8')  ; LLFOUND = (IISOP == JL )
       CASE ('SO2')   ; LLFOUND = (ISO2 == JL )
       CASE ('DMS')   ; LLFOUND = (IDMS == JL )
       CASE ('NH3')   ; LLFOUND = (INH3 == JL )
       CASE ('SO4')   ; LLFOUND = (ISO4 == JL )
       CASE ('NH4')   ; LLFOUND = (INH4 == JL )
       CASE ('MSA')   ; LLFOUND = (IMSA == JL )
       CASE ('MGLY','CH3COCHO')  ; LLFOUND = (IMGLY == JL )
       CASE ('O3S')   ; LLFOUND = (IO3S == JL )
       CASE ('Rn')    ; LLFOUND = (IRN222 == JL )
       CASE ('Pb')    ; LLFOUND = (IPB210 == JL )
       CASE ('NO')    ; LLFOUND = (INO == JL )
       CASE ('HO2')   ; LLFOUND = (IHO2 == JL )
       CASE ('CH3O2') ; LLFOUND = (ICH3O2 == JL )
       CASE ('OH')    ; LLFOUND = (IOH == JL )
       CASE ('NO2')   ; LLFOUND = (INO2 == JL )
       CASE ('NO3')   ; LLFOUND = (INO3 == JL )
       CASE ('N2O5')  ; LLFOUND = (IN2O5 == JL )
       CASE ('HNO4','HO2NO2')  ; LLFOUND = (IHO2NO2 == JL )
       CASE ('C2O3')  ; LLFOUND = (IC2O3 == JL )
       CASE ('ROR')   ; LLFOUND = (IROR == JL )
       CASE ('RXPAR') ; LLFOUND = (IRXPAR == JL )
       CASE ('XO2')   ; LLFOUND = (IXO2 == JL )
       CASE ('XO2N')  ; LLFOUND = (IXO2N == JL )
       CASE ('NH2')   ; LLFOUND = (INH2 == JL )
       CASE ('PSC')   ; LLFOUND = (IPSC == JL )
       CASE ('CH3OH')   ; LLFOUND = (ICH3OH == JL )
       CASE ('HCOOH')   ; LLFOUND = (IHCOOH == JL )
       CASE ('MCOOH')   ; LLFOUND = (IMCOOH == JL )
       CASE ('C2H6')   ; LLFOUND = (IC2H6 == JL )
       CASE ('ETHOH','C2H5OH')   ; LLFOUND = (IETHOH == JL )
       CASE ('C3H8')   ; LLFOUND = (IC3H8 == JL )
       CASE ('C3H6')   ; LLFOUND = (IC3H6 == JL )
       CASE ('TERP','C10H16')   ; LLFOUND = (ITERP == JL )
       CASE ('ISPD')   ; LLFOUND = (IISPD == JL )
       CASE ('NO3_A')  ; LLFOUND = (INO3_A == JL )
       CASE ('ACET','CH3COCH3')    ; LLFOUND = (IACET == JL )
       CASE ('ACO2')     ; LLFOUND = (IACO2 == JL )
       CASE ('HYPROPO2') ; LLFOUND = (IHYPROPO2 == JL )
       CASE ('IC3H7O2')  ; LLFOUND = (IIC3H7O2 == JL )
! Tracers mainly of interest in stratosphere:
       CASE ('CH3')   ; LLFOUND = (ICH3 == JL )
       CASE ('CH3O')   ; LLFOUND = (ICH3O == JL )
       CASE ('HCO')   ; LLFOUND = (IHCO == JL )
       CASE ('N2O')   ; LLFOUND = (IN2O == JL )
       CASE ('H2O')   ; LLFOUND = (IH2O == JL )
       CASE ('OCLO')  ; LLFOUND = (IOCLO == JL )
       CASE ('HCL')   ; LLFOUND = (IHCL == JL )
       CASE ('CLONO2'); LLFOUND = (ICLONO2 == JL )
       CASE ('HOCL')  ; LLFOUND = (IHOCL == JL )
       CASE ('CL2')   ; LLFOUND = (ICL2 == JL )
       CASE ('HBR')   ; LLFOUND = (IHBR == JL )
       CASE ('BRONO2'); LLFOUND = (IBRONO2 == JL )
       CASE ('CL2O2') ; LLFOUND = (ICL2O2 == JL )
       CASE ('HOBR')  ; LLFOUND = (IHOBR == JL )
       CASE ('BRCL')  ; LLFOUND = (IBRCL == JL )
       CASE ('CFC11') ; LLFOUND = (ICFC11 == JL )
       CASE ('CFC12') ; LLFOUND = (ICFC12 == JL )
       CASE ('CFC113'); LLFOUND = (ICFC113 == JL )
       CASE ('CFC114'); LLFOUND = (ICFC114 == JL )
       CASE ('CFC115'); LLFOUND = (ICFC115 == JL )
       CASE ('CCL4')  ; LLFOUND = (ICCL4 == JL )
       CASE ('CLNO2') ; LLFOUND = (ICLNO2 == JL )
       CASE ('CH3CCL3'); LLFOUND = (ICH3CCL3 == JL )
       CASE ('CH3CL') ; LLFOUND = (ICH3CL == JL )
       CASE ('HCFC22'); LLFOUND = (IHCFC22 == JL )
       CASE ('CH3BR') ; LLFOUND = (ICH3BR == JL )
       CASE ('HF')    ; LLFOUND = (IHF == JL )
       CASE ('HA1301'); LLFOUND = (IHA1301 == JL )
       CASE ('HA1211'); LLFOUND = (IHA1211 == JL )
       CASE ('CHBR3') ; LLFOUND = (ICHBR3 == JL )
       CASE ('CLOO')  ; LLFOUND = (ICLOO == JL )
       CASE ('O')     ; LLFOUND = (IO == JL )
       CASE ('O1D')   ; LLFOUND = (IO1D == JL )
       CASE ('N')     ; LLFOUND = (IN == JL )
       CASE ('CLO')   ; LLFOUND = (ICLO == JL )
       CASE ('CL')    ; LLFOUND = (ICL == JL )
       CASE ('BR')    ; LLFOUND = (IBR == JL )
       CASE ('BRO')   ; LLFOUND = (IBRO == JL )
       CASE ('H')     ; LLFOUND = (IH == JL )
       CASE ('H2')    ; LLFOUND = (IH2 == JL )
       CASE ('CO2')   ; LLFOUND = (ICO2 == JL )
       CASE ('BR2')   ; LLFOUND = (IBR2 == JL )
       CASE ('CH2BR2'); LLFOUND = (ICH2BR2 == JL )
       CASE ('STRATAER')   ; LLFOUND = (ISTRATAER == JL )
! Additional tracers
       CASE ('NOXA')     ; LLFOUND = .TRUE. 
       CASE ('CO_A_50')  ; LLFOUND = .TRUE. 
       CASE ('CO_A_25')  ; LLFOUND = .TRUE. 
       CASE ('PM10')     ; LLFOUND = .TRUE. 
       CASE ('PM25')     ; LLFOUND = .TRUE. 
       CASE DEFAULT
         WRITE(NULOUT,*) 'ERROR bascoetm5_chem_ini: no matching tracer name for '//TRIM(YCHEM(JL)%CNAME)
         CALL ABOR1('bascoetm5_chem_ini: No matching tracer name available')
     END SELECT
 
     IF (.NOT. LLFOUND ) THEN 
       WRITE(NULOUT,*) 'ERROR bascoetm5_chem_ini: Wrong tracer index or status for  '//TRIM(YCHEM(JL)%CNAME)
       CALL ABOR1('bascoetm5_chem_ini: wrong tracer index tracer name')
     ENDIF   
  ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRACER_IDX_CHECK_BASCOETM5',1,ZHOOK_HANDLE )
 END SUBROUTINE TRACER_IDX_CHECK_BASCOETM5


!       Initialize new photolysis routine
!       -----------------------------------------------------------
SUBROUTINE PHOTOLYSIS_INI
USE TM5_PHOTOLYSIS_NEW , ONLY : WAVE_FULL, DWAVE_FULL, WAVE, DWAVE, MAXWAV,  &
     &   NWAV_NO2,NWAV_CO,NWAV_HNO3,NWAV_O3,NWAV_PAN,NWAV_H2O2,NWAV_N2O5,NWAV_CH2O,&
     &   NWAV_NO3,NWAV_ACET, &
     &   CS_RAY, PHI0, RD, FLUX, NTEMP_MAX, &
     &   XS_O3_LOOK,XS_HNO3_LOOK,XS_PAN_LOOK,QY_O3_LOOK,XS_H2O2_LOOK, &
     &   XS_N2O5_LOOK,XS_NO2_LOOK,QY_NO2_LOOK,QY_CO_LOOK,XS_NO3_LOOK, XS_CH2O_LOOK, &
     &   A1_ACET,A2_ACET,A3_ACET,A4_ACET, &
     &   SCA,ABS_EFF, GFAC, EXT , PN_REF 
  
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! Local parameters
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77
INTEGER(KIND=JPIM)             :: IK, IWAV, JL
REAL(KIND=JPRB)                :: ZWL,ZX
LOGICAL                        :: LLFILEOK
REAL(KIND=JPRB)                :: ZHOOK_HANDLE

!TM5 photolysis info file
CHARACTER(LEN=27) :: CL_TM5_PHOTO_LOOKUP='tropo_look_up_cbmhybrid.dat'
!TM5 extraterrestrial flux:
CHARACTER(LEN=21) :: CL_TM5_EXTRATERRESTRIAL='OMI.data.extraterrest'
!TM5 aerosol:
CHARACTER(LEN=18) :: CL_TM5_AEROSOL='aerosol_reduce.dat'
#include "abor1.intfb.h"


IF (LHOOK) CALL DR_HOOK('PHOTOLYSIS_INI',0,ZHOOK_HANDLE )

DO IK=1,13 
  WAVE_FULL(IK)=1._JPRB/(56250._JPRB-500._JPRB*IK) 
ENDDO 
          
DO IK=14,45 
 WAVE_FULL(IK)=1._JPRB/(49750._JPRB-(IK-13)*500._JPRB) 
ENDDO 

DO IK=46,68 
  WAVE_FULL(IK)=(266._JPRB+(IK-13))*1.E-7_JPRB
ENDDO 

DO IK=69,71 
  WAVE_FULL(IK)=(320.5_JPRB+2.*(IK-68))*1.E-7_JPRB 
ENDDO 
DO IK=72,176 
  WAVE_FULL(IK)=(325._JPRB+5._JPRB*(IK-71))*1.E-7_JPRB 
ENDDO 
   
DO IK=2,MAXWAV-1 
   DWAVE_FULL(IK)=0.5_JPRB*(WAVE_FULL(IK+1)-WAVE_FULL(IK-1))
ENDDO                 
DWAVE_FULL(1)    = DWAVE_FULL(2) 
DWAVE_FULL(MAXWAV) = DWAVE_FULL(MAXWAV-1) 
! select a subset from the full spctral grid to remove the first band      
WAVE=WAVE_FULL(14:135)
DWAVE=DWAVE_FULL(14:135)


!---------------------------------------------------------------------  
!     Rayleigh scattering cross sections                                
!     emp. formula of Nicolet   plan. space sci.32, 1467f (1984)        
!---------------------------------------------------------------------  
                                                                        
DO  IK=1,MAXWAV           
  ZWL=WAVE(IK)*1.E4_JPRB      
  ZX=0.389*ZWL+0.09426_JPRB/ZWL-0.3228_JPRB      
  CS_RAY(IK)=4.02E-28_JPRB/ZWL**(4._JPRB+ZX)     
ENDDO

!---------------------------------------------------------------------
!        QUANTUM YIELD OF METHYGLYOXAL S. KOCH and G. K. MOORTGAT       
!        J Phys Chem, 102, 9142-9153, 1998.
!
! JEW: the qy_ch3cocho array has been reduced to 52 bins to represent the pressure.
!      dep. spectral bins ONLY !!   
!---------------------------------------------------------------------

! Calculate co-efficients for METHYGLYOXAL qy outside loop
PHI0 = 1. 
RD = 0.      

! for wave < 380nm qy is essentially = 1.0.
DO IK = 1,39
  IF(IK<32) THEN
     PHI0(IK) = 1
  ELSEIF(IK>=32) THEN
     PHI0(IK) = 8.15E-9_JPRB * EXP(7131._JPRB/WAVE(IK+37_JPIM)*1.E-7_JPRB)
  ENDIF
  RD(IK)   = 7.34E-9_JPRB * EXP(8793._JPRB/WAVE(IK+37_JPIM)*1.E-7_JPRB)
ENDDO  
      
DO IK = 40,52
  PHI0(IK) = 3.63E-7_JPRB * EXP(5693._JPRB/WAVE(IK+37_JPIM)*1.E-7_JPRB) 
  RD(IK)   = 1.93E4_JPRB*EXP(-5639._JPRB/WAVE(IK+37_JPIM)*1.E-7_JPRB)
ENDDO  
   
!--------------------------------------------------------------         
!    Read and store temperature dependent cross-section values
!--------------------------------------------------------------         
LLFILEOK=.FALSE.
INQUIRE(FILE=TRIM(CL_TM5_PHOTO_LOOKUP),EXIST=LLFILEOK )
IF(.NOT. LLFILEOK)THEN
  WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(CL_TM5_PHOTO_LOOKUP)
  CALL ABOR1('tm5_chem_ini: photo inputfile does not exist.')
ELSE
  WRITE(NULOUT,*) 'INFO tm5_chem_ini: Opening TM5 file '//TRIM(CL_TM5_PHOTO_LOOKUP) 
  OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(CL_TM5_PHOTO_LOOKUP))          

READ(IUTMP,*)
READ(IUTMP,*)  
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*) (XS_O3_LOOK(IWAV,IK),IWAV=1,MAXWAV)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*) (XS_NO2_LOOK(IWAV,IK),IWAV=1,NWAV_NO2)
ENDDO 
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*) (XS_HNO3_LOOK(IWAV,IK),IWAV=1,NWAV_HNO3)
ENDDO 
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*) (XS_H2O2_LOOK(IWAV,IK),IWAV=1,NWAV_H2O2)
ENDDO 
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
 READ(IUTMP,*) (XS_N2O5_LOOK(IWAV,IK),IWAV=1,NWAV_N2O5)
ENDDO 
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
 READ(IUTMP,*) (XS_CH2O_LOOK(IWAV,IK),IWAV=1,NWAV_CH2O)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
 READ(IUTMP,*) (XS_PAN_LOOK(IWAV,IK),IWAV=1,NWAV_PAN)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
 READ(IUTMP,*) (XS_NO3_LOOK(IWAV,IK),IWAV=1,NWAV_NO3)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
 READ(IUTMP,*) (QY_O3_LOOK(IWAV,IK),IWAV=1,NWAV_O3)
ENDDO 
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(QY_NO2_LOOK(IWAV,IK),IWAV=1,NWAV_NO2)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(QY_CO_LOOK(IWAV,IK),IWAV=1,NWAV_CO)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(A1_ACET(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(A2_ACET(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(A3_ACET(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(A4_ACET(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO      
CLOSE(IUTMP)
 
ENDIF
      
! put constants in correct units
!VH 29-10-2014 No longer needed with new acetone table input (acet_V2)

! a1_acet=a1_acet*1e-18_JPRB
! a2_acet=a2_acet*1e-17_JPRB
! a4_acet=a4_acet*1e-15_JPRB      

!--------------------------------------------------------------         
!    Read and store temperature dependent cross-section values
!    
!----- extraterrestrial flux from input file ------------------
LLFILEOK=.FALSE.
INQUIRE(FILE=TRIM(CL_TM5_EXTRATERRESTRIAL),EXIST=LLFILEOK )
IF(.NOT. LLFILEOK)THEN
  WRITE(NULOUT,*) 'ERROR bascoectm5_chem_ini: Cannot read TM5 file '//TRIM(CL_TM5_EXTRATERRESTRIAL)
  CALL ABOR1('tm5_chem_ini: extraterrestrial inputfile does not exist.')
ELSE
  WRITE(NULOUT,*) 'INFO bascoetm5_chem_ini: Opening TM5 file '//TRIM(CL_TM5_EXTRATERRESTRIAL) 
  OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(CL_TM5_EXTRATERRESTRIAL))          
  READ(IUTMP,*)            
  READ(IUTMP,*) FLUX
  CLOSE(IUTMP)
ENDIF

      
!************************************************************************** 
!     aerosol data from: "Models for Aerosols of the Lower Atmosphere   
!     and the Effects of Humidity Variations on their Optical Properties
!     E. P. Shettle and R. W. Fenn (1979), Environmental Research Paper 
!     No. 676        
!************************************************************************** 
LLFILEOK=.FALSE.
INQUIRE(FILE=TRIM(CL_TM5_AEROSOL),EXIST=LLFILEOK )
IF(.NOT. LLFILEOK)THEN
  WRITE(NULOUT,*) 'ERROR bascoetm5_chem_ini: Cannot read TM5 file '//TRIM(CL_TM5_AEROSOL)
  CALL ABOR1('tm5_chem_ini: aerosol inputfile does not exist.')
ELSE
  WRITE(NULOUT,*) 'INFO bascoetm5_chem_ini: Opening TM5 file '//TRIM(CL_TM5_AEROSOL) 
  OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(CL_TM5_AEROSOL))          
  DO JL = 1,4
    READ(IUTMP,*)
    DO IK = 1,8
      READ(IUTMP,*)
      READ(IUTMP,'(6(1X,F7.5))')(EXT(IWAV,IK,JL),IWAV=1,MAXWAV) 
      READ(IUTMP,'(6(1X,F7.5))')(ABS_EFF(IWAV,IK,JL),IWAV=1,MAXWAV)
      READ(IUTMP,'(6(1X,F7.5))')(GFAC(IWAV,IK,JL),IWAV=1,MAXWAV)
      DO IWAV=1,MAXWAV
        SCA(IWAV,IK,JL) = EXT(IWAV,IK,JL) - ABS_EFF(IWAV,IK,JL)
      ENDDO
    ENDDO
  ENDDO
  CLOSE(IUTMP) 

  DO IWAV=1,MAXWAV
    DO IK=1,8
      DO JL=1,4
        SCA(IWAV,IK,JL) = SCA(IWAV,IK,JL)/PN_REF(JL)*1.E-5_JPRB
        ABS_EFF(IWAV,IK,JL) = ABS_EFF(IWAV,IK,JL)/PN_REF(JL)*1.E-5_JPRB
      ENDDO 
    ENDDO 
  ENDDO      

ENDIF  

!VH - file format(6(1X,F7.5))

WRITE(NULOUT,*) 'INFO tm5_chem_ini: Finished reading TM5 photolysis input files ' 


IF (LHOOK) CALL DR_HOOK('PHOTOLYSIS_INI',1,ZHOOK_HANDLE )


END SUBROUTINE PHOTOLYSIS_INI




SUBROUTINE BASCOETM5_INI_BUDGET(YGFL)

!**   DESCRIPTION 
!     ----------
!
!    routine for initializing the chemical budget information table for trop. chem.
!
!
!
!**   INTERFACE.
!     ----------
!          *BASCOETM5_INI_BUDGET* IS CALLED FROM *BASCOETM5_CHEM_INI*.
!
USE TM5_CHEM_MODULE    , ONLY : NRR, NRJ, NREAC

USE BASCOETM5_MODULE    , ONLY : IACID,IAIR,IH2O, &
 &  IO3,  IH2O2,  ICH4, ICO,  &
 &  IHNO3,  ICH3O2H,  ICH2O,  IPAR, IETH, IOLE, IALD2,  IPAN, &
 &  IROOH,  IORGNTR,  IISOP,  ISO2, IDMS, INH3,  &
 &  IMGLY , IRN222, INO,  IHO2, ICH3O2,&
 &  IOH,  INO2, INO3, IN2O5,  IHO2NO2,  IC2O3,  IROR, IRXPAR,&
 &  IXO2, IXO2N,  INH2, ICH3OH,IHCOOH,IMCOOH,IC2H6, &
 &  IETHOH,IC3H8,IC3H6,ITERP,IISPD,IACET,IACO2,IHYPROPO2,IIC3H7O2, IO2
  
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : TYPE_GFLD

IMPLICIT NONE
! * LOCAL 
TYPE(TYPE_GFLD),INTENT(INOUT)   :: YGFL
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('BASCOETM5_INI_BUDGET',0,ZHOOK_HANDLE )
ASSOCIATE(NCHEM=>YGFL%NCHEM)
IACID = NCHEM+1_JPIM
IAIR  = NCHEM+2_JPIM



NRR = RESHAPE((/&
&         INO ,IHO2 ,ICH3O2,INO2  ,IHNO3,INO2 ,INO  ,INO2,IN2O5,IHO2NO2,&
&         INO2,IHO2NO2,IAIR  ,IH2O  ,IO3  ,ICO  ,IO3  ,IH2O2,ICH2O,ICH4,&
&         ICH3O2H ,IROOH  ,ICH3O2,ICH3O2,IHO2,IHO2 ,IN2O5,IN2O5,IOH  ,ICH2O,&
&         IALD2,IALD2,IC2O3,IC2O3,IPAN,IC2O3,IC2O3 ,IPAR ,IROR ,IROR,&
&         IOLE, IO3,  INO3,  IETH,  IO3,  IMGLY  ,IISOP  ,IO3  ,INO3 ,IXO2,&
&         IXO2,IXO2N,IXO2,IRXPAR,IORGNTR,IXO2N,IDMS,IDMS ,IDMS, ISO2,&
&         INH3,INH3, INH2,  INH2,INH2,  INH2,  INH2,ICH3OH,IHCOOH, INO3,&
&         INO3,INO3 ,INO3  ,IMCOOH,IC2H6,IETHOH,&
&         IC3H8 ,IC3H6  ,IO3   ,INO3,ITERP,IO3,&
&         INO3,IISPD,IO3,INO3,IRN222, IO3,IAIR,IACET,IACO2,IACO2,IACO2,&
&         IACO2,IXO2,IXO2N, IN2O5 , IHO2, INO3, IHO2, IIC3H7O2, IIC3H7O2,&
&         IHYPROPO2,IHYPROPO2,&
       !second reaction partner (if monmolecular = 0)
&         IO3   ,   INO,  INO, IOH, IOH,  IO3, INO3,  INO3,    0, IOH,&
&         IHO2  ,     0,    0,   0,  IHO2,  IOH,  IOH,   IOH,  IOH,IOH,&
&         IOH   ,IOH, IHO2,ICH3O2, IOH, IHO2,    0,     0,    0,INO3,&
&         IOH  ,   INO3,  INO, INO2,    0,IC2O3, IHO2,   IOH,    0,  0,&
&         IOH ,   IOLE, IOLE, IOH, IETH,IOH,IOH, IISOP,IISOP,INO,&
&         IXO2 ,    INO, IHO2, IPAR, IOH,  IHO2,  IOH,   IOH, INO3,IOH,&
&         IACID,    IOH,  INO, INO2,  IHO2,     0,  IO3,IOH,IOH,IHO2,&
&         ICH3O2, IC2O3, IXO2, IOH ,IOH   ,IOH,&
&         IOH,  IOH, IC3H6,IC3H6,IOH,ITERP,&
&         ITERP,  IOH, IISPD, IISPD,   0,IAIR,0,IOH, IHO2, ICH3O2, INO,&
&         IXO2,  IXO2N,  IXO2N, 0 , IHO2 , 0 , IHO2 ,INO,IHO2,&!VH - note that HO2L/AQ is here considered two-body reac. 
&         INO,    IHO2/),(/NREAC,2/))

NRJ=(/&
&         IO3,INO2,IH2O2,IHNO3,IHO2NO2,IN2O5,ICH2O,ICH2O,&
&         ICH3O2H,INO3,INO3,IPAN,IORGNTR,IALD2,IMGLY,IROOH,&
&         IO2,IISPD, IACET,IACET/)
  
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('BASCOETM5_INI_BUDGET',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOETM5_INI_BUDGET




SUBROUTINE BASCOETM5_RATES
!----------------------------------------------------------------------
!     
!**   DESCRIPTION 
!     ----------
!      calculation of look up tables for rate constants and
!      Henry's law constants
!
!
!**   INTERFACE.
!     ----------
!          *RATES* IS CALLED FROM *BASCOETM5_CHEM_INI*.
!
!      method
!      ------
!      use known array of temperatures (integers) to calculate rate constants
!      3 body reactions are explicitly calculated in chemistry
!      
!      external
!      --------
!      none
!      
!      reference
!      ---------
!      Williams et al., ACP 2013
!
!------------------------------------------------------------------
USE TM5_CHEM_MODULE, ONLY :  KNOO3,  KHO2NO,  KMO2NO,  &
  &  KNO2O3,  KNONO3 ,  KN2O5,  KHNO4OH ,  KHNO4M  , &
  &  KODM,  KH2OOD  ,  KO3HO2,  KO3OH,  KHPOH,  KFRMOH,  KCH4OH  ,&
  &  KOHMPER,  KOHROOH,  KMO2HO2 ,  KMO2MO2 ,  KHO2OH  ,  &
  &  KH2OH,  KC41, KC46,  KC49,&
  &  KC50,  KC52,  KC53,  KC54,  KC57,  KC58,  KC59, & 
  &  KC62,  KC73,  KC76,  KC77,  KC78,  KC79,  KC80,  KC81,&
  &  KC82,  KC83,  KC84, KC85,  KDMSOHA ,  KDMSOHB,  KDMSNO3 ,  &
  &  KNH3OH ,  KNH2NO  ,  KNH2NO2 ,  KNH2HO2 ,  KNH2O2 ,  KNH2O3  ,  KOHCH3OH,&
  &  KOHHCOOH,  KOHMCOOH,  KOHC2H6 ,  &
  &  KOHETHOH,  KOHC3H8 ,  KO3C3H6 ,  KNO3C3H6,&
  &  KOHTERP ,  KO3TERP ,  KNO3TERP, &
  &  KNO2OHA ,  KNO2OHB ,  KOHHNO3A,  KOHHNO3B,  KOHHNO3C,&
  &  KNO2NO3A,  KNO2NO3B,  KNO2HO2A,  KNO2HO2B,  KHO2HO2A,  KHO2HO2B,  KHO2HO2C,  KC47A,&
  &  KC47B,  KC48A,  KC48B,  KC61A,  KC61B,  KSO2OHA,  KSO2OHB,  KDMSOHC ,&
  &  KCOOHA ,  KCOOHB,  KCOOHC ,  KCOOHD,  KOHMCHO ,  KOHMCH2CHO,  KNO3MCHO,  KNO3MCH2CHO,&
  &  KOHMVK  ,  KOHOLE  ,  KOHMACR ,  KO3MVK  ,  KO3OLE  ,  KO3MACR ,  KNO3OLE ,  KOHC3H6A    ,  KOHC3H6B, &
  &  KOHACETA,KOHACETB,KACO2HO2,KACO2MO2,KACO2NO, &
  &  KACO2XO2,KXO2XO2N,KXO2N, KO3PO2,KO3PO3, &
  &  KNOHYPROPO2,KHO2HYPROPO2,KNOIC3H7O2,KHO2IC3H7O2, &
  &  RATES_LUT, NTEMP, NTLOW
USE BASCOETM5_MODULE, ONLY :   IH2O2, IHNO3, ICH3O2H, ICH2O, IROOH, IORGNTR, &
  &  ISO4, INH4, IMSA, ISO2, INH3, IO3, & 
  &  IMGLY, IALD2, IHCOOH, ICH3OH, IMCOOH, IETHOH, IO3S, IACET, &
  &  HENRY
  
USE PARKIND1  ,ONLY : JPIM,JPRB, JPRM
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

! local
INTEGER(KIND=JPIM) ::  ITEMP,IK
REAL(KIND=JPRB)    ::  ZTREC,ZT3REC,ZTEMP,ZKH1,ZKH2
REAL(KIND=JPRB)    ::  ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('BASCOETM5_RATES',0,ZHOOK_HANDLE )
! start
! JEW : updated rates JPL(2006), incl. Evaluation Number 15 (March, 2006)
!    
DO IK=1,NTEMP
   ITEMP=IK+NTLOW
   ZTEMP=FLOAT(ITEMP)
   ZTREC=1./FLOAT(ITEMP)
   ZT3REC=300./FLOAT(ITEMP)
   !JEW: changed to JPL2006 
   RATES_LUT(KNOO3,IK)=ZFARR(3.E-12_JPRB,-1500._JPRB,ZTREC)
   !JEW: changed to JPL2006   
   RATES_LUT(KHO2NO,IK)=ZFARR(3.5E-12_JPRB,250._JPRB,ZTREC)
   !JEW: changed to JPL2006  
   RATES_LUT(KNO2OHA,IK)=1.8E-30_JPRB*ZT3REC**3.0_JPRB
   RATES_LUT(KNO2OHB,IK)=2.8E-11_JPRB
   RATES_LUT(KOHHNO3A,IK)=ZFARR(2.41E-14_JPRB,460._JPRB,ZTREC)    !!!wp!!! new ravi
   RATES_LUT(KOHHNO3B,IK)=ZFARR(6.51E-34_JPRB,1335._JPRB,ZTREC)   !!!wp!!! new ravi
   RATES_LUT(KOHHNO3C,IK)=ZFARR(2.69E-17_JPRB,2199._JPRB,ZTREC)   !!!wp!!! new ravi
   RATES_LUT(KNO2O3,IK)=ZFARR(1.2E-13_JPRB,-2450._JPRB,ZTREC)
   RATES_LUT(KNONO3,IK)=ZFARR(1.5E-11_JPRB,170._JPRB,ZTREC)
   !JEW: changed to JPL2006  
   RATES_LUT(KNO2NO3A,IK)=2.0E-30_JPRB*ZT3REC**4.4_JPRB
   RATES_LUT(KNO2NO3B,IK)=1.4E-12_JPRB*ZT3REC**0.7_JPRB
   !JEW: changed to JPL2006 
   RATES_LUT(KN2O5,IK)=ZFARR(2.7E-27_JPRB,11000._JPRB,ZTREC)
   RATES_LUT(KHNO4OH,IK)=ZFARR(1.3E-12_JPRB,380._JPRB,ZTREC)
   !JEW: changed to JPL2006  
   RATES_LUT(KNO2HO2A,IK)=2.0E-31_JPRB*ZT3REC**3.4_JPRB
   RATES_LUT(KNO2HO2B,IK)=2.9E-12_JPRB*ZT3REC**1.1_JPRB
   RATES_LUT(KHNO4M,IK)=ZFARR(2.1E-27_JPRB,10900._JPRB,ZTREC)
   !JEW: changed to JPL2006  
   RATES_LUT(KODM,IK)=.2095_JPRB*ZFARR(3.3E-11_JPRB,55._JPRB,ZTREC)+ &
    &  .7808*ZFARR(2.15E-11_JPRB,110._JPRB,ZTREC)
   !JEW: changed to JPL2006
   RATES_LUT(KH2OOD,IK)=ZFARR(1.63E-10_JPRB,60._JPRB,ZTREC)
   RATES_LUT(KO3HO2,IK)=ZFARR(1.0E-14_JPRB,-490._JPRB,ZTREC)
   RATES_LUT(KO3OH,IK)=ZFARR(1.7E-12_JPRB,-940._JPRB,ZTREC)
   !JEW: changed to JPL2006  
   RATES_LUT(KHPOH,IK)=1.8E-12_JPRB
   !JEW: changed to JPL2006  
   RATES_LUT(KFRMOH,IK)=ZFARR(5.5E-12_JPRB,125._JPRB,ZTREC)
   !JEW: changed to JPL2006  
   RATES_LUT(KCH4OH,IK)=ZFARR(2.45E-12_JPRB,-1775._JPRB,ZTREC)
   RATES_LUT(KCOOHA,IK)=5.9E-33_JPRB*ZT3REC**1.4_JPRB
   RATES_LUT(KCOOHB,IK)=1.1E-12_JPRB*ZT3REC**(-1.3_JPRB)
   RATES_LUT(KCOOHC,IK)=1.5E-13_JPRB*ZT3REC**(-0.6_JPRB)
   RATES_LUT(KCOOHD,IK)=2.1E9_JPRB*ZT3REC**(-6.1_JPRB)
   !JEW: changed to JPL2006  
   RATES_LUT(KOHMPER,IK)=ZFARR(3.8E-12_JPRB,200._JPRB,ZTREC)
!   rates_lut(kohrooh,IK)=zfarr(3.01e-12,190.,ztrec) ! CB05
!
! modified according to the findings of Archibald et al., AE, 2011.
! the lifetime of ROOH is too long in CB05 compared to other mechanisms
! therefore reduce
!      
   RATES_LUT(KOHROOH,IK)=2.0E-11_JPRB
   RATES_LUT(KHO2OH,IK)=ZFARR(4.8E-11_JPRB,250._JPRB,ZTREC)
   RATES_LUT(KH2OH,IK)=ZFARR(2.8E-12_JPRB,-1800._JPRB,ZTREC)
   !JEW: changed to JPL2006  
   RATES_LUT(KMO2HO2,IK)=ZFARR(4.1E-13_JPRB,750._JPRB,ZTREC)
   RATES_LUT(KMO2NO,IK)=ZFARR(2.8E-12_JPRB,300._JPRB,ZTREC)      
   RATES_LUT(KMO2MO2,IK)=ZFARR(9.5E-14_JPRB,390._JPRB,ZTREC)     
   !JEW: changed to JPL2006  
   RATES_LUT(KHO2HO2A,IK)=ZFARR(3.5E-13_JPRB,430._JPRB,ZTREC)
   RATES_LUT(KHO2HO2B,IK)=ZFARR(1.7E-33_JPRB,1000._JPRB,ZTREC)
   RATES_LUT(KHO2HO2C,IK)=ZFARR(1.4E-21_JPRB,2200._JPRB,ZTREC)
   RATES_LUT(KC41,IK)=5.8E-16_JPRB
   RATES_LUT(KC46,IK)=ZFARR(8.1E-12_JPRB,270._JPRB,ZTREC)
   ! from IUPAC (Atkinson et al, 2006)       
   RATES_LUT(KC47A,IK)=2.7E-28_JPRB*ZT3REC**7.1_JPRB
   RATES_LUT(KC47B,IK)=1.2E-11_JPRB*ZT3REC**0.9_JPRB
   RATES_LUT(KC48A,IK)=ZFARR(4.9E-3_JPRB,-12100._JPRB,ZTREC)
   RATES_LUT(KC48B,IK)=ZFARR(5.4E16_JPRB,-13830._JPRB,ZTREC)
   !JEW: changed to JPL2006 
   RATES_LUT(KC49,IK)=ZFARR(2.9E-12_JPRB,500._JPRB,ZTREC)
   RATES_LUT(KC50,IK)=ZFARR(4.3E-13_JPRB,1040._JPRB,ZTREC)
   !------------------------------------------------------  
   RATES_LUT(KC52,IK)=8.1E-13_JPRB
   RATES_LUT(KC53,IK)=ZFARR(1.E15_JPRB,-8000._JPRB,ZTREC)
   RATES_LUT(KC54,IK)=1.6E3_JPRB
   !JEW: changed to JPL2006
   RATES_LUT(KC57,IK)=ZFARR(5.4E-12_JPRB,-610._JPRB,ZTREC)
   !JEW: changed to JPL2006  
   RATES_LUT(KC58,IK)=ZFARR(8.5E-16_JPRB,1520._JPRB,ZTREC)
   RATES_LUT(KC59,IK)=ZFARR(4.6E-14_JPRB,400._JPRB,ZTREC)
   !JEW: changed to JPL2006  
   RATES_LUT(KC61A,IK)=1.E-28_JPRB*ZT3REC**4.5_JPRB
   RATES_LUT(KC61B,IK)=8.8E-12_JPRB*ZT3REC**0.85_JPRB
   !JEW: changed to JPL2006  
   RATES_LUT(KC62,IK)=ZFARR(1.2E-14_JPRB,-2630._JPRB,ZTREC)
   !JEW: changed to IUPAC2004    
   RATES_LUT(KC73,IK)=1.5E-11_JPRB ! IUPAC
   RATES_LUT(KC76,IK)=ZFARR(2.7E-11_JPRB,390._JPRB,ZTREC) ! IUPAC 2009
   RATES_LUT(KC77,IK)=ZFARR(1.04E-14_JPRB,-1995._JPRB,ZTREC) ! IUPAC
   RATES_LUT(KC78,IK)=ZFARR(3.15E-12_JPRB,-450._JPRB,ZTREC) ! IUPAC
   !JEW: changed to JPL2006  
   RATES_LUT(KC79,IK)=ZFARR(2.6E-12_JPRB,365._JPRB,ZTREC)
   RATES_LUT(KC80,IK)=ZFARR(1.6E-12_JPRB,-2200._JPRB,ZTREC)
   RATES_LUT(KC81,IK)=ZFARR(2.6E-12_JPRB,365._JPRB,ZTREC) !CB05   
   RATES_LUT(KC82,IK)=ZFARR(7.5E-13_JPRB,700._JPRB,ZTREC) ! CB05
   RATES_LUT(KC83,IK)=8.E-11_JPRB
   RATES_LUT(KC84,IK)=ZFARR(5.9E-13_JPRB,-360._JPRB,ZTREC) ! CB05 temp dep
   RATES_LUT(KC85,IK)=ZFARR(8.0E-12_JPRB,-2060._JPRB,ZTREC) ! CB05
   RATES_LUT(KO3PO2,IK)=6.0E-34_JPRB*ZT3REC**2.4_JPRB
   RATES_LUT(KO3PO3,IK)=ZFARR(8.0E-12_JPRB,-2060._JPRB,ZTREC)       

   ! sulfur and ammonia gas phase reactions
   ! the hynes et al. parameterisation is replaced by chin et al. 1996

   !JEW: changed to JPL2006
   RATES_LUT(KDMSOHA,IK)= 1.11E-11_JPRB*EXP(-240._JPRB/ZTEMP)
   RATES_LUT(KDMSOHB,IK)=1.0E-39_JPRB*EXP(5820._JPRB/ZTEMP)
   RATES_LUT(KDMSOHC,IK)=5.0E-30_JPRB*EXP(6280._JPRB/ZTEMP)
   RATES_LUT(KDMSNO3,IK)=ZFARR(1.9E-13_JPRB,520._JPRB,ZTREC)!at 298 1.01e-12
   !JEW: changed to JPL2006  
   RATES_LUT(KSO2OHA,IK)=3.3E-31_JPRB*(ZTEMP/300._JPRB)**(-4.3_JPRB)
   RATES_LUT(KSO2OHB,IK)= 1.6E-12_JPRB*(ZTEMP/300._JPRB)
   !
   ! fate of ammonia
   !
   RATES_LUT(KNH3OH,IK)=  ZFARR(1.7E-12_JPRB,-710._JPRB,ZTREC)!1.56e-13 at 298k
   RATES_LUT(KNH2NO,IK)=  ZFARR(4.0E-12_JPRB,+450._JPRB,ZTREC)!1.72e-11
   RATES_LUT(KNH2NO2,IK)= ZFARR(2.1E-12_JPRB,650._JPRB,ZTREC)!1.86e-11
   RATES_LUT(KNH2HO2,IK)= 3.4E-11_JPRB
   RATES_LUT(KNH2O2,IK)= 6.0E-21_JPRB
   RATES_LUT(KNH2O3,IK)= ZFARR(4.3E-12_JPRB,-930._JPRB,ZTREC)!1.89e-13 at 298k
   !
   ! for higher organics
   RATES_LUT(KOHMCHO,IK) = ZFARR(4.4E-12_JPRB,365._JPRB,ZTREC) ! IUPAC
   RATES_LUT(KOHMCH2CHO,IK) = ZFARR(4.9E-12_JPRB,405._JPRB,ZTREC)
   
   RATES_LUT(KNO3MCHO,IK) = ZFARR(1.4E-12_JPRB,-1860._JPRB,ZTREC) 
   RATES_LUT(KNO3MCH2CHO,IK) = 6.4E-15_JPRB
   
   RATES_LUT(KOHOLE,IK) = ZFARR(8.2E-12_JPRB,610._JPRB,ZTREC)   ! IUPAC
   
   RATES_LUT(KO3OLE,IK) = 1.0E-17_JPRB
   
   RATES_LUT(KNO3OLE,IK) = ZFARR(4.0E-14_JPRB,-400._JPRB,ZTREC)
   !
   ! the rates for additional BVOC's 
   !
   RATES_LUT(KOHCH3OH,IK) = ZFARR(2.85E-12_JPRB,-345._JPRB,ZTREC)
   RATES_LUT(KOHHCOOH,IK) = 4.0E-13_JPRB
   RATES_LUT(KOHMCOOH,IK) = ZFARR(4.2E-14_JPRB,-855._JPRB,ZTREC)
   RATES_LUT(KOHC2H6,IK) = ZFARR(6.9E-12_JPRB,-1000._JPRB,ZTREC)
   RATES_LUT(KOHETHOH,IK) = ZFARR(3.0E-12_JPRB,20._JPRB,ZTREC)
   RATES_LUT(KOHC3H8,IK) = ZFARR(7.6E-12_JPRB,-585._JPRB,ZTREC)
   RATES_LUT(KOHC3H6A,IK) = 8.0E-27_JPRB*ZT3REC**3.5_JPRB
   RATES_LUT(KOHC3H6B,IK) = 3.0E-11_JPRB
   RATES_LUT(KO3C3H6,IK) = ZFARR(5.5E-15_JPRB,-1880._JPRB,ZTREC) ! IUPAC
   RATES_LUT(KNO3C3H6,IK) = ZFARR(4.6E-13_JPRB,-1155._JPRB,ZTREC) ! IUPAC 
   !
   ! Oxidation products from C3H6 and C3H8
   !
   ! Following MOZART (Emmons et al., GMD 2010)
   !
   RATES_LUT(KNOHYPROPO2,IK)=4.2E-12_JPRB*EXP(180._JPRB/ZTEMP)
   RATES_LUT(KHO2HYPROPO2,IK)= 7.5E-13_JPRB*EXP(700._JPRB/ZTEMP)

   RATES_LUT(KNOIC3H7O2,IK)=4.2E-12_JPRB*EXP(180._JPRB/ZTEMP)
   RATES_LUT(KHO2IC3H7O2,IK)= 7.5E-13_JPRB*EXP(700._JPRB/ZTEMP)

   !
   ! Terpenes
   ! 
   RATES_LUT(KOHTERP,IK) =  ZFARR(1.2E-11_JPRB,440._JPRB,ZTREC) ! IUPAC
   RATES_LUT(KO3TERP,IK) =  ZFARR(6.3E-16_JPRB,-580._JPRB,ZTREC) ! IUPAC
   RATES_LUT(KNO3TERP,IK) = ZFARR(1.2E-12_JPRB,490._JPRB,ZTREC) ! IUPAC      
   !
   ! Acetone
   ! 
   RATES_LUT(KOHACETA,IK) = ZFARR(8.8E-12_JPRB,-1320._JPRB,ZTREC) ! IUPAC
   RATES_LUT(KOHACETB,IK) = ZFARR(1.7E-14_JPRB,423._JPRB,ZTREC) ! IUPAC
   
   RATES_LUT(KACO2HO2,IK) = 1.0E-11_JPRB
   RATES_LUT(KACO2MO2,IK) = 3.8E-12_JPRB ! IUPAC
   RATES_LUT(KACO2NO,IK) =  8.0E-12_JPRB
   
   RATES_LUT(KACO2XO2,IK) = 6.8E-14_JPRB
   RATES_LUT(KXO2XO2N,IK) = 6.8E-14_JPRB
   RATES_LUT(KXO2N,IK) = 6.8E-14_JPRB    
   !
   !  MACR, MVK
   !                     
   RATES_LUT(KOHMVK,IK)=ZFARR(2.6E-12_JPRB,610._JPRB,ZTREC)
   RATES_LUT(KOHMACR,IK)=ZFARR(8.0E-12_JPRB,380._JPRB,ZTREC)     
   RATES_LUT(KO3MVK,IK)=ZFARR(8.5E-16_JPRB,-1520._JPRB,ZTREC)
   RATES_LUT(KO3MACR,IK)=ZFARR(1.4E-15_JPRB,-2100._JPRB,ZTREC)
   !
   ! **** solubility Henry equilibrium
   !      HNO3/so4/nh4 just a very high number to take H and 
   !      dissociation into account
   !

   HENRY(:,IK)=0._JPRB
   HENRY(IH2O2,IK)=1.0E5_JPRB*EXP(6300_JPRB*ZTREC)*6.656E-10_JPRB
   HENRY(IHNO3,IK)=1E7_JPRB 
   HENRY(ICH3O2H,IK)=310._JPRB*EXP(5200_JPRB*ZTREC)*2.664E-8_JPRB
   ! HENRY(ich2o,IK)=3000.*exp(7200*ztrec)*exp(-7200.*(1./298.15))
   HENRY(ICH2O,IK)=3000._JPRB*EXP(7200_JPRB*ZTREC)*3.253E-11_JPRB
   ! account for enhanced solubility (i.e. KHeff)
   HENRY(ICH2O,IK)=HENRY(ICH2O,IK)*37_JPRB
   HENRY(IROOH,IK)=340._JPRB*EXP(6000._JPRB*ZTREC)*1.821E-9_JPRB
   HENRY(IORGNTR,IK)=ZFARR(1.8E-6_JPRB,6000._JPRB,ZTREC) 
   HENRY(ISO4,IK)=1.E7_JPRB
   HENRY(INH4,IK)=1.E7_JPRB
   HENRY(IMSA,IK)=1.E7_JPRB
   !!JW/VH       HENRY(iso2,IK) =1.2*exp(3120.*ZTREC)*3.41e-5 !correction for the 1/298. part
   !!JW : " The second term (exp (-3120* (1/298.15)) should equal 2.85e-5 "
   HENRY(ISO2,IK) =1.2_JPRB*EXP(3120._JPRB*ZTREC)*2.85E-5_JPRB 
   HENRY(INH3,IK) =75.0_JPRB*EXP(3400._JPRB*ZTREC)*1.10E-5_JPRB
   HENRY(IO3,IK)=1.1E-2_JPRB*EXP(2300._JPRB*ZTREC)*4.45E-4_JPRB

  ! JEW add two new scavenging rates for CH3COCHO and ALD2
  ! need KH(eff) due to hydration steps for both species
  HENRY(IMGLY,IK) = 3.2E4_JPRB*48.6_JPRB
  ZKH1=17._JPRB*EXP(5000._JPRB*ZTREC)*EXP(-5000._JPRB*(1._JPRB/298.15_JPRB))
  ZKH2=13._JPRB*EXP(5700._JPRB*ZTREC)*EXP(-5700._JPRB*(1._JPRB/298.15_JPRB))
  HENRY(IALD2,IK)  = ((ZKH1+ZKH2)/2._JPRB)*1.0246_JPRB
  HENRY(IHCOOH,IK) = 8900._JPRB*EXP(6100._JPRB*ZTREC)*EXP(-6100._JPRB*(1._JPRB/298.15_JPRB))
  HENRY(ICH3OH,IK) = 220.0_JPRB*EXP(5200._JPRB*ZTREC)*2.66E-8_JPRB
  HENRY(IMCOOH,IK) = 4.1E3_JPRB*EXP(6300._JPRB*ZTREC)*EXP(-6300._JPRB*(1._JPRB/298.15_JPRB))
  HENRY(IETHOH,IK) = 190.0_JPRB*EXP(6600._JPRB*ZTREC)*EXP(-6600._JPRB*(1._JPRB/298.15_JPRB))
  HENRY(IACET,IK)  = 35._JPRB*EXP(3800._JPRB*ZTREC)*EXP(-3800._JPRB*(1._JPRB/298.15_JPRB))

ENDDO !IK temperature loop
!
! marked tracers:
!
HENRY(IO3S,:) = HENRY(IO3,:)

IF (LHOOK) CALL DR_HOOK('BASCOETM5_RATES',1,ZHOOK_HANDLE )

END SUBROUTINE BASCOETM5_RATES


FUNCTION ZFARR(PRX1,PER,PTREC)
  !------------------------------------------------------------------
  !
  !****  ZFARR calculation of Arrhenius expression for rate constants
  !
  !------------------------------------------------------------------
  !
  IMPLICIT NONE
  REAL(KIND=JPRB)            :: ZFARR
  REAL(KIND=JPRB),INTENT(IN) :: PRX1,PER
  REAL(KIND=JPRB),INTENT(IN) :: PTREC
  !
  ZFARR=PRX1*EXP(PER*PTREC)
  !
END FUNCTION ZFARR



!       Read file with infor for BASCOE photolysis calculations
!       -----------------------------------------------------------
SUBROUTINE BASCOE_J_TABLES_READ
USE BASCOE_MODULE      , ONLY :  NZEN,NDISS,NJO3,NJLEV, ZJLEV_TABLES, &
           & SZA_TABLES, O3COL_TABLES, ALJ_TABLES, JNAMES
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            ,ONLY  : LHOOK,   DR_HOOK

IMPLICIT NONE

!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77
LOGICAL, PARAMETER             :: LLDEBUG = .TRUE.
INTEGER(KIND=JPIM)             :: IJLEV, IJO3, IDISS, IZEN, IOS, J_INDEX
REAL(KIND=JPRB)                :: ZNEWVAL, ZXYJO3(NJO3), ZNEW_SZA(NZEN), ZTMP
CHARACTER(LEN=128)             :: CL_FILENM


#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('BASCOE_J_TABLES_READ',0,ZHOOK_HANDLE )


!-----------------------------------------------------------------------
!  Read the O3 overhad columns corresponding to the ozone standard profiles
!-----------------------------------------------------------------------


      WRITE(*,*) 'J_TABLES_READ: reading the J tables'
      ! if (lj_tmls) THEN
      !   CL_FILENM = '../data_in/j_tables/t_mls/info_j.dat'
      ! else
      !   CL_FILENM = '../data_in/j_tables/t_msis/info_j.dat'
      ! ENDIF
      CL_FILENM = 'info_j.dat'
      OPEN( IUTMP, FILE=TRIM(ADJUSTL(CL_FILENM)), FORM='FORMATTED',ACTION='READ',STATUS='OLD', IOSTAT=IOS )
      IF( IOS /= 0 ) THEN
         WRITE(NULOUT,*)'J_TABLES_READ: Error opening >'//TRIM(ADJUSTL(CL_FILENM))//'< , ios=',IOS
         CALL ABOR1("J_TABLES_READ: Error opening a J-data input file")
      ENDIF
      CALL CSKIP( '!', IUTMP )
      READ(IUTMP,'(42x,i6)') J_INDEX
      IF( J_INDEX/=NJO3 ) THEN
        WRITE(NULOUT,*)'J_TABLES_READ fatal error: njo3 & file mismatch'
        WRITE(NULOUT,*)'njo3, i',NJO3, J_INDEX
        CALL ABOR1("ERROR in J_TABLES_READ")
      ENDIF
      READ(IUTMP,'(42x,i6)') J_INDEX
      IF(J_INDEX/=NJLEV) THEN
        CALL ABOR1("J_TABLES_READ fatal error: njlev & file mismatch")
      ENDIF
      READ(IUTMP,'(42x,i6)') J_INDEX
      IF( J_INDEX/=NZEN ) THEN
        CALL ABOR1("J_TABLES_READ fatal error: nzen & file mismatch")
      ENDIF
      CALL CSKIP( '!', IUTMP )
      DO IJLEV = 1, NJLEV
         READ(IUTMP,*) ZJLEV_TABLES(IJLEV) &
     &                    , ( O3COL_TABLES(IJLEV,IJO3), IJO3 = 1, NJO3 )
      ENDDO
      CLOSE( IUTMP )

!-----------------------------------------------------------------------
!  Read the J tables
!-----------------------------------------------------------------------
      SZA_TABLES(:) = -999._JPRB
      ZXYJO3(:) = -999._JPRB
      DO IDISS = 1, NDISS
         !filenm = STRF_TOLOW( jnames(idiss) )   ! jname
         !filenm = '../data_in/j_tables/sb14a_svn6720/j_' // TRIM(ADJUSTL(filenm)) //'.dat'
         !CL_FILENM = STRF_TOLOW( jnames(idiss) )   ! jname - to lower-case . This doesn't work easily
         CL_FILENM = JNAMES(IDISS)                  ! jname - w/o capitals !!!
         CL_FILENM = 'j_' // TRIM(ADJUSTL(CL_FILENM)) //'.dat'
!         write(NULOUT,*)'J_TABLES_READ fname:',CL_FILENM
         OPEN( IUTMP, FILE=TRIM(ADJUSTL(CL_FILENM)),  FORM='FORMATTED',ACTION='READ',STATUS = 'OLD', IOSTAT = IOS )
         IF( IOS /= 0 ) THEN
           WRITE(NULOUT,*)'J_TABLES_READ: Error opening >'//TRIM(ADJUSTL(CL_FILENM))//'< , ios=',IOS
           CALL ABOR1("J_TABLES_READ: Error opening a J-data input file")
         ENDIF
         CALL CSKIP( '!', IUTMP )
         DO IJO3 = 1, NJO3
            CALL CSKIP( '!', IUTMP )
            READ(IUTMP,'(42x,E5.2)') ZNEWVAL
            IF( ZXYJO3(IJO3) == -999._JPRB ) THEN
               ZXYJO3(IJO3) = ZNEWVAL
             ELSEIF( ZNEWVAL /= ZXYJO3(IJO3) .OR. &
     &                ZNEWVAL /= O3COL_TABLES(1,IJO3) ) THEN
               CALL ABOR1("J_TABLES_READ error: ZXYJO3 (surf O3col) mismatch")
            ENDIF
            CALL CSKIP( '!', IUTMP )
            READ(IUTMP,'(32x,99(10x,e6.1))') ( ZNEW_SZA(IZEN), IZEN=1,NZEN )
            IF( ALL( SZA_TABLES(:) == -999._JPRB ) ) THEN
               SZA_TABLES(:) = ZNEW_SZA(:)
             ELSEIF( ANY( ZNEW_SZA /=  SZA_TABLES) ) THEN
               CALL ABOR1("J_TABLES_READ error: sza (zenith angles) mismatch")
            ENDIF
            CALL CSKIP( '!', IUTMP )
            DO IJLEV = 1, NJLEV
               READ(IUTMP,'(2F16.1,22(E16.5))') ZNEWVAL, ZTMP, &
     &                   ( ALJ_TABLES(IZEN,IJLEV,IJO3,IDISS), IZEN=1, NZEN )
               IF( ZNEWVAL /= ZJLEV_TABLES(IJLEV) ) THEN
                 CALL ABOR1("J_TABLES_READ error: zjlev (vert level) mismatch")
               ENDIF
            ENDDO
         ENDDO
         CLOSE( IUTMP )
         WRITE(NULOUT,*)'>'//TRIM(ADJUSTL(CL_FILENM))//'< read'
      ENDDO
      WRITE(NULOUT,*) 'J_TABLES_READ: read successfully ',NDISS,' J tables'

!-----------------------------------------------------------------------
!  Store the (natural) LOG of the J tables - set alj_global to default
!-----------------------------------------------------------------------
      ALJ_TABLES = MAX( 1.D-30, ALJ_TABLES )
      ALJ_TABLES = LOG( ALJ_TABLES )

!-----------------------------------------------------------------------
! Diagnostics and error reporting
!-----------------------------------------------------------------------
      IF( LLDEBUG ) THEN
         DO IZEN = 1, NZEN
            WRITE(NULOUT,'(a,i3,a,f9.3)') 'J_TABLES_READ: izen= ',IZEN &
     &          ,' ; sza_tables= ',SZA_TABLES(IZEN)
         ENDDO
         WRITE(NULOUT,*) '   alj_tables(jlev=31=30km,idiss=1=O2,' &
     &       ,'izen=5=60deg,ijo3=2=260DU)= ',ALJ_TABLES(5,31,2,1)
      ENDIF

IF (LHOOK) CALL DR_HOOK('BASCOE_J_TABLES_READ',1,ZHOOK_HANDLE )

END SUBROUTINE BASCOE_J_TABLES_READ



SUBROUTINE CSKIP( CD , KUNIT )
!--------------------------------------------------------------------
!   ... Skip lines starting with char c in opened file iunit
!--------------------------------------------------------------------
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE PARKIND1           , ONLY : JPIM,  JPRB

      IMPLICIT NONE
!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
CHARACTER(LEN=*), INTENT(IN)   :: CD
INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT
CHARACTER(LEN=5)               :: CL_C
LOGICAL                        :: LLOK
INTEGER(KIND=JPIM)             :: ILEN

IF (LHOOK) CALL DR_HOOK('CSKIP',0,ZHOOK_HANDLE )

LLOK = .FALSE.
ILEN = LEN_TRIM(CD)
DO WHILE (.NOT. LLOK)
   READ(KUNIT,'(a)')CL_C
!   print*, CL_C
   IF (CL_C(:ILEN)/=CD)  LLOK = .TRUE.
ENDDO
BACKSPACE(KUNIT)

IF (LHOOK) CALL DR_HOOK('CSKIP',1,ZHOOK_HANDLE )
END SUBROUTINE CSKIP






SUBROUTINE BASCOE_SETBIN
USE BASCOE_MODULE      , ONLY :  NBINS, RMIN, RMAX, PTSIZE, D1
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK
USE YOMCST             , ONLY : RPI

!     Subroutine SETBIN must be called once before any call to
!     subroutines PSCBOX, or INITSP.
!
!     This subroutine calculates the radius, surface area, and volume of
!     each particle size bin on a geometrically increasing volume scale.
!     Further the lower and upper volume bin borders are calculated, and
!     the bin radius-width in æm.
!     These values are stored in array PTSIZE to be used througout the
!     PSC box model, and posssibly also in the calling program unit. The
!     values in PTSIZE must not be changed by the calling program unit.
!     The content of array PTSIZE is as follows:
!         Radius (m):                            PTSIZE(I,1)
!         Particle surface area (m**2):          PTSIZE(I,2)
!         Particle volume (m**3):                PTSIZE(I,3)
!         Lower bin border (m**3):               PTSIZE(I,4)
!         Upper bin border (m**3):               PTSIZE(I,5)
!         Bin radius-width (microns):            PTSIZE(I,6)
!         ln(r):                                 PTSIZE(I,7)
!         (ln(r))**2:                            PTSIZE(I,8)
!     In array RADIUSCLASS is stored limiting radii in cululated size distributions.
!
!
!
!     Input:
!     INTEGER NBINS
!     REAL(KIND=8)  RMIN,RMAX
!
!     Output:
!     REAL PTSIZE(NBINS,8)
!
!     Input:
!         NBINS:                  Number of radii groups
!         RMIN:    (microns)      Minimum particle radius
!         RMAX:    (microns)      Minimum particle radius  in initial state
!
!     Output:
!         PTSIZE:  (m,m**2,m**3)  Particle radii, surface, volume, etc.

IMPLICIT NONE
!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
REAL(KIND=JPRB)                :: ZVRATIO
INTEGER(KIND=JPIM)             :: JK
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BASCOE_SETBIN',0,ZHOOK_HANDLE )

ZVRATIO=EXP(LOG(RMAX/RMIN)/(REAL(NBINS-1)/3.0))
D1=((2.0/(ZVRATIO+1.0))**(1.0/3.0))*(ZVRATIO**(1.0/3.0)-1.0)
!VH LOGVR=LOG(ZVRATIO)
DO JK=1,NBINS
!         Radius (m):
          PTSIZE(JK,1)=RMIN*1.0E-6*ZVRATIO**((JK-1.0)/3.0)
!         Particle surface area (m**2):
          PTSIZE(JK,2)=4.0*RPI*PTSIZE(JK,1)**2
!         Particle volume (m**3):
          PTSIZE(JK,3)=4.0*RPI*(PTSIZE(JK,1)**3)/3.0
!         Lower bin border (m**3):
          PTSIZE(JK,4)=PTSIZE(JK,3)*2.0/(ZVRATIO+1.0)
!         Upper bin border (m**3):
          PTSIZE(JK,5)=PTSIZE(JK,4)*ZVRATIO
!         Bin radius-width (microns):
          PTSIZE(JK,6)=PTSIZE(JK,1)*D1*1.0E6
!         ln(r):
          PTSIZE(JK,7)=LOG(PTSIZE(JK,1))
!         (ln(r))**2:
          PTSIZE(JK,8)=PTSIZE(JK,7)**2
ENDDO
!----------------------------------------------------------------------------
!      VR=VRATIO
!      ZERO=NDMIN
      D1=D1/SQRT(2.0*RPI)
!      SEDI=.TRUE.
!----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BASCOE_SETBIN',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_SETBIN




SUBROUTINE BASCOE_TROPOPAUSE_INIT
!-----------------------------------------------------------------------
! Calculate jtropop, the pressure index of tropopause
!                                                simonc, v2s35, Jul 2003
! VH - Here setup the fall-back option 
!-----------------------------------------------------------------------
USE BASCOE_MODULE      , ONLY : PTROP_SOC_B,NLAT_PTROPO, LATS_PTROPO
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK


IMPLICIT NONE
!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------

! SOCRATES tropopause vertical index in SOCRATES grid
INTEGER(KIND=JPIM),PARAMETER   :: JNLAT_SOC=35
INTEGER(KIND=JPIM),DIMENSION(35),PARAMETER :: IZM=(/ &
!VH     &    2*9, 2*10, 2*11, 12, 13, 14, 15, 2*16, 11*17, 2*16, &
!VH     &           15, 14, 13, 12, 2*11, 2*10, 2*9 /)
     &    9,9, 10,10, 11,11, 12, 13, 14, 15, 16,16, &
     &   17,17,17,17,17,17,17,17,17,17,17, 16,16, &
     &           15, 14, 13, 12, 11,11, 10,10, 9,9 /)
REAL(KIND=JPRB), DIMENSION(35) :: ZLAT_SOC, ZPTROP_SOC
REAL(KIND=JPRB), PARAMETER     :: ZPSURF_STD = 101325. ! std p at surf (Pa)

INTEGER(KIND=JPIM)             :: JLAT
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
LOGICAL                        :: LL_OK
!----------------------------------------------------------------------------
#include "abor1.intfb.h"
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BASCOE_TROPOPAUSE_INIT',0,ZHOOK_HANDLE )


 ! interpolate to 1-deg resolution
 LATS_PTROPO(1:NLAT_PTROPO) = (/ ( ( 180._JPRB/NLAT_PTROPO ) * REAL(JLAT) - 90._JPRB, JLAT=1, NLAT_PTROPO) /)

 ! SOCRATES Climatology
 ZLAT_SOC(1:JNLAT_SOC)  = (/ ( 5. * REAL(JLAT) - 90., JLAT=1, JNLAT_SOC) /)
 ZPTROP_SOC(1:JNLAT_SOC) = ZPSURF_STD * EXP( - REAL(IZM(1:JNLAT_SOC)-1) / 7. )
 CALL BASCOE_INTERP8( NLAT_PTROPO, LATS_PTROPO, PTROP_SOC_B, JNLAT_SOC, ZLAT_SOC, ZPTROP_SOC, &
     &                LL_OK, 'asbndry')
 IF( .NOT. LL_OK ) THEN
    CALL ABOR1("BASCOE_TROPOPAUSE_INIT: INTERP of ZPTROP_SOC failed")
 ENDIF

IF (LHOOK) CALL DR_HOOK('BASCOE_TROPOPAUSE_INIT',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_TROPOPAUSE_INIT




SUBROUTINE BASCOE_SAGE_INIT
USE BASCOE_MODULE      , ONLY :  IALT_SAGE,ILAT_SAGE,Y2AREA_LAT,LAT_SAGE, AREA_LAT, &
        & E_SAGE,ZTROP_SAGE, ALT_SAGE
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK


IMPLICIT NONE
!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM)             :: JK,JL
REAL(KIND=JPRB)                :: ZLATWORK(ILAT_SAGE)
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BASCOE_SAGE_INIT',0,ZHOOK_HANDLE )



DO JK=1,IALT_SAGE
  DO JL=1,ILAT_SAGE
      !!  S(Z,ZT,E0)=((0.8*(Z-ZT)/20.0)+0.7)*E0*1.0E-6
      AREA_LAT(JL,JK)=((0.8_JPRB*(ALT_SAGE(JK)-ZTROP_SAGE(JL))/20.0_JPRB)+0.7_JPRB)* &
                     & E_SAGE(JL,JK)*1.0E-6_JPRB
  ENDDO
  CALL BASCOE_SPLINE1(LAT_SAGE,AREA_LAT(1,JK),ILAT_SAGE, &
     &        ZLATWORK,Y2AREA_LAT(1,JK))
ENDDO



IF (LHOOK) CALL DR_HOOK('BASCOE_SAGE_INIT',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_SAGE_INIT


SUBROUTINE BASCOE_SPLINE1(PX,PY,KN,PWORK,PY2)
!     Routine to calculate 2.nd derivatives of tabulated function
!     Y(i)=Y(Xi), to be used for cubic spline calculation.

USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK


IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KN
REAL(KIND=JPRB), INTENT(IN)    :: PX(KN),PY(KN)
REAL(KIND=JPRB), INTENT(OUT)   :: PWORK(KN),PY2(KN)
!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
!VH INTEGER(KIND=JPIM)             :: KLO,KHI
INTEGER(KIND=JPIM)             :: JI
REAL(KIND=JPRB)                :: ZSIG,ZP,ZQN,ZUN,ZYP1,ZYPN
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BASCOE_SPLINE1',0,ZHOOK_HANDLE )
!
      ZYP1=(PY(2)-PY(1))/(PX(2)-PX(1))
      ZYPN=(PY(KN)-PY(KN-1))/(PX(KN)-PX(KN-1))
      IF(ZYP1 > 99.0E+30_JPRB) THEN
          PY2(1)=0.0
          PWORK(1)=0.0
      ELSE
          PY2(1)=-0.5E0
          PWORK(1)=(3.0E0/(PX(2)-PX(1)))*((PY(2)-PY(1))/(PX(2)-PX(1))-ZYP1)
      ENDIF
      DO JI=2,KN-1
          ZSIG=(PX(JI)-PX(JI-1))/(PX(JI+1)-PX(JI-1))
          ZP=ZSIG*PY2(JI-1)+2.0E0
          PY2(JI)=(ZSIG-1.0E0)/ZP
          PWORK(JI)=(6.0E0*((PY(JI+1)-PY(JI))/(PX(JI+1)-PX(JI))-(PY(JI)-PY(JI-1)) &
     &             /(PX(JI)-PX(JI-1)))/(PX(JI+1)-PX(JI-1))-ZSIG*PWORK(JI-1))/ZP
      ENDDO
      IF(ZYPN > 99.0E+30_JPRB) THEN
          ZQN=0.0
          ZUN=0.0
      ELSE
          ZQN=0.5E0_JPRB
          ZUN=(3.0E0_JPRB/(PX(KN)-PX(KN-1)))*(ZYPN-(PY(KN)-PY(KN-1))/(PX(KN)-PX(KN-1)))
      ENDIF
      PY2(KN)=(ZUN-ZQN*PWORK(KN-1))/(ZQN*PY2(KN-1)+1.0E0_JPRB)
      DO JI=KN-1,1,-1
          PY2(JI)=PY2(JI)*PY2(JI+1)+PWORK(JI)
      ENDDO
!

IF (LHOOK) CALL DR_HOOK('BASCOE_SPLINE1',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_SPLINE1


SUBROUTINE BASCOE_INTERP8( KN_OUT, PX_OUT, PY_OUT, KN, PX_IN, PY_IN, &
!VH     &                   LD_OK,  CD_EXT_VALS, LD_SPLINE, LD_ON_LOG)
     &                   LD_OK,  CD_EXT_VALS)

USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK
USE YOMLUN             , ONLY : NULERR

IMPLICIT NONE

!-----------------------------------------------------------------------
!   ... Dummy args
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM), INTENT(IN) :: KN_OUT, KN
REAL(KIND=JPRB), INTENT(IN)    :: PX_IN(KN), PY_IN(KN), PX_OUT(KN_OUT)
REAL(KIND=JPRB), INTENT(INOUT) :: PY_OUT(KN_OUT)
!VH LOGICAL, optional, INTENT(in)  :: LD_SPLINE, LD_ON_LOG
CHARACTER(LEN=7), INTENT(IN)   :: CD_EXT_VALS
LOGICAL,           INTENT(OUT) :: LD_OK

!-----------------------------------------------------------------------
!   ... Local variables
!-----------------------------------------------------------------------
LOGICAL :: LL_LOG_INTERP, LL_INTERP_SPLINE
INTEGER(KIND=JPIM) :: JI, ILO, IHI, JK, JKLO, JKHI
REAL(KIND=JPRB) :: ZP,  ZSIG, ZA, ZB, ZH
REAL(KIND=JPRB), DIMENSION(KN)     :: ZX, ZY, ZY2, ZU
REAL(KIND=JPRB), DIMENSION(KN_OUT) :: ZX_OUT1
CHARACTER(LEN=7) :: CL_EXT
REAL(KIND=JPRB)                :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',0,ZHOOK_HANDLE )

      LD_OK = .FALSE.
      LL_LOG_INTERP = .FALSE.
!VH      if( PRESENT( LD_ON_LOG ) ) LL_LOG_INTERP = LD_ON_LOG
      LL_INTERP_SPLINE = .FALSE.
!VH      if( PRESENT( LD_SPLINE ) ) LL_INTERP_SPLINE = LD_SPLINE
      CL_EXT = 'allzero'
      !VH if( PRESENT( CD_EXT_VALS ) ) CL_EXT = CD_EXT_VALS
      CL_EXT = CD_EXT_VALS
      IF( CL_EXT/='notouch' .AND. CL_EXT/='allzero' .AND. CL_EXT/='asbndry' .AND. &
     &    CL_EXT/='extrapo' ) THEN
         WRITE(NULERR,*) 'INTERP: Error: "CD_EXT_VALS" keyword not understood'
         IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
         RETURN
      ENDIF


!-----------------------------------------------------------------------
!  Make sure vectors conform to increasing x.
!-----------------------------------------------------------------------
      IF( PX_IN(2) < PX_IN(1) ) THEN
         ZX(KN:1:-1) = PX_IN(1:KN)
         ZY(KN:1:-1) = PY_IN(1:KN)
       ELSE
         ZX = PX_IN
         ZY = PY_IN
      ENDIF
      ZX_OUT1 = PX_OUT
      IF( KN_OUT > 1 ) THEN
         IF( PX_OUT(2) < PX_OUT(1) ) ZX_OUT1(KN_OUT:1:-1) = PX_OUT(1:KN_OUT)
      ENDIF

!-----------------------------------------------------------------------
!  Take log of values IF necessary
!-----------------------------------------------------------------------
      IF( LL_LOG_INTERP ) THEN
         IF ( ANY( ZY(1:KN) <= 0. ) ) THEN
            WRITE(NULERR,*) ' INTERP: Error: some input data is neg/null,'
            WRITE(NULERR,*) '   but log interpolation was specified.'
           IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
           RETURN
         ENDIF
         ZY(1:KN) = LOG( ZY(1:KN) )
      ENDIF

!-----------------------------------------------------------------------
!  test if data is sorted
!-----------------------------------------------------------------------
      IF( ANY( ZX(2:KN) < ZX(1:KN-1) ) ) THEN
         WRITE(NULERR,*)' INTERP: Error: input grid not sorted'
         IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
         RETURN
      ENDIF
      IF( ANY( ZX_OUT1(2:KN_OUT) <= ZX_OUT1(1:KN_OUT-1) ) ) THEN
         WRITE(NULERR,*)' INTERP: Error: target grid not sorted'
         IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
         RETURN
      ENDIF
      IF( (ZX_OUT1(1) >= ZX(KN)) .OR. (ZX_OUT1(KN_OUT) <= ZX(1)) ) THEN
          WRITE(NULERR,*)' INTERP: Error: target grid outside of input grid'
          IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
        RETURN
      ENDIF

      IF( LL_INTERP_SPLINE ) THEN
!-----------------------------------------------------------------------
!  Calculate ZY2, the 2d derivative of interpolating function at input ZX
!-----------------------------------------------------------------------
         ZY2(1) = 0._JPRB
         ZY2(KN) = 0._JPRB
         ZU(1) = 0._JPRB
         DO JI= 2, KN-1
            ZSIG = ( ZX(JI) - ZX(JI-1) ) / ( ZX(JI+1) - ZX(JI-1) )
            ZP = ZSIG * ZY2(JI-1) + 2._JPRB
            ZY2(JI) = ( ZSIG - 1. ) / ZP
            ZU(JI) = ( 6. * ( (ZY(JI+1)-ZY(JI)) / (ZX(JI+1)-ZX(JI)) &
     &                    - (ZY(JI)-ZY(JI-1)) / (ZX(JI)-ZX(JI-1)) ) &
     &                  / (ZX(JI+1)-ZX(JI-1)) - ZSIG * ZU(JI-1) ) &
     &           / ZP
         ENDDO
         DO JI = KN-1, 1, -1
           ZY2(JI) = ZY2(JI)*ZY2(JI+1) + ZU(JI)
         ENDDO
      ENDIF

!-----------------------------------------------------------------------
!  Find interval (ilo,ihi) where the target grid is inside the input grid
!-----------------------------------------------------------------------
      DO ILO = 1, KN_OUT
         IF( ZX_OUT1(ILO) >= ZX(1) ) EXIT
      ENDDO
      DO IHI = KN_OUT, 1, -1
         IF( ZX_OUT1(IHI) < ZX(KN) ) EXIT
      ENDDO

!-----------------------------------------------------------------------
!  Interpolate linearily or on cubic spline between ilo and ihi
!-----------------------------------------------------------------------
      JKLO = 1
      JKHI = 2
      DO JI = ILO, IHI
         IF( (ZX(JKLO) > ZX_OUT1(JI)) .OR. (ZX(JKHI) <= ZX_OUT1(JI)) ) THEN
            DO JK = JKLO, KN-1
               IF( (ZX(JK) <= ZX_OUT1(JI)) .AND. (ZX(JK+1) > ZX_OUT1(JI)) ) &
     &            EXIT
            ENDDO
            JKLO = JK
            JKHI = JK + 1
         ENDIF
         ZH = ZX(JKHI) - ZX(JKLO)
         ZA = ( ZX(JKHI) - ZX_OUT1(JI) ) / ZH
         ZB = ( ZX_OUT1(JI) - ZX(JKLO) ) / ZH
         PY_OUT(JI) = ZA*ZY(JKLO) + ZB*ZY(JKHI)
         IF( LL_INTERP_SPLINE ) PY_OUT(JI) = PY_OUT(JI) &
     &            + ( (ZA*ZA*ZA-ZA)*ZY2(JKLO) + (ZB*ZB*ZB-ZB)*ZY2(JKHI) )*ZH*ZH / 6.
      ENDDO

!-----------------------------------------------------------------------
!  if ext == 'extrapo', extrapolate linearly below and/or above x(n)
!-----------------------------------------------------------------------
      IF( CL_EXT == 'extrapo' .AND. (IHI < KN_OUT) ) THEN
         ZA = (ZY(KN) - ZY(KN-1)) / (ZX(KN) - ZX(KN-1))
         PY_OUT(IHI+1:KN_OUT) = PY_OUT(IHI) &
     &               + ZA * (ZX_OUT1(IHI+1:KN_OUT) - ZX_OUT1(IHI))
         IF( .NOT. LL_LOG_INTERP ) THEN
            IF( PY_OUT(IHI) > 0. ) THEN
               PY_OUT(IHI+1:KN_OUT) = MAX( PY_OUT(IHI+1:KN_OUT), 0._JPRB )
             ELSE
               PY_OUT(IHI+1:KN_OUT) = MIN( PY_OUT(IHI+1:KN_OUT), 0._JPRB )
            ENDIF
         ENDIF
      ENDIF
      IF( CL_EXT == 'extrapo' .AND. (ILO > 1) ) THEN
         ZA = (ZY(2) - ZY(1)) / (ZX(2) - ZX(1))
         PY_OUT(1:ILO-1) = PY_OUT(ILO) &
     &               + ZA * (ZX_OUT1(1:ILO-1) - ZX_OUT1(ILO))
         IF( .NOT. LL_LOG_INTERP ) THEN
            IF( PY_OUT(ILO) > 0. ) THEN
               PY_OUT(1:ILO-1) = MAX( PY_OUT(1:ILO-1), 0._JPRB )
             ELSE
               PY_OUT(1:ILO-1) = MIN( PY_OUT(1:ILO-1), 0._JPRB )
            ENDIF
         ENDIF
      ENDIF

!-----------------------------------------------------------------------
!  Get back to original order, make a last test
!-----------------------------------------------------------------------
      IF( LL_LOG_INTERP ) THEN
         IF( CL_EXT == 'extrapo' ) THEN
            PY_OUT(1:KN_OUT) = EXP( PY_OUT(1:KN_OUT) )
          ELSE
            PY_OUT(ILO:IHI) = EXP( PY_OUT(ILO:IHI) )
         ENDIF
      ENDIF
      IF( CL_EXT == 'allzero' ) THEN
         IF( ILO > 1 ) PY_OUT(1:ILO-1) = 0.
         IF( IHI < KN_OUT ) PY_OUT(IHI+1:KN_OUT) = 0.
       ELSEIF( CL_EXT == 'asbndry' ) THEN
         IF( ILO > 1 ) PY_OUT(1:ILO-1) = PY_OUT(ILO)
         IF( IHI < KN_OUT ) PY_OUT(IHI+1:KN_OUT) = PY_OUT(IHI)
      ENDIF
      IF( KN_OUT > 1 ) THEN
         IF( PX_OUT(2) < PX_OUT(1) ) PY_OUT(1:KN_OUT) = PY_OUT(KN_OUT:1:-1)
      ENDIF
      IF( PX_OUT(KN_OUT) == PX_IN(KN) ) PY_OUT(KN_OUT) = PY_IN(KN)
      IF( ALL( PY_IN > 0. ) .AND. ANY( PY_OUT < 0. ) ) THEN
         WRITE(*,*)' INTERP: Error: all input > 0., some output < 0.'
         IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
         RETURN
      ENDIF

      LD_OK = .TRUE.

IF (LHOOK) CALL DR_HOOK('BASCOE_INTERP8',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_INTERP8

END SUBROUTINE BASCOETM5_CHEM_INI 


