SUBROUTINE TM5_CHEM_INI(YGFL)

!**   DESCRIPTION 
!     ----------
!
!   TM5 routine for IFS chemistry: Checking tracer indices,
!      and initialization of 
!      - chem-rates lookup-table
!      - photolysis lookup-table
!      - chemistry budget preparations
!      - stratospheric boundary conditions for CH4
!      - stratospheric HNO3 BC  
!      - preparation of computation of heterogeneous rates for n2o5 (outdated).
!
!
!**   INTERFACE.
!     ----------
!          *CHEM_TM5* IS CALLED FROM *CHEM_MAIN*.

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
#include "abor1.intfb.h"

! chemistry scheme name - this will later also come from external input

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI',0,ZHOOK_HANDLE )

! Some checking
 CALL TRACER_IDX_CHECK(YGFL)
 
  ! Prepare / READ in photolysis table
 CALL PHOTOLYSIS_INI

 ! initialize table needed for budget evaluation
 CALL IFS_INI_BUDGET(YGFL)

 ! Calculate look up tables rate constants/henry coefficients:
 CALL RATES

 ! climatological stratospheric boundary conditions for HNO3 and CH4
 CALL BOUNDARY_HNO3

 CALL BOUNDARY_CH4STRAT

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI',1,ZHOOK_HANDLE )

CONTAINS

!       CHeck correct tracer indices
!       -----------------------------------------------------------
SUBROUTINE TRACER_IDX_CHECK(YGFL)


USE TM5_CHEM_MODULE    , ONLY : &
 & IO3,  IH2O2,  ICH4, ICO, INOX, INO3_A,IPSC, IPB210,  &
 &  IHNO3,  ICH3O2H,  ICH2O,  IPAR, IETH, IOLE, IALD2,  IPAN, &
 &  IROOH,  IORGNTR,  IISOP,  ISO2, IDMS, INH3, ISO4, INH4, &
 &  IMSA, IMGLY , IO3S, IRN222, INO,  IHO2, ICH3O2,&
 &  IOH,  INO2, INO3, IN2O5,  IHNO4,  IC2O3,  IROR, IRXPAR,&
 &  IXO2, IXO2N,  INH2, ICH3OH,IHCOOH,IMCOOH,IC2H6, &
 &  IETHOH,IC3H8,IC3H6,ITERP,IISPD,IACET,IACO2,IHYPROPO2,IIC3H7O2
  
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : TYPE_GFLD
IMPLICIT NONE

! Local parameters

! * counters
TYPE(TYPE_GFLD),INTENT(INOUT):: YGFL
INTEGER(KIND=JPIM) :: JL
LOGICAL            :: LLFOUND
REAL(KIND=JPRB)                :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRACER_IDX_CHECK',0,ZHOOK_HANDLE )
ASSOCIATE(NCHEM=>YGFL%NCHEM, YCHEM=>YGFL%YCHEM)
   DO JL = 1,NCHEM  
      LLFOUND = .FALSE.
     SELECT CASE ( TRIM( YCHEM(JL)%CNAME ) ) 
       CASE ('O3')    ; LLFOUND = ( IO3 == JL )
       CASE ('NOx')   ; LLFOUND = ( INOX ==  JL )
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
       CASE ('HNO4','HO2NO2')  ; LLFOUND = (IHNO4 == JL )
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
       CASE ('NOXA')     ; LLFOUND = .TRUE. 
       CASE ('CO_A_50')     ; LLFOUND = .TRUE. 
       CASE ('CO_A_25')     ; LLFOUND = .TRUE. 
       CASE ('PM10')     ; LLFOUND = .TRUE. 
       CASE ('PM25')     ; LLFOUND = .TRUE. 
       CASE DEFAULT
         WRITE(NULOUT,*) 'ERROR tm5_chem_ini: no matching tracer name for '//TRIM(YCHEM(JL)%CNAME)
         CALL ABOR1('tm5_chem_ini: No matching tracer name available')
     END SELECT
 
     IF (.NOT. LLFOUND ) THEN 
       WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Wrong tracer index or status for  '//TRIM(YCHEM(JL)%CNAME)
       CALL ABOR1('tm5_chem_ini: wrong tracer index tracer name')
     ENDIF   
  ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRACER_IDX_CHECK',1,ZHOOK_HANDLE )
END SUBROUTINE TRACER_IDX_CHECK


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

A1_ACET=A1_ACET*1E-18_JPRB
A2_ACET=A2_ACET*1E-17_JPRB
A4_ACET=A4_ACET*1E-15_JPRB      
      

!--------------------------------------------------------------         
!    Read and store temperature dependent cross-section values
!    
!----- extraterrestrial flux from input file ------------------
LLFILEOK=.FALSE.
INQUIRE(FILE=TRIM(CL_TM5_EXTRATERRESTRIAL),EXIST=LLFILEOK )
IF(.NOT. LLFILEOK)THEN
  WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(CL_TM5_EXTRATERRESTRIAL)
  CALL ABOR1('tm5_chem_ini: extraterrestrial inputfile does not exist.')
ELSE
  WRITE(NULOUT,*) 'INFO tm5_chem_ini: Opening TM5 file '//TRIM(CL_TM5_EXTRATERRESTRIAL) 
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
  WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(CL_TM5_AEROSOL)
  CALL ABOR1('tm5_chem_ini: aerosol inputfile does not exist.')
ELSE
  WRITE(NULOUT,*) 'INFO tm5_chem_ini: Opening TM5 file '//TRIM(CL_TM5_AEROSOL) 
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



SUBROUTINE IFS_INI_BUDGET(YGFL)

!**   DESCRIPTION 
!     ----------
!
!    routine for initializing the chemical budget information table
!
!
!
!**   INTERFACE.
!     ----------
!          *IFS_INI_BUDGET* IS CALLED FROM *TM5_CHEM_INI*.
!
USE TM5_CHEM_MODULE    , ONLY : NRR, NRJ, NREAC, IACID,IAIR,IH2O, &
 &  IO3,  IH2O2,  ICH4, ICO,  &
 &  IHNO3,  ICH3O2H,  ICH2O,  IPAR, IETH, IOLE, IALD2,  IPAN, &
 &  IROOH,  IORGNTR,  IISOP,  ISO2, IDMS, INH3, &
 &  IMGLY , IRN222, INO,  IHO2, ICH3O2,&
 &  IOH,  INO2, INO3, IN2O5,  IHNO4,  IC2O3,  IROR, IRXPAR,&
 &  IXO2, IXO2N,  INH2, ICH3OH,IHCOOH,IMCOOH,IC2H6, &
 &  IETHOH,IC3H8,IC3H6,ITERP,IISPD,IACET,IACO2,IHYPROPO2,IIC3H7O2, IO2
  
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : TYPE_GFLD

IMPLICIT NONE
! * LOCAL 
TYPE(TYPE_GFLD),INTENT(INOUT)   :: YGFL
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IFS_INI_BUDGET',0,ZHOOK_HANDLE )
ASSOCIATE(NCHEM=>YGFL%NCHEM)
IACID = NCHEM+1_JPIM
IAIR  = NCHEM+2_JPIM
IH2O  = NCHEM+3_JPIM


NRR = RESHAPE((/&
&         INO ,IHO2 ,ICH3O2,INO2  ,IHNO3,INO2 ,INO  ,INO2,IN2O5,IHNO4,&
&         INO2,IHNO4,IAIR  ,IH2O  ,IO3  ,ICO  ,IO3  ,IH2O2,ICH2O,ICH4,&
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
&         IO3   ,   INO,  INO, IOH, IOH,  IO3, INO3,  INO3,    0, IOH, &
&         IHO2  ,     0,    0,   0,  IHO2,  IOH,  IOH,   IOH,  IOH,IOH, &
&         IOH   ,IOH, IHO2,ICH3O2, IOH, IHO2,    0,     0,    0,INO3,&
&         IOH  ,   INO3,  INO, INO2,    0,IC2O3, IHO2,   IOH,    0,  0,&
&         IOH ,   IOLE, IOLE, IOH, IETH,IOH,IOH, IISOP,IISOP,INO,&
&         IXO2 ,    INO, IHO2, IPAR, IOH,  IHO2,  IOH,   IOH, INO3,IOH,&
&         IACID,    IOH,  INO, INO2,  IHO2,     0,  IO3,IOH,IOH,IHO2,&
&         ICH3O2, IC2O3, IXO2, IOH ,IOH   ,IOH,&
&         IOH,  IOH, IC3H6,IC3H6,IOH,ITERP,&
&         ITERP,  IOH, IISPD, IISPD,   0,IAIR,0,IOH, IHO2, ICH3O2, INO,&
&         IXO2,  IXO2N,  IXO2N, 0 , 0 , 0 , 0 ,INO,IHO2, &
&         INO,    IHO2/),(/NREAC,2/))

NRJ=(/ &
&         IO3,INO2,IH2O2,IHNO3,IHNO4,IN2O5,ICH2O,ICH2O, &
&         ICH3O2H,INO3,INO3,IPAN,IORGNTR,IALD2,IMGLY,IROOH, & 
&         IO2,IISPD, IACET,IACET/)
  
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('IFS_INI_BUDGET',1,ZHOOK_HANDLE )
END SUBROUTINE IFS_INI_BUDGET





SUBROUTINE BOUNDARY_HNO3
!**   DESCRIPTION 
!     ----------
!
!    routine to read file with HNO3 boundary conditions in the stratosphere
!
!
!
!**   INTERFACE.
!     ----------
!          *BOUNDARY_HNO3* IS CALLED FROM *TM5_CHEM_INI*.
!
USE TM5_CHEM_MODULE    , ONLY : UARS_HNO3_O3
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! Local parameters
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77
INTEGER(KIND=JPIM)             :: IMONTH
LOGICAL                        :: LLFILEOK
REAL(KIND=JPRB),DIMENSION(180*12)::ZUARS_DATA
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE

!TM5 uars climatology file
CHARACTER(LEN=14) :: CLTM5_UARS='uars_ratio.txt'

IF (LHOOK) CALL DR_HOOK('BOUNDARY_HNO3',0,ZHOOK_HANDLE )

!fill with dummy values
UARS_HNO3_O3 = - 999.9_JPRB

  LLFILEOK=.FALSE.
  INQUIRE(FILE=TRIM(CLTM5_UARS),EXIST=LLFILEOK )

  IF(.NOT. LLFILEOK)THEN
    WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(CLTM5_UARS)
    CALL ABOR1('tm5_chem_ini: FILE tm5_fintwb does not exist.')
  ELSE
    WRITE(NULOUT,*) 'INFO tm5_chem_ini: OPENing TM5 file '//TRIM(CLTM5_UARS) 
    OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
     & FILE=TRIM(CLTM5_UARS))
    READ(IUTMP,*) ZUARS_DATA
    CLOSE(IUTMP)
    WRITE(NULOUT,*) 'INFO TM5_chem_ini: Finished READing TM5 file '//TRIM(CLTM5_UARS) 
  ENDIF

  DO IMONTH = 1,12 
    UARS_HNO3_O3(IMONTH,:)=ZUARS_DATA(1+180*(IMONTH-1):180*(IMONTH))
  ENDDO

IF (LHOOK) CALL DR_HOOK('BOUNDARY_HNO3',1,ZHOOK_HANDLE )
END SUBROUTINE BOUNDARY_HNO3


SUBROUTINE BOUNDARY_CH4STRAT
!**   DESCRIPTION 
!     ----------
!
!    routine to read file with CH4 boundary conditions in the stratosphere
!
!
!
!**   INTERFACE.
!     ----------
!          *BOUNDARY_CH4STRAT* IS CALLED FROM *TM5_CHEM_INI*.
!
USE TM5_CHEM_MODULE    , ONLY : HALOE_CH4
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! Local parameters
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77
INTEGER(KIND=JPIM)             :: IMONTH,ILAT
LOGICAL                        :: LLFILEOK
REAL(KIND=JPRB)                :: ZHOOK_HANDLE

!TM5 HALOE CH4 climatology file
CHARACTER(LEN=17) :: CLTM5_HALOE='haloe_ch4clim.dat'

IF (LHOOK) CALL DR_HOOK('BOUNDARY_CH4STRAT',0,ZHOOK_HANDLE )

!fill with dummy values
HALOE_CH4 = - 999.9_JPRB

  LLFILEOK=.FALSE.
  INQUIRE(FILE=TRIM(CLTM5_HALOE),EXIST=LLFILEOK )

  IF(.NOT. LLFILEOK)THEN
    WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(CLTM5_HALOE)
    CALL ABOR1('tm5_chem_ini: FILE haloe_ch4clim.dat does not exist.')
  ELSE
    WRITE(NULOUT,*) 'INFO tm5_chem_ini: opening TM5 file '//TRIM(CLTM5_HALOE) 
    OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
     & FILE=TRIM(CLTM5_HALOE))
    ! Altitude 1: 45 hPa
    READ(IUTMP,*)
    DO IMONTH=1,12
      READ(IUTMP,*) (HALOE_CH4(IMONTH,ILAT,1),ILAT=1,180)
    ENDDO
    ! Altitude2: 90 hPa
    READ(IUTMP,*)
    DO IMONTH=1,12
      READ(IUTMP,*) (HALOE_CH4(IMONTH,ILAT,2),ILAT=1,180)
    ENDDO
    CLOSE(IUTMP)
    WRITE(NULOUT,*) 'INFO TM5_chem_ini: Finished reading TM5 file '//TRIM(CLTM5_HALOE) 
  ENDIF

  
  ! Conversion from ppmv to ppp
  HALOE_CH4 = HALOE_CH4*1E-6_JPRB

IF (LHOOK) CALL DR_HOOK('BOUNDARY_CH4STRAT',1,ZHOOK_HANDLE )
END SUBROUTINE BOUNDARY_CH4STRAT



SUBROUTINE RATES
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
!          *RATES* IS CALLED FROM *TM5_CHEM_INI*.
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
  &  HENRY, RATES_LUT, NTEMP, NTLOW, &
  &  IH2O2, IHNO3, ICH3O2H, ICH2O, IROOH, IORGNTR, ISO4, INH4, IMSA, ISO2, INH3, IO3, & 
  &  IMGLY, IALD2, IHCOOH, ICH3OH, IMCOOH, IETHOH, IO3S, IACET
  
USE PARKIND1  ,ONLY : JPIM,JPRB, JPRM
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

! local
INTEGER(KIND=JPIM) ::  ITEMP,IK
REAL(KIND=JPRB)    ::  ZTREC,ZT3REC,ZTEMP,ZKH1,ZKH2
REAL(KIND=JPRB)    ::  ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('RATES',0,ZHOOK_HANDLE )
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

IF (LHOOK) CALL DR_HOOK('RATES',1,ZHOOK_HANDLE )

END SUBROUTINE RATES


FUNCTION ZFARR(PRX1,PER,PTREC)
  !------------------------------------------------------------------
  !
  !****  ZFARR calculation of Arrhenius expression for rate constants
  !
  !------------------------------------------------------------------
  !
  IMPLICIT NONE
  REAL(KIND=JPRB)            :: ZFARR
  ! Note: these don't have KIND=JPRB
  REAL(KIND=JPRB),INTENT(IN) :: PRX1,PER
  REAL(KIND=JPRB),INTENT(IN) :: PTREC
  !
  ZFARR=PRX1*EXP(PER*PTREC)
  !
END FUNCTION ZFARR

END SUBROUTINE TM5_CHEM_INI 


