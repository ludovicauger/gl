SUBROUTINE TM5_CHEM_INI 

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



USE PARKIND1  ,ONLY : JPIM, JPRM, JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT 
USE TM5_CHEM_MODULE, ONLY: xmn2o5,xmnh3



IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

!INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KLEV


! * LOCAL 
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
REAL(KIND=JPRB),PARAMETER       :: gam_n2o5=0.04,gam_nh3=0.1   !heterogeneous removal rates 


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
#include "abor1.intfb.h"

! chemistry scheme name - this will later also come from external input

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI',0,ZHOOK_HANDLE )

! Some checking
 CALL TRACER_IDX_CHECK
 
  ! Prepare / READ in photolysis table
 CALL PHOTOLYSIS_INI

 ! initialize table needed for budget evaluation
 CALL IFS_INI_BUDGET

 ! Calculate look up tables rate constants/henry coefficients:
 CALL RATES

 CALL CALCHETNEW1(gam_n2o5,xmn2o5,1_JPIM)
 CALL CALCHETNEW1(gam_nh3 ,xmnh3 ,2_JPIM)

 ! climatological stratospheric boundary conditions for HNO3 and CH4
 CALL BOUNDARY_HNO3

 CALL BOUNDARY_CH4STRAT

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI',1,ZHOOK_HANDLE )
END SUBROUTINE TM5_CHEM_INI 



!       CHeck correct tracer indices
!       -----------------------------------------------------------
SUBROUTINE TRACER_IDX_CHECK


USE TM5_CHEM_MODULE    , ONLY : &
 & io3,  ih2o2,  ich4, ico, inox, ino3_a,ipsc, ipb210,  &
 &  ihno3,  ich3o2h,  ich2o,  ipar, ieth, iole, iald2,  ipan, &
 &  irooh,  iorgntr,  iisop,  iso2, idms, inh3, iso4, inh4, &
 &  imsa, imgly , io3s, irn222, ino,  iho2, ich3o2,&
 &  ioh,  ino2, ino3, in2o5,  ihno4,  ic2o3,  iror, irxpar,&
 &  ixo2, ixo2n,  inh2, ich3oh,ihcooh,imcooh,ic2h6, &
 &  iethoh,ic3h8,ic3h6,iterp,iispd,iacet,iaco2,ihypropo2,iic3h7o2
  
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM  , JPRB
USE YOM_YGFL           , ONLY : NCHEM , YCHEM
USE CHEM_MIX           , ONLY : LCHEM_NOXADV  
USE YOMHOOK            ,ONLY  : LHOOK,   DR_HOOK
IMPLICIT NONE

! Local parameters

! * counters
INTEGER(KIND=JPIM) :: JL
LOGICAL            :: LLFOUND
REAL(KIND=JPRB)                :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRACER_IDX_CHECK',0,ZHOOK_HANDLE )
   DO JL = 1,NCHEM  
      LLFOUND = .FALSE.
     SELECT CASE ( TRIM( YCHEM(JL)%CNAME ) ) 
       CASE ('O3')    ; LLFOUND = ( io3 == JL )
       CASE ('NOx')   ; LLFOUND = ( inox ==  JL )
       CASE ('H2O2')  ; LLFOUND = (ih2o2 == JL ) 
       CASE ('CH4')   ; LLFOUND = (ich4 == JL )
       CASE ('CO')    ; LLFOUND = (ico == JL )
       CASE ('HNO3')  ; LLFOUND = (ihno3 == JL )
       CASE ('CH3OOH'); LLFOUND = (ich3o2h == JL )
       CASE ('CH2O')  ; LLFOUND = (ich2o == JL )
       CASE ('PAR')   ; LLFOUND = (ipar == JL )
       CASE ('ETH','C2H4')   ; LLFOUND = (ieth == JL )
       CASE ('OLE')   ; LLFOUND = (iole == JL )
       CASE ('ALD2')  ; LLFOUND = (iald2 == JL)
       CASE ('PAN')   ; LLFOUND = (ipan == JL )
       CASE ('ROOH')  ; LLFOUND = (irooh == JL)
       CASE ('ORGNTR','ONIT'); LLFOUND = (iorgntr == JL )
       CASE ('ISOP','C5H8')  ; LLFOUND = (iisop == JL )
       CASE ('SO2')   ; LLFOUND = (iso2 == JL )
       CASE ('DMS')   ; LLFOUND = (idms == JL )
       CASE ('NH3')   ; LLFOUND = (inh3 == JL )
       CASE ('SO4')   ; LLFOUND = (iso4 == JL )
       CASE ('NH4')   ; LLFOUND = (inh4 == JL )
       CASE ('MSA')   ; LLFOUND = (imsa == JL )
       CASE ('MGLY','CH3COCHO')  ; LLFOUND = (imgly == JL )
       CASE ('O3S')   ; LLFOUND = (io3s == JL )
       CASE ('Rn')    ; LLFOUND = (irn222 == JL )
       CASE ('Pb')    ; LLFOUND = (ipb210 == JL )
       CASE ('NO')    ; LLFOUND = (ino == JL )
       CASE ('HO2')   ; LLFOUND = (iho2 == JL )
       CASE ('CH3O2') ; LLFOUND = (ich3o2 == JL )
       CASE ('OH')    ; LLFOUND = (ioh == JL )
       CASE ('NO2')   ; LLFOUND = (ino2 == JL )
       CASE ('NO3')   ; LLFOUND = (ino3 == JL )
       CASE ('N2O5')  ; LLFOUND = (in2o5 == JL )
       CASE ('HNO4','HO2NO2')  ; LLFOUND = (ihno4 == JL )
       CASE ('C2O3')  ; LLFOUND = (ic2o3 == JL )
       CASE ('ROR')   ; LLFOUND = (iror == JL )
       CASE ('RXPAR') ; LLFOUND = (irxpar == JL )
       CASE ('XO2')   ; LLFOUND = (ixo2 == JL )
       CASE ('XO2N')  ; LLFOUND = (ixo2n == JL )
       CASE ('NH2')   ; LLFOUND = (inh2 == JL )
       CASE ('PSC')   ; LLFOUND = (ipsc == JL )
       CASE ('CH3OH')   ; LLFOUND = (ich3oh == JL )
       CASE ('HCOOH')   ; LLFOUND = (ihcooh == JL )
       CASE ('MCOOH')   ; LLFOUND = (imcooh == JL )
       CASE ('C2H6')   ; LLFOUND = (ic2h6 == JL )
       CASE ('ETHOH','C2H5OH')   ; LLFOUND = (iethoh == JL )
       CASE ('C3H8')   ; LLFOUND = (ic3h8 == JL )
       CASE ('C3H6')   ; LLFOUND = (ic3h6 == JL )
       CASE ('TERP','C10H16')   ; LLFOUND = (iterp == JL )
       CASE ('ISPD')   ; LLFOUND = (iispd == JL )
       CASE ('NO3_A')  ; LLFOUND = (ino3_a == JL )
       CASE ('ACET','CH3COCH3')    ; LLFOUND = (iacet == JL )
       CASE ('ACO2')     ; LLFOUND = (iaco2 == JL )
       CASE ('HYPROPO2') ; LLFOUND = (ihypropo2 == JL )
       CASE ('IC3H7O2')  ; LLFOUND = (iIC3H7O2 == JL )
       CASE ('NOXA')     ; LLFOUND = .TRUE. 
       CASE ('CO_A_50')     ; LLFOUND = .TRUE. 
       CASE ('CO_A_25')     ; LLFOUND = .TRUE. 
       CASE ('PM10')     ; LLFOUND = .TRUE. 
       CASE ('PM25')     ; LLFOUND = .TRUE. 
       CASE DEFAULT
         WRITE(nulout,*) 'ERROR tm5_chem_ini: no matching tracer name for '//TRIM(YCHEM(JL)%CNAME)
         CALL ABOR1('tm5_chem_ini: No matching tracer name available')
     END SELECT
 
     IF (.NOT. LLFOUND ) THEN 
       WRITE(nulout,*) 'ERROR tm5_chem_ini: Wrong tracer index or status for  '//TRIM(YCHEM(JL)%CNAME)
       CALL ABOR1('tm5_chem_ini: wrong tracer index tracer name')
     ENDIF   
  ENDDO

IF (LHOOK) CALL DR_HOOK('TRACER_IDX_CHECK',1,ZHOOK_HANDLE )
 END SUBROUTINE TRACER_IDX_CHECK


!       Initialize new photolysis routine
!       -----------------------------------------------------------
SUBROUTINE PHOTOLYSIS_INI
USE TM5_PHOTOLYSIS_NEW , ONLY : WAVE_FULL, DWAVE_FULL, WAVE, DWAVE, MAXWAV,  &
     &   NWAV_NO2,NWAV_CO,NWAV_HNO3,NWAV_O3,NWAV_PAN,NWAV_H2O2,NWAV_N2O5,NWAV_CH2O,&
     &   NWAV_NO3,NWAV_ACET, &
     &   CS_RAY, PHI0, RD, FLUX, NTEMP_MAX, &
     &   xs_o3_look,xs_hno3_look,xs_pan_look,qy_o3_look,xs_h2o2_look, &
     &   xs_n2o5_look,xs_no2_look,qy_no2_look,qy_co_look,xs_no3_look, xs_ch2o_look, &
     &   a1_acet,a2_acet,a3_acet,a4_acet, &
     &   SCA,ABS_EFF, GFAC, EXT , PN_REF 
  
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! Local parameters
INTEGER(KIND=JPIM), PARAMETER  :: iutmp=77
INTEGER(KIND=JPIM)             :: IK, IWAV, JL
REAL(KIND=JPRB)                :: ZWL,ZX
LOGICAL                        :: llfileok
REAL(KIND=JPRB)                :: ZHOOK_HANDLE

!TM5 photolysis info file
CHARACTER(LEN=27) :: tm5_photo_lookup='tropo_look_up_cbmhybrid.dat'
!TM5 extraterrestrial flux:
CHARACTER(LEN=21) :: tm5_extraterrestrial='OMI.data.extraterrest'
!TM5 aerosol:
CHARACTER(LEN=18) :: tm5_aerosol='aerosol_reduce.dat'
#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('PHOTOLYSIS_INI',0,ZHOOK_HANDLE )

DO IK=1,13 
  WAVE_FULL(IK)=1./(56250.-500.*IK) 
ENDDO 
          
DO IK=14,45 
 WAVE_FULL(IK)=1./(49750.-(IK-13)*500.) 
ENDDO 

DO IK=46,68 
  WAVE_FULL(IK)=(266.+(IK-13))*1.e-7 
ENDDO 

DO IK=69,71 
  WAVE_FULL(IK)=(320.5+2.*(IK-68))*1.e-7 
ENDDO 
DO IK=72,176 
  WAVE_FULL(IK)=(325.+5.*(IK-71))*1.e-7 
ENDDO 
   
DO IK=2,MAXWAV-1 
   DWAVE_FULL(IK)=0.5*(WAVE_FULL(IK+1)-WAVE_FULL(IK-1))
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
                                                                        
do  IK=1,MAXWAV           
  ZWL=wave(IK)*1.e4      
  ZX=0.389*ZWL+0.09426/ZWL-0.3228      
  CS_RAY(IK)=4.02e-28/ZWL**(4.+ZX)     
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
     PHI0(IK) = 8.15e-9_JPRB * exp(7131._JPRB/wave(IK+37_JPIM)*1.e-7_JPRB)
  ENDIF
  RD(IK)   = 7.34e-9_JPRB * exp(8793._JPRB/wave(IK+37_JPIM)*1.e-7_JPRB)
ENDDO  
      
DO IK = 40,52
  PHI0(IK) = 3.63e-7_JPRB * exp(5693._JPRB/wave(IK+37_JPIM)*1.e-7_JPRB) 
  RD(IK)   = 1.93e4_JPRB*exp(-5639._JPRB/wave(IK+37_JPIM)*1.e-7_JPRB)
ENDDO  
   
!--------------------------------------------------------------         
!    Read and store temperature dependent cross-section values
!--------------------------------------------------------------         
llfileok=.false.
INQUIRE(FILE=TRIM(tm5_photo_lookup),EXIST=llfileok )
IF(.NOT. llfileok)THEN
  WRITE(nulout,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(tm5_photo_lookup)
  CALL ABOR1('tm5_chem_ini: photo inputfile does not exist.')
ELSE
  WRITE(nulout,*) 'INFO tm5_chem_ini: Opening TM5 file '//TRIM(tm5_photo_lookup) 
  OPEN(iutmp,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(tm5_photo_lookup))          

READ(iutmp,*)
READ(iutmp,*)  
READ(iutmp,*)
DO IK=1,NTEMP_MAX
  READ(iutmp,*) (xs_o3_look(IWAV,IK),IWAV=1,MAXWAV)
ENDDO
READ(iutmp,*)
DO IK=1,NTEMP_MAX
  READ(iutmp,*) (xs_no2_look(IWAV,IK),IWAV=1,NWAV_NO2)
ENDDO 
READ(iutmp,*)
DO IK=1,NTEMP_MAX
  READ(iutmp,*) (xs_hno3_look(IWAV,IK),IWAV=1,NWAV_HNO3)
ENDDO 
READ(iutmp,*)
DO IK=1,NTEMP_MAX
  READ(iutmp,*) (xs_h2o2_look(IWAV,IK),IWAV=1,NWAV_H2O2)
ENDDO 
READ(iutmp,*)
DO IK=1,NTEMP_MAX
 READ(iutmp,*) (xs_n2o5_look(IWAV,IK),IWAV=1,NWAV_N2O5)
ENDDO 
READ(iutmp,*)
DO IK=1,NTEMP_MAX
 READ(iutmp,*) (xs_ch2o_look(IWAV,IK),IWAV=1,NWAV_CH2O)
ENDDO
READ(iutmp,*)
DO IK=1,NTEMP_MAX
 READ(iutmp,*) (xs_pan_look(IWAV,IK),IWAV=1,NWAV_PAN)
ENDDO
READ(iutmp,*)
DO IK=1,NTEMP_MAX
 READ(iutmp,*) (xs_no3_look(IWAV,IK),IWAV=1,NWAV_NO3)
ENDDO
READ(iutmp,*)
DO IK=1,NTEMP_MAX
 READ(iutmp,*) (qy_o3_look(IWAV,IK),IWAV=1,NWAV_O3)
ENDDO 
READ(iutmp,*)
DO IK=1,NTEMP_MAX
  READ(iutmp,*)(qy_no2_look(IWAV,IK),IWAV=1,NWAV_NO2)
ENDDO
READ(iutmp,*)
DO IK=1,NTEMP_MAX
  READ(iutmp,*)(qy_co_look(IWAV,IK),IWAV=1,NWAV_CO)
ENDDO
READ(iutmp,*)
DO IK=1,NTEMP_MAX
  READ(iutmp,*)(a1_acet(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO
READ(iutmp,*)
DO IK=1,NTEMP_MAX
  READ(iutmp,*)(a2_acet(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO
READ(iutmp,*)
DO IK=1,NTEMP_MAX
  READ(iutmp,*)(a3_acet(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO
READ(iutmp,*)
DO IK=1,NTEMP_MAX
  READ(iutmp,*)(a4_acet(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO      
CLOSE(iutmp)
 
ENDIF
      
! put constants in correct units

a1_acet=a1_acet*1e-18
a2_acet=a2_acet*1e-17
a4_acet=a4_acet*1e-15      
      

!--------------------------------------------------------------         
!    Read and store temperature dependent cross-section values
!    
!----- extraterrestrial flux from input file ------------------
llfileok=.false.
INQUIRE(FILE=TRIM(tm5_extraterrestrial),EXIST=llfileok )
IF(.NOT. llfileok)THEN
  WRITE(nulout,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(tm5_extraterrestrial)
  CALL ABOR1('tm5_chem_ini: extraterrestrial inputfile does not exist.')
ELSE
  WRITE(nulout,*) 'INFO tm5_chem_ini: Opening TM5 file '//TRIM(tm5_extraterrestrial) 
  OPEN(iutmp,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(tm5_extraterrestrial))          
  READ(iutmp,*)            
  READ(iutmp,*) FLUX
  CLOSE(iutmp)
ENDIF

      
!************************************************************************** 
!     aerosol data from: "Models for Aerosols of the Lower Atmosphere   
!     and the Effects of Humidity Variations on their Optical Properties
!     E. P. Shettle and R. W. Fenn (1979), Environmental Research Paper 
!     No. 676        
!************************************************************************** 
llfileok=.false.
INQUIRE(FILE=TRIM(tm5_aerosol),EXIST=llfileok )
IF(.NOT. llfileok)THEN
  WRITE(nulout,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(tm5_aerosol)
  CALL ABOR1('tm5_chem_ini: aerosol inputfile does not exist.')
ELSE
  WRITE(nulout,*) 'INFO tm5_chem_ini: Opening TM5 file '//TRIM(tm5_aerosol) 
  OPEN(iutmp,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(tm5_aerosol))          
  DO JL = 1,4
    READ(iutmp,*)
    DO IK = 1,8
      READ(iutmp,*)
      READ(iutmp,'(6(1X,F7.5))')(EXT(IWAV,IK,JL),IWAV=1,MAXWAV) 
      READ(iutmp,'(6(1X,F7.5))')(ABS_EFF(IWAV,IK,JL),IWAV=1,MAXWAV)
      READ(iutmp,'(6(1X,F7.5))')(GFAC(IWAV,IK,JL),IWAV=1,MAXWAV)
      DO IWAV=1,MAXWAV
        SCA(IWAV,IK,JL) = EXT(IWAV,IK,JL) - ABS_EFF(IWAV,IK,JL)
      ENDDO
    ENDDO
  ENDDO
  CLOSE(iutmp) 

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

WRITE(nulout,*) 'INFO tm5_chem_ini: Finished reading TM5 photolysis input files ' 


IF (LHOOK) CALL DR_HOOK('PHOTOLYSIS_INI',1,ZHOOK_HANDLE )
END SUBROUTINE PHOTOLYSIS_INI



SUBROUTINE IFS_INI_BUDGET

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
USE TM5_CHEM_MODULE    , ONLY : NRR, NREAC, IACID,IAIR,IH2O, &
 & io3,  ih2o2,  ich4, ico,  &
 &  ihno3,  ich3o2h,  ich2o,  ipar, ieth, iole, iald2,  ipan, &
 &  irooh,  iorgntr,  iisop,  iso2, idms, inh3, iso4, inh4, &
 &  imsa, imgly , io3s, irn222, ino,  iho2, ich3o2,&
 &  ioh,  ino2, ino3, in2o5,  ihno4,  ic2o3,  iror, irxpar,&
 &  ixo2, ixo2n,  inh2, ich3oh,ihcooh,imcooh,ic2h6, &
 &  iethoh,ic3h8,ic3h6,iterp,iispd,iacet,iaco2,ihypropo2,iIc3h7o2
  
USE YOMLUN             , ONLY : NULOUT
USE YOM_YGFL           , ONLY : NCHEM
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            ,ONLY  : LHOOK,   DR_HOOK

IMPLICIT NONE
! * LOCAL 
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('IFS_INI_BUDGET',0,ZHOOK_HANDLE )

IACID = NCHEM+1_JPIM
IAIR  = NCHEM+2_JPIM
IH2O  = NCHEM+3_JPIM


NRR = RESHAPE((/ &
&         ino ,iho2 ,ich3o2,ino2  ,ioh ,ino2 ,ino  ,ino2,in2o5,ihno4,&
&         ino2,ihno4,iair  ,ih2o  ,io3 ,ico  ,io3  ,ih2o2,ich2o,ich4, &
&         ioh ,ioh  ,ich3o2,ich3o2,iho2,iho2 ,in2o5,in2o5,ioh  ,ich2o,&
&         iald2,iald2,ic2o3,ic2o3,ipan,ic2o3,ic2o3 ,ipar ,iror ,iror,&
&         ioh, io3,  ino3,  ioh,  io3,  ioh  ,ioh  ,io3  ,ino3 ,ixo2,&
&         ixo2,ixo2n,ixo2,irxpar,iorgntr,ixo2n,idms,idms ,idms, iso2,&
&         inh3,inh3, inh2,  inh2,inh2,  inh2,  inh2,ioh  ,ioh  ,ino3,&
&         ino3,ino3 ,ino3  ,ioh ,ioh   ,ioh,&
&         ioh ,ioh  ,io3   ,ino3,ioh  ,io3,&
&         ino3,ioh,io3,ino3,irn222, io3,iair,iacet,iaco2,iaco2,iaco2,&
&         iaco2,ixo2,ixo2n, in2o5 , iho2, ino3, iho2, iIC3H7O2, iIC3H7O2,&
&         ihypropo2,ihypropo2,&
       !second reaction partner (if monmolecular = 0)
&         io3   ,   ino,  ino, ioh, ihno3,  io3, ino3,  ino3,    0, ioh, &
&         iho2  ,     0,    0,   0,  iho2,  ioh,  ioh,   ioh,  ioh,ioh, &
&         ich3o2h,irooh, iho2,ich3o2, ioh, iho2,    0,     0,    0,ino3,&
&         ioh  ,   ino3,  ino, ino2,    0,ic2o3, iho2,   ioh,    0,  0,&
&         iole ,   iole, iole, ieth, ieth,imgly,iisop, iisop,iisop,ino,&
&         ixo2 ,    ino, iho2, ipar, ioh,  iho2,  ioh,   ioh, ino3,ioh,&
&         iacid,    ioh,  ino, ino2,  iho2,     0,  io3,ich3oh,ihcooh,iho2,&
&         ich3o2, ic2o3, ixo2, imcooh,ic2h6,iethoh,&
&         ic3h8,  ic3h6, ic3h6,ic3h6,iterp,iterp,&
&         iterp,  iispd, iispd, iispd,   0,iair,0,ioh, iho2, ich3o2, ino,&
&         ixo2,  ixo2n,  ixo2n, 0 , 0 , 0 , 0 ,ino,iho2, &
&         ino,    iho2/),(/NREAC,2/))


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
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! Local parameters
INTEGER(KIND=JPIM), PARAMETER  :: iutmp=77
INTEGER(KIND=JPIM)             :: IMONTH
LOGICAL                        :: llfileok
REAL(KIND=JPRB),DIMENSION(180*12)::ZUARS_DATA
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE

!TM5 uars climatology file
CHARACTER(LEN=14) :: cltm5_uars='uars_ratio.txt'

IF (LHOOK) CALL DR_HOOK('BOUNDARY_HNO3',0,ZHOOK_HANDLE )

!fill with dummy values
uars_hno3_o3 = - 999.9_JPRB

  llfileok=.false.
  INQUIRE(FILE=TRIM(cltm5_uars),EXIST=llfileok )

  IF(.NOT. llfileok)THEN
    WRITE(nulout,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(cltm5_uars)
    CALL ABOR1('tm5_chem_ini: FILE tm5_fintwb does not exist.')
  ELSE
    WRITE(nulout,*) 'INFO tm5_chem_ini: OPENing TM5 file '//TRIM(cltm5_uars) 
    OPEN(iutmp,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
     & FILE=TRIM(cltm5_uars))
    READ(iutmp,*) ZUARS_DATA
    CLOSE(iutmp)
    WRITE(nulout,*) 'INFO TM5_chem_ini: Finished READing TM5 file '//TRIM(cltm5_uars) 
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
INTEGER(KIND=JPIM), PARAMETER  :: iutmp=77
INTEGER(KIND=JPIM)             :: IMONTH,ILAT
LOGICAL                        :: llfileok
REAL(KIND=JPRB)                :: ZHOOK_HANDLE

!TM5 HALOE CH4 climatology file
CHARACTER(LEN=17) :: cltm5_haloe='haloe_ch4clim.dat'

IF (LHOOK) CALL DR_HOOK('BOUNDARY_CH4STRAT',0,ZHOOK_HANDLE )

!fill with dummy values
HALOE_CH4 = - 999.9_JPRB

  llfileok=.false.
  INQUIRE(FILE=TRIM(cltm5_haloe),EXIST=llfileok )

  IF(.NOT. llfileok)THEN
    WRITE(nulout,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(cltm5_haloe)
    CALL ABOR1('tm5_chem_ini: FILE haloe_ch4clim.dat does not exist.')
  ELSE
    WRITE(nulout,*) 'INFO tm5_chem_ini: opening TM5 file '//TRIM(cltm5_haloe) 
    OPEN(iutmp,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
     & FILE=TRIM(cltm5_haloe))
    ! Altitude 1: 45 hPa
    READ(iutmp,*)
    DO IMONTH=1,12
      READ(iutmp,*) (HALOE_CH4(IMONTH,ILAT,1),ILAT=1,180)
    ENDDO
    ! Altitude2: 90 hPa
    READ(iutmp,*)
    DO IMONTH=1,12
      READ(iutmp,*) (HALOE_CH4(IMONTH,ILAT,2),ILAT=1,180)
    ENDDO
    CLOSE(iutmp)
    WRITE(nulout,*) 'INFO TM5_chem_ini: Finished reading TM5 file '//TRIM(cltm5_haloe) 
  ENDIF

  
  ! Conversion from ppmv to ppp
  HALOE_CH4 = HALOE_CH4*1e-6_JPRB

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
  &  KC82,  KC83,  KC84, KC85,  Kdmsoha ,  Kdmsohb,  Kdmsno3 ,  &
  &  Knh3oh ,  Knh2no  ,  Knh2no2 ,  Knh2ho2 ,  Knh2o2 ,  Knh2o3  ,  kohch3oh,&
  &  kohhcooh,  kohmcooh,  kohc2h6 ,  &
  &  kohethoh,  kohc3h8 ,  ko3c3h6 ,  kno3c3h6,&
  &  kohterp ,  ko3terp ,  kno3terp, &
  &  KNO2OHA ,  KNO2OHB ,  KOHHNO3A,  KOHHNO3B,  KOHHNO3C,&
  &  KNO2NO3A,  KNO2NO3B,  KNO2HO2A,  KNO2HO2B,  KHO2HO2A,  KHO2HO2B,  KHO2HO2C,  KC47A,&
  &  KC47B,  KC48A,  KC48B,  KC61A,  KC61B,  kso2oha,  kso2ohb,  kdmsohc ,&
  &  kcooha ,  kcoohb,  kcoohc ,  kcoohd,  kohmcho ,  kohmch2cho,  kno3mcho,  kno3mch2cho,&
  &  kohmvk  ,  kohole  ,  kohmacr ,  ko3mvk  ,  ko3ole  ,  ko3macr ,  kno3ole ,  kohc3h6a    ,  kohc3h6b, &
  &  kohaceta,kohacetb,kaco2ho2,kaco2mo2,kaco2no, &
  &  kaco2xo2,kxo2xo2n,kxo2n, ko3po2,ko3po3, &
  &  knohypropo2,kho2hypropo2,knoic3h7o2,kho2ic3h7o2, &
  &  HENRY, RATES_LUT, ntemp, ntlow, &
  &  ih2o2, ihno3, ich3o2h, ich2o, irooh, iorgntr, iso4, inh4, imsa, iso2, inh3, io3, & 
  &  imgly, iald2, ihcooh, ich3oh, imcooh, iethoh, io3s, iacet
  
USE PARKIND1  ,ONLY : JPIM,JPRB, JPRM
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

! local
INTEGER(KIND=JPIM) ::  itemp,IK,i
REAL(KIND=JPRB)    ::  ztrec,zt3rec,ztemp,ZKH1,ZKH2
REAL(KIND=JPRB)    ::  ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('RATES',0,ZHOOK_HANDLE )
! start
! JEW : updated rates JPL(2006), incl. Evaluation Number 15 (March, 2006)
!    
DO IK=1,ntemp
   itemp=IK+ntlow
   ztemp=float(itemp)
   ztrec=1./float(itemp)
   zt3rec=300./float(itemp)
   !JEW: changed to JPL2006 
   rates_lut(knoo3,IK)=zfarr(3.e-12,-1500.,ztrec)
   !JEW: changed to JPL2006   
   rates_lut(kho2no,IK)=zfarr(3.5e-12,250.,ztrec)
   !JEW: changed to JPL2006  
   rates_lut(kno2oha,IK)=1.8e-30*zt3rec**3.0
   rates_lut(kno2ohb,IK)=2.8e-11
   rates_lut(kohhno3a,IK)=zfarr(2.41e-14,460.,ztrec)    !!!wp!!! new ravi
   rates_lut(kohhno3b,IK)=zfarr(6.51e-34,1335.,ztrec)   !!!wp!!! new ravi
   rates_lut(kohhno3c,IK)=zfarr(2.69e-17,2199.,ztrec)   !!!wp!!! new ravi
   rates_lut(kno2o3,IK)=zfarr(1.2e-13,-2450.,ztrec)
   rates_lut(knono3,IK)=zfarr(1.5e-11,170.,ztrec)
   !JEW: changed to JPL2006  
   rates_lut(kno2no3a,IK)=2.0e-30*zt3rec**4.4
   rates_lut(kno2no3b,IK)=1.4e-12*zt3rec**0.7
   !JEW: changed to JPL2006 
   rates_lut(kn2o5,IK)=zfarr(2.7e-27,11000.,ztrec)
   rates_lut(khno4oh,IK)=zfarr(1.3e-12,380.,ztrec)
   !JEW: changed to JPL2006  
   rates_lut(kno2ho2a,IK)=2.0e-31*zt3rec**3.4
   rates_lut(kno2ho2b,IK)=2.9e-12*zt3rec**1.1
   rates_lut(khno4m,IK)=zfarr(2.1e-27,10900.,ztrec)
   !JEW: changed to JPL2006  
   rates_lut(kodm,IK)=.2095*zfarr(3.3e-11,55.,ztrec)+ &
    &  .7808*zfarr(2.15e-11,110.,ztrec)
   !JEW: changed to JPL2006
   rates_lut(kh2ood,IK)=zfarr(1.63e-10,60.,ztrec)
   rates_lut(ko3ho2,IK)=zfarr(1.0e-14,-490.,ztrec)
   rates_lut(ko3oh,IK)=zfarr(1.7e-12,-940.,ztrec)
   !JEW: changed to JPL2006  
   rates_lut(khpoh,IK)=1.8e-12
   !JEW: changed to JPL2006  
   rates_lut(kfrmoh,IK)=zfarr(5.5e-12,125.,ztrec)
   !JEW: changed to JPL2006  
   rates_lut(kch4oh,IK)=zfarr(2.45e-12,-1775.,ztrec)
   rates_lut(kcooha,IK)=5.9e-33*zt3rec**1.4
   rates_lut(kcoohb,IK)=1.1e-12*zt3rec**(-1.3)
   rates_lut(kcoohc,IK)=1.5e-13*zt3rec**(-0.6)
   rates_lut(kcoohd,IK)=2.1e9*zt3rec**(-6.1)
   !JEW: changed to JPL2006  
   rates_lut(kohmper,IK)=zfarr(3.8e-12,200.,ztrec)
!   rates_lut(kohrooh,IK)=zfarr(3.01e-12,190.,ztrec) ! CB05
!
! modified according to the findings of Archibald et al., AE, 2011.
! the lifetime of ROOH is too long in CB05 compared to other mechanisms
! therefore reduce
!      
   rates_lut(kohrooh,IK)=2.0e-11
   rates_lut(kho2oh,IK)=zfarr(4.8e-11,250.,ztrec)
   rates_lut(kh2oh,IK)=zfarr(2.8e-12,-1800.,ztrec)
   !JEW: changed to JPL2006  
   rates_lut(kmo2ho2,IK)=zfarr(4.1e-13,750.,ztrec)
   rates_lut(kmo2no,IK)=zfarr(2.8e-12,300.,ztrec)      
   rates_lut(kmo2mo2,IK)=zfarr(9.5e-14,390.,ztrec)     
   !JEW: changed to JPL2006  
   rates_lut(kho2ho2a,IK)=zfarr(3.5e-13,430.,ztrec)
   rates_lut(kho2ho2b,IK)=zfarr(1.7e-33,1000.,ztrec)
   rates_lut(kho2ho2c,IK)=zfarr(1.4e-21,2200.,ztrec)
   rates_lut(kc41,IK)=5.8e-16
   rates_lut(kc46,IK)=zfarr(8.1e-12,270.,ztrec)
   ! from IUPAC (Atkinson et al, 2006)       
   rates_lut(kc47a,IK)=2.7e-28*zt3rec**7.1
   rates_lut(kc47b,IK)=1.2e-11*zt3rec**0.9
   rates_lut(kc48a,IK)=zfarr(4.9e-3,-12100.,ztrec)
   rates_lut(kc48b,IK)=zfarr(5.4e16,-13830.,ztrec)
   !JEW: changed to JPL2006 
   rates_lut(kc49,IK)=zfarr(2.9e-12,500.,ztrec)
   rates_lut(kc50,IK)=zfarr(4.3e-13,1040.,ztrec)
   !------------------------------------------------------  
   rates_lut(kc52,IK)=8.1e-13
   rates_lut(kc53,IK)=zfarr(1.e15,-8000.,ztrec)
   rates_lut(kc54,IK)=1.6e3
   !JEW: changed to JPL2006
   rates_lut(kc57,IK)=zfarr(5.4e-12,-610.,ztrec)
   !JEW: changed to JPL2006  
   rates_lut(kc58,IK)=zfarr(8.5e-16,1520.,ztrec)
   rates_lut(kc59,IK)=zfarr(4.6e-14,400.,ztrec)
   !JEW: changed to JPL2006  
   rates_lut(kc61a,IK)=1.e-28*zt3rec**4.5
   rates_lut(kc61b,IK)=8.8e-12*zt3rec**0.85
   !JEW: changed to JPL2006  
   rates_lut(kc62,IK)=zfarr(1.2e-14,-2630.,ztrec)
   !JEW: changed to IUPAC2004    
   rates_lut(kc73,IK)=1.5e-11 ! IUPAC
   rates_lut(kc76,IK)=zfarr(2.7e-11,390.,ztrec) ! IUPAC 2009
   rates_lut(kc77,IK)=zfarr(1.04e-14,-1995.,ztrec) ! IUPAC
   rates_lut(kc78,IK)=zfarr(3.15e-12,-450.,ztrec) ! IUPAC
   !JEW: changed to JPL2006  
   rates_lut(kc79,IK)=zfarr(2.6e-12,365.,ztrec)
   rates_lut(kc80,IK)=zfarr(1.6e-12,-2200.,ztrec)
   rates_lut(kc81,IK)=zfarr(2.6e-12,365.,ztrec) !CB05   
   rates_lut(kc82,IK)=zfarr(7.5e-13,700.,ztrec) ! CB05
   rates_lut(kc83,IK)=8.e-11
   rates_lut(kc84,IK)=zfarr(5.9e-13,-360.,ztrec) ! CB05 temp dep
   rates_lut(kc85,IK)=zfarr(8.0e-12,-2060.,ztrec) ! CB05
   rates_lut(KO3PO2,IK)=6.0e-34*zt3rec**2.4
   rates_lut(KO3PO3,IK)=zfarr(8.0e-12,-2060.,ztrec)       

   ! sulfur and ammonia gas phase reactions
   ! the hynes et al. parameterisation is replaced by chin et al. 1996

   !JEW: changed to JPL2006
   rates_lut(kdmsoha,IK)= 1.11e-11*exp(-253./ztemp)
   rates_lut(kdmsohb,IK)=1.0e-39*exp(5820./ztemp)
   rates_lut(kdmsohc,IK)=5.0e-30*exp(6280./ztemp)
   rates_lut(kdmsno3,IK)=zfarr(1.9e-13,500.,ztrec)!at 298 1.01e-12
   !JEW: changed to JPL2006  
   rates_lut(kso2oha,IK)=3.3e-31*zt3rec**4.3
   rates_lut(kso2ohb,IK)= 1.6e-12
   !
   ! fate of ammonia
   !
   rates_lut(knh3oh,IK)=  zfarr(1.7e-12,-710.,ztrec)!1.56e-13 at 298k
   rates_lut(knh2no,IK)=  zfarr(4.0e-12,+450.,ztrec)!1.72e-11
   rates_lut(knh2no2,IK)= zfarr(2.1e-12,650.,ztrec)!1.86e-11
   rates_lut(knh2ho2,IK)= 3.4e-11
   rates_lut(knh2o2,IK)= 6.0e-21
   rates_lut(knh2o3,IK)= zfarr(4.3e-12,-930.,ztrec)!1.89e-13 at 298k
   !
   ! for higher organics
   rates_lut(kohmcho,IK) = zfarr(4.4e-12,365.,ztrec) ! IUPAC
   rates_lut(kohmch2cho,IK) = zfarr(4.9e-12,405.,ztrec)
   
   rates_lut(kno3mcho,IK) = zfarr(1.4e-12,-1860.,ztrec) 
   rates_lut(kno3mch2cho,IK) = 6.5e-15
   
   rates_lut(kohole,IK) = zfarr(8.2e-12,610.,ztrec)   ! IUPAC
   
   rates_lut(ko3ole,IK) = 1.0e-17
   
   rates_lut(kno3ole,IK) = zfarr(4.0e-14,-400.,ztrec)
   !
   ! the rates for additional BVOC's 
   !
   rates_lut(kohch3oh,IK) = zfarr(2.85e-12,-345.,ztrec)
   rates_lut(kohhcooh,IK) = 4.0e-13
   rates_lut(kohmcooh,IK) = zfarr(4.2e-14,-855.,ztrec)
   rates_lut(kohc2h6,IK) = zfarr(6.9e-12,-1000.,ztrec)
   rates_lut(kohethoh,IK) = zfarr(3.0e-12,20.,ztrec)
   rates_lut(kohc3h8,IK) = zfarr(7.6e-12,-585.,ztrec)
   rates_lut(kohc3h6a,IK) = 8.0e-27*zt3rec**3.5
   rates_lut(kohc3h6b,IK) = 3.0e-11
   rates_lut(ko3c3h6,IK) = zfarr(5.5e-15,-1880.,ztrec) ! IUPAC
   rates_lut(kno3c3h6,IK) = zfarr(4.6e-13,-1155.,ztrec) ! IUPAC 
   !
   ! Oxidation products from C3H6 and C3H8
   !
   ! Following MOZART (Emmons et al., GMD 2010)
   !
   rates_lut(knohypropo2,IK)=4.2E-12*exp(180._JPRB/ztemp)
   rates_lut(kho2hypropo2,IK)= 7.5E-13*exp(700._JPRB/ztemp)

   rates_lut(knoIC3H7O2,IK)=4.2E-12*exp(180._JPRB/ztemp)
   rates_lut(kho2IC3H7O2,IK)= 7.5E-13*exp(700._JPRB/ztemp)

   !
   ! Terpenes
   ! 
   rates_lut(kohterp,IK) =  zfarr(1.2e-11,440.,ztrec) ! IUPAC
   rates_lut(ko3terp,IK) =  zfarr(6.3e-16,-580.,ztrec) ! IUPAC
   rates_lut(kno3terp,IK) = zfarr(1.2e-12,490.,ztrec) ! IUPAC      
   !
   ! Acetone
   ! 
   rates_lut(kohaceta,IK) = zfarr(8.8e-12,-1320.,ztrec) ! IUPAC
   rates_lut(kohacetb,IK) = zfarr(1.7e-14,423.,ztrec) ! IUPAC
   
   rates_lut(kaco2ho2,IK) = 1.0e-11
   rates_lut(kaco2mo2,IK) = 3.8e-12 ! IUPAC
   rates_lut(kaco2no,IK) =  8.0e-12
   
   rates_lut(kaco2xo2,IK) = 6.8e-14
   rates_lut(kxo2xo2n,IK) = 6.8e-14
   rates_lut(kxo2n,IK) = 6.8e-14    
   !
   !  MACR, MVK
   !                     
   rates_lut(kohmvk,IK)=zfarr(2.6e-12,610.,ztrec)
   rates_lut(kohmacr,IK)=zfarr(8.0e-12,380.,ztrec)     
   rates_lut(ko3mvk,IK)=zfarr(8.5e-16,-1520.,ztrec)
   rates_lut(ko3macr,IK)=zfarr(1.4e-15,-2100.,ztrec)
   !
   ! **** solubility Henry equilibrium
   !      HNO3/so4/nh4 just a very high number to take H and 
   !      dissociation into account
   !

   HENRY(:,IK)=0.
   HENRY(ih2o2,IK)=1.0e5*exp(6300*ztrec)*6.656e-10
   HENRY(ihno3,IK)=1e7 
   HENRY(ich3o2h,IK)=310.*exp(5200*ztrec)*2.664e-8
   ! HENRY(ich2o,IK)=3000.*exp(7200*ztrec)*exp(-7200.*(1./298.15))
   HENRY(ich2o,IK)=3000.*exp(7200*ztrec)*3.253e-11
   ! account for enhanced solubility (i.e. KHeff)
   HENRY(ich2o,IK)=HENRY(ich2o,IK)*37
   HENRY(irooh,IK)=340.*exp(6000.*ztrec)*1.821e-9
   HENRY(iorgntr,IK)=zfarr(1.8e-6,6000.,ztrec) 
   HENRY(iso4,IK)=1.e7
   HENRY(inh4,IK)=1.e7
   HENRY(imsa,IK)=1.e7 
   !!JW/VH       HENRY(iso2,IK) =1.2*exp(3120.*ZTREC)*3.41e-5 !correction for the 1/298. part
   !!JW : " The second term (exp (-3120* (1/298.15)) should equal 2.85e-5 "
   HENRY(iso2,IK) =1.2*exp(3120.*ztrec)*2.85e-5 
   HENRY(inh3,IK) =75.0*exp(3400.*ztrec)*1.10e-5
   HENRY(io3,IK)=1.1e-2*exp(2300.*ztrec)*4.45e-4

  ! JEW add two new scavenging rates for CH3COCHO and ALD2
  ! need KH(eff) due to hydration steps for both species
  HENRY(imgly,IK) = 3.2e4*48.6
  ZKH1=17.*exp(5000.*ztrec)*exp(-5000.*(1./298.15))
  ZKH2=13.*exp(5700.*ztrec)*exp(-5700.*(1./298.15))
  HENRY(iald2,IK)  = ((ZKH1+ZKH2)/2.)*1.0246
  HENRY(ihcooh,IK) = 8900.*exp(6100.*ztrec)*exp(-6100.*(1./298.15))
  HENRY(ich3oh,IK) = 220.0*exp(5200.*ztrec)*2.66e-8
  HENRY(imcooh,IK) = 4.1e3*exp(6300.*ztrec)*exp(-6300.*(1./298.15))
  HENRY(iethoh,IK) = 190.0*exp(6600.*ztrec)*exp(-6600.*(1./298.15))
  HENRY(iacet,Ik)  = 35.*exp(3800.*ztrec)*exp(-3800.*(1/298.15))

ENDDO !IK temperature loop
!
! marked tracers:
!
HENRY(io3s,:) = HENRY(io3,:)

IF (LHOOK) CALL DR_HOOK('RATES',1,ZHOOK_HANDLE )

CONTAINS

 FUNCTION ZFARR(PRX1,PER,PTREC) 
    !------------------------------------------------------------------
    !     
    !****  ZFARR calculation of Arrhenius expression for rate constants
    !
    !------------------------------------------------------------------
    !
    IMPLICIT NONE
    REAL(KIND=JPRB)            :: ZFARR
    ! Note: these don't have KIND=JPRB as I give numbers directly in 'real'... to be adapted?! 
    REAL(KIND=JPRM),INTENT(IN)            :: PRX1,PER            
    REAL(KIND=JPRB),INTENT(IN) :: PTREC            
    !
    ZFARR=PRX1*exp(PER*PTREC)
    !
  END FUNCTION ZFARR



END SUBROUTINE RATES


SUBROUTINE CALCHETNEW1(PGAMMA,PXMW,KCOMP)

!**   DESCRIPTION 
!     ----------
!
!
!     pre- calculate heterogeneous removal rates 
!     on sulfate aerosol
!
!      method
!      ------
!      use Whitby sulfate distribution, and Fuchs' rate expression
!      to integrate rate coefficient on aerosol distribution
!
!     1 particle (unity)/cm3, radius and log(sigma) measurements from Whitby
!     the radius is assumed to be 'dry radius
!     We take aerosol size from Whitby accumulation mode (1978)
!     Number mean radius: 0.034um, sigma=2, 1 (unity) particles cm-3
!     Molecular weight NH4HSO4 115 g/mol
!     aerosol density of dry NH4HSO4 1.8 E3 kg/m3= 1.8 gcm-3
!     temperature is not a determining factor is implicitly accounted for
!     as a function of pressure.
!     temperature is assumed to follow an adiabatic lapse rate:
!    (T2/T1)=(P2/P1)^{(g-1)/g} function of pressure with g=Cp/Cv=ca. 1.40
!
!
!**    INTERFACE
!      ---------
!      CALCHETNEW1 IS CALLED FROM TM5_CHEM_INI
!
!**   INPUTS
!     ------
!     PGAMMA dimensionless accomodation coefficient
!     PXMW molar weight [g/mol]
!     KCOMP component number: 1: n2o5 2:nh3
!
!      reference
!      ---------
!      Dentener (1993) Ph.D. thesis
!
!     AUTHOR.
!     -------
!     Frank Dentener  1996-04-01
!
!     MODIFICATIONS
!     -------------
!     ORIGINAL      2009-09-01
!     Code Cleaning 2011-10-25
!     VH - Routine is outdated, and should be phased out.
!
!------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMLUN    ,ONLY : NULOUT 
USE TM5_CHEM_MODULE, ONLY : NCOMPONENT, HETREM, AERDENS, RRA, NR_INTERVAL, NP_INTERVAL
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

REAL(KIND=JPRB), INTENT(IN)    :: PGAMMA
REAL(KIND=JPRB), INTENT(IN)    :: PXMW
INTEGER(KIND=JPIM), INTENT(IN) :: KCOMP

!
!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM)                     :: ip,i,iaero
!* quantities of integration e.g. number surface, volume and rate coefficient
INTEGER(KIND=JPIM),PARAMETER           :: INT=4
INTEGER(KIND=JPIM),PARAMETER           :: IINT1=2000   !number of integration intervals
REAL(KIND=JPRB) :: ZRX1,ZRX2,ZFN1,ZFN2,ZFR1,ZFR2,ZFA1,ZFA2,ZFV1,ZFV2
REAL(KIND=JPRB) :: zlogs,ZRMEAN,ZQI(INT),ZQI30
REAL(KIND=JPRB),DIMENSION(IINT1) ::  ZRINT = &
  &   (/ (.001E-6, i=1,1000), (0.1E-6, i=1,1000) /)
!
!* needed for calculation of reaction constants
REAL(KIND=JPRB),PARAMETER :: xmn2o5 = 108.
REAL(KIND=JPRB),PARAMETER :: rg     = 8.314e3
REAL(KIND=JPRB),PARAMETER :: vent   = 1.0
REAL(KIND=JPRB),PARAMETER :: pi     = 3.14159
REAL(KIND=JPRB),PARAMETER :: fln10  = 2.302585
REAL(KIND=JPRB),PARAMETER :: w2pi   = 2.506638
REAL(KIND=JPRB),PARAMETER :: avo    = 6.0e23
REAL(KIND=JPRB),PARAMETER :: xmnso4 = 111.
REAL(KIND=JPRB),PARAMETER :: p1     = 1.
REAL(KIND=JPRB),PARAMETER :: t1     = 288.
REAL(KIND=JPRB),PARAMETER :: g      = 1.40
REAL(KIND=JPRB),PARAMETER :: conc   = 1e-9
!*
REAL(KIND=JPRB) :: ZTEMP, ZPRESS, ZDN2O5, ZVSP, ZXL, ZXFAC, ZXKN, ZXLAB, ZDXM
REAL(KIND=JPRB) :: ZAERVOL,ZAIRD
REAL(KIND=JPRB),DIMENSION(3)    :: ZAPAR=(/1.,3.4e-8,0.301/)
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CALCHETNEW1',0,ZHOOK_HANDLE )

IF ( KCOMP > ncomponent ) THEN
   CALL ABOR1('TM5_CHEM_INI/calchetnew1: Check component in calchetnew1' )
ENDIF

!*    1.0 Loop over pressure from 1000 to 0 mbar
DO IP=1,np_interval 

   ZPRESS=max(0.001_JPRB,1.1_JPRB-IP*0.1_JPRB)    !atmosphere (minimum is 1 hPa)
   ZTEMP=max(210._JPRB,t1*(ZPRESS/p1)**((g-1._JPRB)/g))
   !this estimate of temp is not very accurate
   ZDN2O5=4.6e-6_JPRB*ZTEMP**1.75/ZPRESS*1E-4_JPRB  ! diffusion coefficient for n2o5 [m2/s]
   ZDXM=ZDN2O5*PXMW/xmn2o5                          ! diffusion coefficient for other component
   ZVSP=SQRT(8._JPRB*RG*ZTEMP/PI/PXMW)              ! Molecular speed [m/s]
   ZXL=3._JPRB*ZDXM/ZVSP                            ! free molecular path length [m]

   ZAIRD=ZPRESS/(rg*ZTEMP)*1e2_JPRB                 ! (mole/cm3)
   ZAERVOL=conc*zaird*xmnso4/aerdens                ! (mole/cm3) * (g/mole)/(g/cm3)=>[cm3/cm3]
   
   ! Zaervol is the volume of 1 pbbv dry nh4hso4 at temp and press
   ! aerosol increased radius loop
   DO IAERO=1,nr_interval 

      ! RRA: growth of aerosol radius due to deliquescence for NH4HSO4
      ! actual integration
      ZRX1=0.0_JPRB
      ZQI(:)=0.0_JPRB
      ZLOGS=ZAPAR(3)
      ZRMEAN=ZAPAR(2)*RRA(IAERO)

      DO I=1,IINT1-1_JPIM

         ZRX1=ZRX1+ZRINT(I)
         ZRX2=ZRX1+ZRINT(I+1_JPIM)            !RX2-RX1 is integration size interval
         ZXKN= 3._JPRB*ZDXM/ZRX1/ZVSP         !Knudsen number
         ZXLAB=(ZXKN*4._JPRB/3._JPRB+0.71_JPRB)/(ZXKN+1._JPRB)
         ZFN1=(LOG10(ZRX1/ZRMEAN))**2_JPIM
         ZFN2=(LOG10(ZRX2/ZRMEAN))**2_JPIM
         ZFN1= EXP(-ZFN1/2._JPRB/ZLOGS/ZLOGS)/ZRX1 !number integration
         ZFN2= EXP(-ZFN2/2._JPRB/ZLOGS/ZLOGS)/ZRX2 !number integration
         ZFR1=1._JPRB/(1._JPRB+ZXKN*(ZXLAB+(4._JPRB*(1.-PGAMMA)/3._JPRB/PGAMMA)))*ZRX1*ZFN1
         !reactivity integration
         ZFR2=1._JPRB/(1._JPRB+ZXKN*(ZXLAB+(4._JPRB*(1.-PGAMMA)/3._JPRB/PGAMMA)))*ZRX2*ZFN2
         ZFA1= ZRX1*ZRX1*ZFN1                   !surface integration
         ZFA2= ZRX2*ZRX2*ZFN2                   !surface integration
         ZFV1= ZRX1*ZRX1*ZRX1*ZFN1              !volume integration
         ZFV2= ZRX2*ZRX2*ZRX2*ZFN2              !volume integration
         ZQI(1)=ZQI(1)+ZRINT(I)/2._JPRB*(ZFN1+ZFN2)  !EULER INTEGRATION
         ZQI(2)=ZQI(2)+ZRINT(I)/2._JPRB*(ZFA1+ZFA2)
         ZQI(3)=ZQI(3)+ZRINT(I)/2._JPRB*(ZFV1+ZFV2)
         ZQI(4)=ZQI(4)+ZRINT(I)/2._JPRB*(ZFR1+ZFR2)

      ENDDO  !I=1,IINT1-1

      Zxfac=ZAPAR(1)*1.e6_JPRB/FLN10/W2PI/zlogs    ! constant integration factor
      ZQI(1)=ZQI(1)*Zxfac*1.E-6_JPRB               ! conversion cm3=>m3 number
      ZQI(2)=ZQI(2)*4._JPRB*PI*Zxfac*1.e-2_JPRB    ! m=>cm surface
      ZQI(3)=ZQI(3)*4._JPRB/3._JPRB*PI*Zxfac       ! volume
      ZQI(4)=ZQI(4)*4._JPRB*PI*ZDXM*Zxfac*vent     ! reactivity
      if (IAERO == 1_JPIM) Zqi30=Zqi(3)            ! dry volume
      HETREM(IAERO,IP,KCOMP)=Zaervol/Zqi30*Zqi(4)  ! removal coefficient

   ENDDO !iaero
   !VH WRITE (NULOUT,'(a,i3,19(1x,1pe9.1))') ' calchetnew1: ',ip,hetrem(:,ip,KCOMP)

ENDDO !ip

IF (LHOOK) CALL DR_HOOK('CALCHETNEW1',1,ZHOOK_HANDLE )
END SUBROUTINE CALCHETNEW1
