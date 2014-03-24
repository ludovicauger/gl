SUBROUTINE TM5_PHOTORATES_TROPO(KLEV,PANGLE,PCST_O3_COL,PCST_NO2_COL,PCST_HNO3_COL, &
      &     PCST_H2O2_COL,PCST_CH2O_COL,&
      &     PCST_N2O5_COL,PCST_PAN_COL,PCST_NO3_COL,PQY_NO2_COL,PQY_O1D_COL, &
      &     PQY_CH3COCHO_COL,PQY_CO_COL,PQY_C2O3_COL,&
      &     PFACT,PFDIR,PRJ,PT)


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!   The evaluation of photolysis rates
!
!=======================================================================
!  SUBROUTINE INDEX:                                                    
!     PHOTORATES:    calculation of photolysis and heating rates         
!=======================================================================
!     References:                                                        
!     J. Landgraf and P.J. Crutzen, 1998:                               
!     An Efficient Methode for Online Calculation of Photolysis and     
!     Heating Rates, J. Atmos. Sci., 55, 863-878
! 
!      Expanded for high angles and online:
!      J.E.Williams, J. Landgraf, B. Bregman and H. H. Walter, A modified band
!      approach for the accurate calculation of online photolysis rates in
!      stratospheric-tropospheric Chemistry Transport Models, Atms. Chem. Phys., 
!      6, 4137-4161, 2006.
!
!=======================================================================
!
!**   INTERFACE.
!     ----------
!          *TM5_PHOTORATES_TROPO* IS CALLED FROM  *TM5_PHOTO_FLUX* 

! INPUTS:
! -------
!
!
! OUTPUTS:
! -------
!
! RJ ! photolysis rates 
!
! LOCAL:
! -------
!
!     AUTHOR.
!     -------
!
!        Jason Williams     *KNMI*
!        VINCENT HUIJNEN    *KNMI*
!         
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2012-07-23


USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE TM5_PHOTOLYSIS_NEW , ONLY : MAXWAV,MAXW,NBANDS_TROP,  & 
      & NWAV_NO2,NWAV_CO,NWAV_HNO3,NWAV_O3,NWAV_PAN,NWAV_H2O2,NWAV_N2O5,NWAV_CH2O,&
      & NWAV_NO3,NWAV_CH3COCHO, &
      & SZA_LIMIT, NPHOTO, &
      & CS_H2O2, CS_N2O5, CS_CH2O, CS_O2, CS_HNO4,CS_CH3OOH, CS_CH3COCHO, &
      & CS_ORGN,CS_ALD2,CS_ISPD,CS_CH3COCH3_235,CS_CH3COCH3_254,CS_CH3COCH3_263, &
      & cs_ch3coch3_280,cs_ch3coch3_298,qyh_hco,qyh2_co,qyno2_o,qyno_o2, qy_ispd, &
      & jo3d  ,  jno2  ,  jh2o2 ,  jhno3 ,  jhno4 ,  jn2o5 ,  jach2o,   jbch2o,  &
      & jmepe ,  jano3 ,  jbno3 ,  jpan  ,  jorgn ,  j45   ,  j74   ,   jrooh ,  &
      & jo2   ,  jispd  , ja_acet, jb_acet, &
      & LINI,LFIN,LMID, lini_gridA, lfin_gridA, lmid_gridA 
  
USE YOMLUN   , ONLY : NULOUT
  
IMPLICIT NONE 

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KLEV
REAL(KIND=JPRB),INTENT(IN)    :: PANGLE
REAL(KIND=JPRB),DIMENSION(KLEV,nbands_trop),INTENT(IN) :: PFACT  !actinic flux
REAL(KIND=JPRB),DIMENSION(KLEV,MAXW),INTENT(IN)        :: PFDIR  !flux o2-o3 abs.
 
REAL(KIND=JPRB),DIMENSION(KLEV),INTENT(IN)            :: PT
REAL(KIND=JPRB),DIMENSION(KLEV,MAXWAV),INTENT(IN)     :: PCST_O3_COL
REAL(KIND=JPRB),DIMENSION(KLEV,NWAV_NO2),INTENT(IN)   :: PCST_NO2_COL,PQY_NO2_COL
REAL(KIND=JPRB),DIMENSION(KLEV,NWAV_CO),INTENT(IN)    :: PQY_CO_COL,PQY_C2O3_COL
REAL(KIND=JPRB),DIMENSION(KLEV,NWAV_HNO3),INTENT(IN)  :: PCST_HNO3_COL
REAL(KIND=JPRB),DIMENSION(KLEV,NWAV_O3),INTENT(IN)    :: PQY_O1D_COL
REAL(KIND=JPRB),DIMENSION(KLEV,NWAV_N2O5),INTENT(IN)  :: PCST_N2O5_COL
REAL(KIND=JPRB),DIMENSION(KLEV,NWAV_H2O2),INTENT(IN)  :: PCST_H2O2_COL
REAL(KIND=JPRB),DIMENSION(KLEV,NWAV_CH2O),INTENT(IN)  :: PCST_CH2O_COL
REAL(KIND=JPRB),DIMENSION(KLEV,NWAV_PAN),INTENT(IN)   :: PCST_PAN_COL
REAL(KIND=JPRB),DIMENSION(KLEV,NWAV_NO3),INTENT(IN)   :: PCST_NO3_COL
REAL(KIND=JPRB),DIMENSION(KLEV,NWAV_CH3COCHO),INTENT(IN):: PQY_CH3COCHO_COL   

REAL(KIND=JPRB),DIMENSION(KLEV,NPHOTO),INTENT(OUT):: PRJ  !photolysis rates 


! * LOCAL 
REAL(KIND=JPRB),DIMENSION(NBANDS_TROP)  :: & 
    & ZBJo1d, ZBJno2, ZBJhno3, ZBJcoh2, ZBJchoh, ZBJn2o5, ZBJhno4, ZBJpan, &
    & ZBJno2o,ZBJnoo2, ZBJh2o2, ZBJch3ooh,ZBJald2,ZBJch3cocho,&
    & ZBJch3ono2,ZBJo2,ZBJispd,ZBJ_a_acet,ZBJ_b_acet

REAL(KIND=JPRB), DIMENSION(77)     :: ZCS_CH3COCH3            
REAL(KIND=JPRB)            :: ZDELTA1,ZDELTA2,ZDELTA3,ZDELTA4,ZDELTA5,ZDELTA6,ZDELTA7
REAL(KIND=JPRB)            :: ZTSCALE,ZDELTA1_spec,ZDELTA3_spec
!VH REAL(KIND=JPRB)            :: esrm2
INTEGER(KIND=JPIM),DIMENSION(7)  :: IBAND_START,IBAND_MIDDLE,IBAND_END
 

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! * counters
INTEGER(KIND=JPIM) :: JL, JK, JC, JJ

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('TM5_PHOTORATES_TROPO',0,ZHOOK_HANDLE )
  
! ==============================================================        
! CALCULATION PHOTOLYSIS RATES FOR SCATTERING ATMOSPHERE            
! ============================================================== 

   
! the check for daylight is skipped as the caluclation of rj is only called within the photo_flux loop
! where a filter already applies
 
PRJ(:,:) = 0.     
!                   
! choose the grid settings dependent on the SZA for the column       
if(PANGLE<=71.) then
  IBAND_START(:) =lini(:)
  IBAND_MIDDLE(:)=lmid(:)
  IBAND_END(:)   =lfin(:)
elseif(PANGLE>71. .and. PANGLE<=sza_limit) then
  IBAND_START(:) =lini_gridA(:)
  IBAND_MIDDLE(:)=lmid_gridA(:)
  IBAND_END(:)   =lfin_gridA(:)
endif
  
DO JK = 1,KLEV  
  ! re-initialize ZBJ values               
  DO JL = 1,nbands_trop    
    ZBJo1d(JL)   = 0.0 
    ZBJno2(JL)   = 0.0 
    ZBJhno3(JL)  = 0.0 
    ZBJcoh2(JL)  = 0.0 
    ZBJchoh(JL)  = 0.0
    ZBJn2o5(JL)  = 0.0 
    ZBJhno4(JL)  = 0.0    
    ZBJno2o(JL)  = 0.0 
    ZBJnoo2(JL)  = 0.0 
    ZBJh2o2(JL)  = 0.0 
    ZBJch3ooh(JL)= 0.0  
    ZBJpan(JL)   = 0.0 
    ZBJald2(JL)  = 0.0
    ZBJch3cocho(JL) = 0.0  
    ZBJch3ono2(JL)  = 0.0
    ZBJo2(JL)    = 0.0
    ZBJispd(JL)  = 0.0
    ZBJ_a_acet(JL) = 0.0
    ZBJ_b_acet(JL) = 0.0     
  ENDDO 
                       
  ! assign cs_ch3coch3  w/ a good value
  !if(PT(JK)<=245.) ZCS_CH3COCH3=cs_ch3coch3_235
  !if(PT(JK)>245. .and. PT(JK)<=255.) ZCS_CH3COCH3=cs_ch3coch3_254
  !if(PT(JK)>255. .and. PT(JK)<=265.) ZCS_CH3COCH3=cs_ch3coch3_263
  !if(PT(JK)>265. .and. PT(JK)<=285.) ZCS_CH3COCH3=cs_ch3coch3_280
  !if(PT(JK)>285.) ZCS_CH3COCH3=cs_ch3coch3_298                     

  if(PT(JK)<=235.) then
    Zcs_ch3coch3=cs_ch3coch3_235
  elseif(PT(JK)>235. .and. PT(JK)<=254.) then
    ZTSCALE=(PT(JK)-235._JPRB)/19.0_JPRB
    Zcs_ch3coch3=((1.0_JPRB-ZTSCALE)*cs_ch3coch3_235)+(ZTSCALE*cs_ch3coch3_254)
  elseif(PT(JK)>254. .and. PT(JK)<=263.) then
    ZTSCALE=(PT(JK)-254._JPRB)/9.0_JPRB
    Zcs_ch3coch3=((1.0_JPRB-ZTSCALE)*cs_ch3coch3_254)+(ZTSCALE*cs_ch3coch3_263)
  elseif(PT(JK)>263. .and. PT(JK)<=280.) then
    ZTSCALE=(PT(JK)-264._JPRB)/16.0_JPRB
    Zcs_ch3coch3=((1.0_JPRB-ZTSCALE)*cs_ch3coch3_263)+(ZTSCALE*cs_ch3coch3_280)
  elseif(PT(JK)>280. .and. PT(JL)<= 298.) then
    ZTSCALE=(PT(JK)-280._JPRB)/18.0_JPRB
    Zcs_ch3coch3=((1.0_JPRB-ZTSCALE)*cs_ch3coch3_280)+(ZTSCALE*cs_ch3coch3_298)
  else 
    ZCS_CH3COCH3=cs_ch3coch3_298
  endif

!==============================================================================================
! re-initialize the temporary arrays for the next layer
!=============================================================================================== 

  ZDELTA1 = 0. ; ZDELTA2 = 0. ;ZDELTA3 = 0. ; ZDELTA4 = 0. ; ZDELTA5 = 0. ; ZDELTA6 = 0. ; ZDELTA7 = 0.
  
!   ============================================================================================
!       Tropo band 1
!    ===========================================================================================
! temp indep species for this band: no2,h2o2,n2o5,hno4,ch2o,ch3ooh,ald2,orgntr                       
  DO JL = IBAND_START(1),IBAND_END(1) 
    ZBJo1d(1)    = ZBJo1d(1) + PCST_O3_COL(JK,JL)*PQY_O1D_COL(JK,JL)*PFDIR(JK,JL)
    ZBJno2(1)    = ZBJno2(1) + PCST_NO2_COL(JK,JL)*PQY_NO2_COL(JK,JL)*PFDIR(JK,JL)
    ZBJh2o2(1)   = ZBJh2o2(1) + cs_h2o2(JL)*PFDIR(JK,JL)
    ZBJhno3(1)   = ZBJhno3(1) + PCST_HNO3_COL(JK,JL)*PFDIR(JK,JL)
    ZBJhno4(1)   = ZBJhno4(1) + cs_hno4(JL)*PFDIR(JK,JL)        
    ZBJn2o5(1)   = ZBJn2o5(1) + 0.8*cs_n2o5(JL)*PFDIR(JK,JL)
    ZBJchoh(1)   = ZBJchoh(1) + cs_ch2o(JL)*qyh_hco(JL)*PFDIR(JK,JL)    
    ZBJch3ooh(1) = ZBJch3ooh(1) + cs_ch3ooh(JL)*PFDIR(JK,JL)
    ZBJald2(1)   = ZBJald2(1) + cs_ald2(JL)*PFDIR(JK,JL)
    ZBJpan(1)    = ZBJpan(1) + PCST_PAN_COL(JK,JL)*PFDIR(JK,JL)  
    ZBJch3ono2(1)= ZBJch3ono2(1) + cs_orgn(JL) * PFDIR(JK,JL)
    ZBJo2(1)     = ZBJo2(1) + cs_o2(JL) * PFDIR(JK,JL)
!    ZBJ_a_acet(1)= ZBJ_a_acet(1) + ZCS_CH3COCH3(JL)*PQY_CO_COL(JK,JL)*PFDIR(JK,JL)
  ENDDO
                             
! ===================================================================================== 
!           Tropo band 2                                                      
! =====================================================================================
! temp indep species for this band: hno4,ch3ooh,ald2,orgntr                             
  DO JL = IBAND_START(2),IBAND_END(2) ! temp indep for : no2,hno4,ch2o,ch3ooh,orgntr,ispd
    ZBJo1d(2)    = ZBJo1d(2) + PCST_O3_COL(JK,JL)*PQY_O1D_COL(JK,JL)*PFDIR(JK,JL)
    ZBJno2(2)    = ZBJno2(2) + PCST_NO2_COL(JK,JL)*PQY_NO2_COL(JK,JL)*PFDIR(JK,JL)
    ZBJh2o2(2)   = ZBJh2o2(2) + PCST_H2O2_COL(JK,JL-17)*PFDIR(JK,JL)
    ZBJhno3(2)   = ZBJhno3(2) + PCST_HNO3_COL(JK,JL)*PFDIR(JK,JL)
    ZBJhno4(2)   = ZBJhno4(2) + cs_hno4(JL)*PFDIR(JK,JL)
    ZBJn2o5(2)   = ZBJn2o5(2) + 0.8*PCST_N2O5_COL(JK,JL-17)*PFDIR(JK,JL)
    ZBJcoh2(2)   = ZBJcoh2(2) + PCST_CH2O_COL(JK,JL-17)*qyh2_co(JL)*PFDIR(JK,JL)    
    ZBJchoh(2)   = ZBJchoh(2) + PCST_CH2O_COL(JK,JL-17)*qyh_hco(JL)*PFDIR(JK,JL)   
    ZBJch3ooh(2) = ZBJch3ooh(5) + cs_ch3ooh(JL)*PFDIR(JK,JL)
    ZBJpan(2)    = ZBJpan(2) + PCST_PAN_COL(JK,JL)*PFDIR(JK,JL)
    ZBJald2(2)   = ZBJald2(2) + cs_ald2(JL)* PFDIR(JK,JL)
    ZBJch3cocho(2)= ZBJch3cocho(2) + cs_ch3cocho(JL)*PFDIR(JK,JL)
    ZBJch3ono2(2) = ZBJch3ono2(2) + cs_orgn(JL) * PFDIR(JK,JL)
    ZBJispd(2)    = ZBJispd(2) + cs_ispd(JL) * QY_ISPD(JL) * PFDIR(JK,JL)
    ZBJ_a_acet(2) = ZBJ_a_acet(2) + ZCS_CH3COCH3(JL)*PQY_CO_COL(JK,JL)*PFDIR(JK,JL)
    ZBJ_b_acet(2) = ZBJ_b_acet(2) + ZCS_CH3COCH3(JL)*PQY_C2O3_COL(JK,JL)*PFDIR(JK,JL)
  ENDDO 
    
! ======================================================================================= 
!           Tropo band 3                                                      
! ======================================================================================= 
! temp indep species for this band: hno4,ch3ooh,ald2,mgly,orgntr,ispd      
  DO JL = IBAND_START(3),IBAND_END(3)
    ZBJo1d(3)   = ZBJo1d(3) + PCST_O3_COL(JK,JL)*PQY_O1D_COL(JK,JL)*PFDIR(JK,JL)
    ZBJno2(3)   = ZBJno2(3) + PCST_NO2_COL(JK,JL)*PQY_NO2_COL(JK,JL)*PFDIR(JK,JL)
    ZBJh2o2(3)   = ZBJh2o2(3) + PCST_H2O2_COL(JK,JL-17)*PFDIR(JK,JL)
    ZBJhno3(3)   = ZBJhno3(3) + PCST_HNO3_COL(JK,JL)*PFDIR(JK,JL)
    ZBJhno4(3)   = ZBJhno4(3) + cs_hno4(JL)*PFDIR(JK,JL)
    ZBJn2o5(3)   = ZBJn2o5(3) + 0.8*PCST_N2O5_COL(JK,JL-17)*PFDIR(JK,JL)
    ZBJcoh2(3)   = ZBJcoh2(3) + PCST_CH2O_COL(JK,JL-17)*qyh2_co(JL)*PFDIR(JK,JL)   
    ZBJchoh(3)   = ZBJchoh(3) + PCST_CH2O_COL(JK,JL-17)*qyh_hco(JL)*PFDIR(JK,JL)
    ZBJch3ooh(3) = ZBJch3ooh(3) + cs_ch3ooh(JL)*PFDIR(JK,JL)
    ZBJpan(3)    = ZBJpan(3) + PCST_PAN_COL(JK,JL)*PFDIR(JK,JL)
    ZBJald2(3)   = ZBJald2(3) + cs_ald2(JL)*PFDIR(JK,JL)  
    ZBJch3cocho(3)  = ZBJch3cocho(3) + cs_ch3cocho(JL)*PFDIR(JK,JL)
    ZBJch3ono2(3)   = ZBJch3ono2(3) + cs_orgn(JL)*PFDIR(JK,JL)
    ZBJispd(3)       = ZBJispd(3) + cs_ispd(JL) *QY_ISPD(JL) * PFDIR(JK,JL)
    ZBJ_a_acet(3)   = ZBJ_a_acet(3) + ZCS_CH3COCH3(JL)*PQY_CO_COL(JK,JL)*PFDIR(JK,JL)
    ZBJ_b_acet(3)   = ZBJ_b_acet(3) + ZCS_CH3COCH3(JL)*PQY_C2O3_COL(JK,JL)*PFDIR(JK,JL)    
  ENDDO
 
! ================================================================================ 
!           Tropo band 4                                                      
! ================================================================================
! temp indep species for this band: hno4,ch3ooh,ald2,orgntr,ispd  
  DO JL = IBAND_START(4),IBAND_END(4)
    ZBJo1d(4)  = ZBJo1d(4)  + PCST_O3_COL(JK,JL)*PQY_O1D_COL(JK,JL)*PFDIR(JK,JL)
    ZBJno2(4)  = ZBJno2(4)  + PCST_NO2_COL(JK,JL)*PQY_NO2_COL(JK,JL)*PFDIR(JK,JL)
    ZBJh2o2(4) = ZBJh2o2(4) + PCST_H2O2_COL(JK,JL-17)*PFDIR(JK,JL)
    ZBJhno3(4) = ZBJhno3(4) + PCST_HNO3_COL(JK,JL)*PFDIR(JK,JL)
    ZBJhno4(4) = ZBJhno4(4) + cs_hno4(JL)*PFDIR(JK,JL)
    ZBJn2o5(4) = ZBJn2o5(4) + PCST_N2O5_COL(JK,JL-17)*PFDIR(JK,JL)
    ZBJcoh2(4) = ZBJcoh2(4) + PCST_CH2O_COL(JK,JL-17)*qyh2_co(JL)*PFDIR(JK,JL)
    ZBJchoh(4) = ZBJchoh(4) + PCST_CH2O_COL(JK,JL-17)*qyh_hco(JL)*PFDIR(JK,JL)   
    ZBJch3ooh(4)= ZBJch3ooh(4) + cs_ch3ooh(JL)*PFDIR(JK,JL)
    ZBJpan(4)   = ZBJpan(4) + PCST_PAN_COL(JK,JL)*PFDIR(JK,JL)
    ZBJald2(4)  = ZBJald2(4) + cs_ald2(JL)*PFDIR(JK,JL)
    ZBJch3cocho(4)= ZBJch3cocho(4) + cs_ch3cocho(JL)*PQY_CH3COCHO_COL(JK,JL-37)*PFDIR(JK,JL)
    ZBJch3ono2(4)  = ZBJch3ono2(4) + cs_orgn(JL)*PFDIR(JK,JL)
    ZBJispd(4)     = ZBJispd(4) + cs_ispd(JL) * QY_ISPD(JL) *PFDIR(JK,JL)
    ZBJ_a_acet(4)  = ZBJ_a_acet(4) + ZCS_CH3COCH3(JL)*PQY_CO_COL(JK,JL)*PFDIR(JK,JL)
    ZBJ_b_acet(4)  = ZBJ_b_acet(4) + ZCS_CH3COCH3(JL)*PQY_C2O3_COL(JK,JL)*PFDIR(JK,JL)
  ENDDO 
                            
! ======================================================================================== 
!           Tropo band 5                                                      
! ======================================================================================== 
! temp indep species for this band: hno4,ch3ooh,ald2,orgntr,ispd                             
  DO JL = IBAND_START(5),IBAND_END(5)
       ZBJo1d(5)      = ZBJo1d(5)+PCST_O3_COL(JK,JL)*PQY_O1D_COL(JK,JL)*PFDIR(JK,JL)
       ZBJno2(5)      = ZBJno2(5)+PCST_NO2_COL(JK,JL)*PQY_NO2_COL(JK,JL)*PFDIR(JK,JL)
       ZBJh2o2(5)     = ZBJh2o2(5)+PCST_H2O2_COL(JK,JL-17)*PFDIR(JK,JL)
       ZBJhno3(5)     = ZBJhno3(5)+PCST_HNO3_COL(JK,JL)*PFDIR(JK,JL)
       ZBJhno4(5)     = ZBJhno4(5)+cs_hno4(JL)*PFDIR(JK,JL)
       ZBJn2o5(5)     = ZBJn2o5(5)+PCST_N2O5_COL(JK,JL-17)*PFDIR(JK,JL)
       ZBJcoh2(5)     = ZBJcoh2(5)+PCST_CH2O_COL(JK,JL-17)*qyh2_co(JL)*PFDIR(JK,JL)
       ZBJchoh(5)     = ZBJchoh(5)+PCST_CH2O_COL(JK,JL-17)*qyh_hco(JL)*PFDIR(JK,JL)
       ZBJch3ooh(5)   = ZBJch3ooh(5)+cs_ch3ooh(JL)*PFDIR(JK,JL)
       ZBJpan(5)      = ZBJpan(5)+PCST_PAN_COL(JK,JL)*PFDIR(JK,JL)
       ZBJald2(5)     = ZBJald2(5)+cs_ald2(JL)* PFDIR(JK,JL)
       ZBJch3cocho(5) = ZBJch3cocho(5)+cs_ch3cocho(JL)*PQY_CH3COCHO_COL(JK,JL-37)*PFDIR(JK,JL)
       ZBJch3ono2(5)  = ZBJch3ono2(5)+cs_orgn(JL)*PFDIR(JK,JL)
       ZBJispd(5)     = ZBJispd(5) + cs_ispd(JL) *QY_ISPD(JL) * PFDIR(JK,JL)
  ENDDO 
!=========================================================================================
!           Tropo band 6
!=========================================================================================
 
  DO JL = IBAND_START(6),IBAND_END(6)    
    ZBJno2(6)    = ZBJno2(6) +PCST_NO2_COL(JK,JL)*PQY_NO2_COL(JK,JL)*PFDIR(JK,JL)
    ZBJcoh2(6)     = ZBJcoh2(6)+PCST_CH2O_COL(JK,JL-17)*qyh2_co(JL)*PFDIR(JK,JL)
    ZBJch3ooh(6)   = ZBJch3ooh(6)+cs_ch3ooh(JL)*PFDIR(JK,JL)
    ZBJno2o(6)     = ZBJno2o(6)+PCST_NO3_COL(JK,JL-60)*qyno2_o(JL-60)*PFDIR(JK,JL)
    ZBJch3cocho(6) = ZBJch3cocho(6)+cs_ch3cocho(JL)*PQY_CH3COCHO_COL(JK,JL-37)*PFDIR(JK,JL)
    ZBJispd(6)     = ZBJispd(6) + cs_ispd(JL) *QY_ISPD(JL) * PFDIR(JK,JL)
  ENDDO
     
! Add the contribution from band 6 separately for H2O2, N2O5 and HNO3 for high angle grid to allow reducion in cst arrays
! This has been tested using a box model to ensure that no errors are introduced compared to using main array

  IF(PANGLE>71.) THEN

    ZBJh2o2(6)     = ZBJh2o2(6)+PCST_H2O2_COL(JK,44)*PFDIR(JK,61)
    ZBJh2o2(6)     = ZBJh2o2(6)+PCST_H2O2_COL(JK,45)*PFDIR(JK,62)
  
    DO JC=63,68
      ZBJn2o5(6)    = ZBJn2o5(6)+PCST_N2O5_COL(JK,JC-17)*PFDIR(JK,JC)
    ENDDO
       
    ZBJhno3(6)     = ZBJhno3(6)+PCST_HNO3_COL(JK,63)*PFDIR(JK,63)
    ZBJpan(6)      = 0._JPRB
  ELSEIF(PANGLE<=71.) THEN

    DO JC=61,63
      ZBJhno3(6)     = ZBJhno3(6)+PCST_HNO3_COL(JK,JC)*PFDIR(JK,JC)
    ENDDO

    DO JC=61,69
      ZBJn2o5(6)     = ZBJn2o5(6)+PCST_N2O5_COL(JK,JC-17)*PFDIR(JK,JC)
    ENDDO
       
    DO JC=61,62
      ZBJpan(6)      = ZBJpan(6)+PCST_PAN_COL(JK,JC)*PFDIR(JK,JC)
    ENDDO 

  ENDIF           
!======================================================================================== 
!           Tropo band 7                                                      
!========================================================================================= 
           
  DO JL = IBAND_START(7),IBAND_END(7)-2
    ZBJno2o(7)     = ZBJno2o(7)+PCST_NO3_COL(JK,JL-60)*qyno2_o(JL-60)*PFDIR(JK,JL)
    ZBJnoo2(7)     = ZBJnoo2(7)+PCST_NO3_COL(JK,JL-60)*qyno_o2(JL-60)*PFDIR(JK,JL)
  ENDDO  

 ! only set a scaling ratio for the first band once the sza > 71.
 ! only calculate limits to bands 2 and 4 for high sza         
             
  IF(PANGLE<=71.) then
    ZDELTA1 = PFACT(JK,1)/PFDIR(JK,IBAND_MIDDLE(1))
    ZDELTA2 = PFACT(JK,2)/PFDIR(JK,IBAND_MIDDLE(2))
    ZDELTA3 = PFACT(JK,3)/PFDIR(JK,IBAND_MIDDLE(3))
    ZDELTA4 = PFACT(JK,4)/PFDIR(JK,IBAND_MIDDLE(4))
    ZDELTA5 = PFACT(JK,5)/PFDIR(JK,IBAND_MIDDLE(5))
    ZDELTA6 = PFACT(JK,6)/PFDIR(JK,IBAND_MIDDLE(6))
    ZDELTA7 = PFACT(JK,7)/PFDIR(JK,IBAND_MIDDLE(7))
  ELSEIF(PANGLE>71. .and. PANGLE<=sza_limit) THEN
    ZDELTA1 = PFACT(JK,1)/PFDIR(JK,IBAND_MIDDLE(1))
    ZDELTA2 = PFACT(JK,2)/PFDIR(JK,IBAND_MIDDLE(2))
    ZDELTA3 = PFACT(JK,3)/PFDIR(JK,IBAND_MIDDLE(3))
    ZDELTA4 = PFACT(JK,4)/PFDIR(JK,IBAND_MIDDLE(4))
    ZDELTA5 = PFACT(JK,5)/PFDIR(JK,IBAND_MIDDLE(5))
    ZDELTA6 = PFACT(JK,6)/PFDIR(JK,IBAND_MIDDLE(6))
    ZDELTA7 = PFACT(JK,7)/PFDIR(JK,IBAND_MIDDLE(7))
    IF(PFDIR(JK,IBAND_MIDDLE(1))>5.e9) ZDELTA1_spec = PFACT(JK,1)/PFDIR(JK,IBAND_MIDDLE(1))      
    IF(PFDIR(JK,IBAND_MIDDLE(3))>1.e9) ZDELTA3_spec = PFACT(JK,3)/PFDIR(JK,IBAND_MIDDLE(3))
  ENDIF  

  IF(PANGLE<=80._JPRB) THEN
                              
  !  ============================================================
  !  CALCULATION PHOTOLYSIS RATES FOR SCATTERING ATMOSPHERE    
  !  ============================================================

  ! O2 -> O3P
  PRJ(JK,jo2)   = ZBJo2(1)*ZDELTA1
   
  ! O3 -> 2OH 
  PRJ(JK,jo3d)  =  ZBJo1d(1)*ZDELTA1 + ZBJo1d(2)*ZDELTA2 &
    &  + ZBJo1d(3)*ZDELTA3 + ZBJo1d(4)*ZDELTA4 &
    &  + ZBJo1d(5)*ZDELTA5      

  ! NO2 -> O3
  PRJ(JK,jno2)  = ZBJno2(1)*ZDELTA1 + ZBJno2(2)*ZDELTA2 + &
    &   ZBJno2(3)*ZDELTA3 + ZBJno2(4)*ZDELTA4 + &
    &   ZBJno2(5)*ZDELTA5 + ZBJno2(6)*ZDELTA6   
  
  ! HNO3 -> OH + NO2 
  PRJ(JK,jhno3)  = ZBJhno3(1)*ZDELTA1 + ZBJhno3(2)*ZDELTA2 + &
      &    ZBJhno3(3)*ZDELTA3 + ZBJhno3(4)*ZDELTA4 + &
      &    ZBJhno3(5)*ZDELTA5 + ZBJhno3(6)*ZDELTA6

  ! HNO4 -> HO2 + NO2 
  PRJ(JK,jhno4)  =  ZBJhno4(1)*ZDELTA1 + ZBJhno4(2)*ZDELTA2 + &
      &     ZBJhno4(3)*ZDELTA3 + ZBJhno4(4)*ZDELTA4 + &
      &     ZBJhno4(5)*ZDELTA5 

  ! N2O5 -> NO2 + NO2               
  PRJ(JK,jn2o5)  =  ZBJn2o5(1)*ZDELTA1 + ZBJn2o5(2)*ZDELTA2 +  &
      &     ZBJn2o5(3)*ZDELTA3 + ZBJn2o5(4)*ZDELTA4 +  &
      &     ZBJn2o5(5)*ZDELTA5 + ZBJn2o5(6)*ZDELTA6 

  ! PAN  (QY = 1) -> NO2 + C2O3
  PRJ(JK,jpan) =   ZBJpan(1)*ZDELTA1  + ZBJpan(2)*ZDELTA2 +   &
      &    ZBJpan(3)*ZDELTA3  + ZBJpan(4)*ZDELTA4 +   &
      &    ZBJpan(5)*ZDELTA5  + ZBJpan(6)*ZDELTA6

  ! CH2O -> CO
  PRJ(JK,jach2o)  =  ZBJcoh2(2)*ZDELTA2  +  ZBJcoh2(3)*ZDELTA3 &
      &    + ZBJcoh2(4)*ZDELTA4 +  ZBJcoh2(5)*ZDELTA5 &
      &    + ZBJcoh2(6)*ZDELTA6   

  ! CH2O -> COH + H
  PRJ(JK,jbch2o)  =  ZBJchoh(1)*ZDELTA1 + ZBJchoh(2)*ZDELTA2 &
      &    + ZBJchoh(3)*ZDELTA3 + ZBJchoh(4)*ZDELTA4 &
      &    + ZBJchoh(5)*ZDELTA5 + ZBJchoh(6)*ZDELTA6

  ! H2O2 -> 2OH
  PRJ(JK,jh2o2) = ZBJh2o2(1)*ZDELTA1 + ZBJh2o2(2)*ZDELTA2 &
      &    + ZBJh2o2(3)*ZDELTA3 + ZBJh2o2(4)*ZDELTA4 &
      &    + ZBJh2o2(5)*ZDELTA5 + ZBJh2o2(6)*ZDELTA6 

  ! NO3 -> NO2 + O
  PRJ(JK,jano3)  = ZBJno2o(6)*ZDELTA6 + ZBJno2o(7)*ZDELTA7      

  ! NO3 -> NO
  PRJ(JK,jbno3) = ZBJnoo2(7)*ZDELTA7

  ! CH3OOH -> HCHO + HO2 + OH     
  PRJ(JK,jmepe) = ZBJch3ooh(1)*ZDELTA1 + ZBJch3ooh(2)*ZDELTA2 + &
      &    ZBJch3ooh(3)*ZDELTA3 + ZBJch3ooh(4)*ZDELTA4 + &
      &    ZBJch3ooh(5)*ZDELTA5 + ZBJch3ooh(6)*ZDELTA6 

  ! ALD2 -> HCHO + XO2 + CO + 2HO2 
  PRJ(JK,j45) = ZBJald2(1)*ZDELTA1 + ZBJald2(2)*ZDELTA2 &
      &      + ZBJald2(3)*ZDELTA3 + ZBJald2(4)*ZDELTA4 &
      &      + ZBJald2(5)*ZDELTA5

  ! CH3ONO2 -> HO2 + NO2
  PRJ(JK,jorgn) = ZBJch3ono2(1)*ZDELTA1 + ZBJch3ono2(2)*ZDELTA2 + &
      &    ZBJch3ono2(3)*ZDELTA3 + ZBJch3ono2(4)*ZDELTA4 + &
      &    ZBJch3ono2(5)*ZDELTA5

  ! CH3COCHO -> C2O3 + HO2 + CO       
  PRJ(JK,j74) = ZBJch3cocho(2)*ZDELTA2 + ZBJch3cocho(3)*ZDELTA3 +  &
       &        ZBJch3cocho(4)*ZDELTA4 + ZBJch3cocho(5)*ZDELTA5 + &
       &        ZBJch3cocho(6)*ZDELTA6 + ZBJch3cocho(7)*ZDELTA7

  ! ispd -> 0.333CO + 0.067ALD2 + 0.9CH2O + 0.832PAR + 1.033HO2 + 0.7XO2 + 0.967C2O3
  PRJ(JK,jispd) = ZBJispd(2)*ZDELTA2 + ZBJispd(3)*ZDELTA3 + &
       &          ZBJispd(4)*ZDELTA4 + ZBJispd(5)*ZDELTA5 + &
       &          ZBJispd(6)*ZDELTA6

   !ch3coch3 -> 2CH3O2 + CO
  PRJ(JK,ja_acet) =  ZBJ_a_acet(2)*ZDELTA2 &
       &          +  ZBJ_a_acet(3)*ZDELTA3 + ZBJ_a_acet(4)*ZDELTA4
        
  PRJ(JK,jb_acet) =  ZBJ_b_acet(2)*ZDELTA2 & 
       &          +  ZBJ_b_acet(3)*ZDELTA3 + ZBJ_b_acet(4)*ZDELTA4 
  DO JJ = 1,NPHOTO
     IF (PRJ(JK,JJ) < 0.0_JPRB) THEN
       WRITE(NULOUT,'(a30,2i5,e16.8)') 'NEG. PHOT. RATE - low angle',JK,JJ,PRJ(JK,JJ)
       WRITE(NULOUT,*)'ZDELTA1',ZDELTA1
       CALL ABOR1('tm5_photorates_tropo: error with photolysis')
     ENDIF
  ENDDO

  ELSEIF(PANGLE>80. .and. PANGLE<=85.) THEN
   ! PRJ(JK,jo3d) = 0. ; PRJ(JK,jhno3) = 0. ; PRJ(JK,jhno4) = 0. ; PRJ(JK,jn2o5) = 0.
   ! PRJ(JK,jh2o2) = 0. ; PRJ(JK,jach2o) = 0. ; PRJ(JK,jbch2o) = 0.
   ! PRJ(JK,jpan) = 0. ; PRJ(JK,j45) = 0. ; PRJ(JK,jorgn) = 0. ; PRJ(JK,j74) = 0.
   ! PRJ(JK,jo2) = 0. ; PRJ(JK,jispd) = 0. ; PRJ(JK,ja_acet) = 0.
                                
    ! O2 -> 2O3P
    PRJ(JK,jo2) = ZBJo2(1)*ZDELTA1_spec

    ! O3 -> O(1D) + O2            
    PRJ(JK,jo3d)  =  ZBJo1d(1)*ZDELTA1_spec + ZBJo1d(2)*ZDELTA2 +   &
       &            ZBJo1d(3)*ZDELTA3_spec + ZBJo1d(4)*ZDELTA4 +   &
       &            ZBJo1d(5)*ZDELTA5        
        
    ! HNO3 -> OH + NO2                
    PRJ(JK,jhno3)  = ZBJhno3(1)*ZDELTA1_spec + ZBJhno3(2)*ZDELTA2 + &
       &            ZBJhno3(3)*ZDELTA3_spec + ZBJhno3(4)*ZDELTA4 + &
       &            ZBJhno3(5)*ZDELTA5 + ZBJhno3(6)*ZDELTA6      
    
    ! N2O5 -> NO2 + NO2      
    PRJ(JK,jn2o5)  =  ZBJn2o5(1)*ZDELTA1_spec + ZBJn2o5(2)*ZDELTA2 +  &
       &             ZBJn2o5(3)*ZDELTA3_spec + ZBJn2o5(4)*ZDELTA4 +  &
       &             ZBJn2o5(5)*ZDELTA5  + ZBJn2o5(6)*ZDELTA6 

    ! PAN  (QY = 1)
    PRJ(JK,jpan) = ZBJpan(1)*ZDELTA1_spec + ZBJpan(2)*ZDELTA2 +   &
       &          ZBJpan(3)*ZDELTA3_spec + ZBJpan(4)*ZDELTA4 +   &
       &          ZBJpan(5)*ZDELTA5  + ZBJpan(6)*ZDELTA6  
       
    ! ORGNTR -> HO2 + NO2
    PRJ(JK,jorgn) = ZBJch3ono2(1)*ZDELTA1_spec + ZBJch3ono2(2)*ZDELTA2 +   &
       &           ZBJch3ono2(3)*ZDELTA3_spec + ZBJch3ono2(4)*ZDELTA4 +   &
       &           ZBJch3ono2(5)*ZDELTA5 
       
    ! ALD2 -> HCHO + XO2 + CO + 2HO2
    PRJ(JK,j45) = ZBJald2(1)*ZDELTA1_spec + ZBJald2(2)*ZDELTA2 + &
       &         ZBJald2(3)*ZDELTA3_spec + ZBJald2(4)*ZDELTA4 + &
       &         ZBJald2(5)*ZDELTA5
       
    ! NO2 -> O3
    PRJ(JK,jno2)  =  ZBJno2(1)*ZDELTA1_spec + ZBJno2(2)*ZDELTA2 + &
       &            ZBJno2(3)*ZDELTA3_spec + ZBJno2(4)*ZDELTA4 + &
       &            ZBJno2(5)*ZDELTA5 + ZBJno2(6)*ZDELTA6
                                
    ! CH2O -> CO
    PRJ(JK,jach2o)  =  ZBJcoh2(2)*ZDELTA2 + ZBJcoh2(3)*ZDELTA3_spec + &
        &             ZBJcoh2(4)*ZDELTA4 + ZBJcoh2(5)*ZDELTA5 + &
        &             ZBJcoh2(6)*ZDELTA6

    ! CH2O -> COH + H
    PRJ(JK,jbch2o)  =  ZBJchoh(1)*ZDELTA1_spec + ZBJchoh(2)*ZDELTA2 + &
        &             ZBJchoh(3)*ZDELTA3_spec + ZBJchoh(4)*ZDELTA4 + &
        &             ZBJchoh(5)*ZDELTA5 + ZBJchoh(6)*ZDELTA6
  
    PRJ(JK,jhno4)  =  ZBJhno4(1)*ZDELTA1_spec + ZBJhno4(2)*ZDELTA2 + &
        &            ZBJhno4(3)*ZDELTA3_spec + ZBJhno4(4)*ZDELTA4 + &
        &            ZBJhno4(5)*ZDELTA5                

    ! H2O2 -> 2OH
    PRJ(JK,jh2o2) = ZBJh2o2(1)*ZDELTA1_spec + ZBJh2o2(2)*ZDELTA2 + &
        &          ZBJh2o2(3)*ZDELTA3_spec + ZBJh2o2(4)*ZDELTA4 + &
        &          ZBJh2o2(5)*ZDELTA5 + ZBJh2o2(6)*ZDELTA6

    ! CH3OOH -> HCHO + HO2 + OH              
    PRJ(JK,jmepe) = ZBJch3ooh(1)*ZDELTA1_spec + ZBJch3ooh(2)*ZDELTA2 + &
        &          ZBJch3ooh(3)*ZDELTA3_spec + ZBJch3ooh(4)*ZDELTA4 + &
        &          ZBJch3ooh(5)*ZDELTA5 + ZBJch3ooh(6)*ZDELTA6 

    ! CH3COCHO -> C2O3 + HO2 + CO        
    PRJ(JK,j74) = ZBJch3cocho(2)*ZDELTA2 + ZBJch3cocho(3)*ZDELTA3_spec +  &
        &        ZBJch3cocho(4)*ZDELTA4 + ZBJch3cocho(5)*ZDELTA5 +  &
        &        ZBJch3cocho(6)*ZDELTA6 + ZBJch3cocho(7)*ZDELTA7
    
    ! ispd -> 0.333CO + 0.067ALD2 + 0.9CH2O + 0.832PAR + 1.033HO2 + 0.7XO2 + 0.967C2O3
    PRJ(JK,jispd) = ZBJispd(2)*ZDELTA2 + ZBJispd(3)*ZDELTA3_spec + &
        &          ZBJispd(4)*ZDELTA4 + ZBJispd(5)*ZDELTA5 + &
        &          ZBJispd(6)*ZDELTA6
     
    PRJ(JK,ja_acet) = ZBJ_a_acet(2)*ZDELTA2 + &
        &            ZBJ_a_acet(3)*ZDELTA3_spec + ZBJ_a_acet(4)*ZDELTA4 
    
    PRJ(JK,jb_acet) = ZBJ_b_acet(2)*ZDELTA2 + &
        &            ZBJ_b_acet(3)*ZDELTA3_spec + ZBJ_b_acet(4)*ZDELTA4                

    DO JJ = 1,NPHOTO
     IF (PRJ(JK,JJ) < 0.0_JPRB) THEN
       WRITE(NULOUT,'(a30,2i5,e16.8)') 'NEG. PHOT. RATE - high angle',JK,JJ,PRJ(JK,JJ)
       WRITE(NULOUT,*)'ZDELTA1',ZDELTA1
       CALL ABOR1('tm5_photorates_tropo: error with photolysis')
     ENDIF
    ENDDO

          
  ENDIF ! sza > 80. 
  
  PRJ(JK,jrooh) = PRJ(JK,jmepe)
     
enddo ! layers

!
! correction photolysis for distance sun-earth:
!VH do this in CHEM_TM5.F90
!
!VH esrm2 = sundis(idate(2),idate(3))
!VH rj=rj*esrm2     
     

IF (LHOOK) CALL DR_HOOK('TM5_PHOTORATES_TROPO',1,ZHOOK_HANDLE )
END SUBROUTINE TM5_PHOTORATES_TROPO

