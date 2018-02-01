SUBROUTINE MWAVE_OBSOP_TEST (ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                           & KOBS, KLEV, KMAXCHANNELS, &       ! in: dimensions     
                          &  yd_mwave_phys_fw, yd_mwave_phys_tl, yd_mwave_rad, YDGP5, YDVARBC) ! in: 2d/3d fields, FW/TL
!DEC$ OPTIMIZE:1

!**** Linearity and adjoint tests of observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    December 2005

!     1. Call MWAVE_OBSOP
!     2. Call MWAVE_OBSOP_TL
!     3. Call MWAVE_OBSOP with different scaling factor for finite differences
!     4. Call MWAVE_OBSOP_TL with fixed (small) perturbation
!     5. Call MWAVE_OBSOP_AD with TL perturbation
!     6. Print results to log file

!     MWAVE_OBSOP_TEST is called from MWAVE_OBSOP_SCREEN 

!     Modifications:
!     September 2006, P. Bauer, Use new F90   types
!     07 May 2008     A. Geer   Multiple sensor version
!     10 June 2009    A. Geer   Passive mode enabled; per-channel status flag
!     16-Dec-2009     F. Karbou Surface emissivity estimation
!     21-Sep-2010     A. Geer   All-sky AMSU-A

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

USE YOMLUN  , ONLY: NULERR
!* IFS
USE YOMMWAVE, ONLY: MWAVE_PHYS_TYPE, MWAVE_RAD_TYPE, MWAVE_ID, &    
 & MWAVE_OK, MWAVE_OK_A1, MWAVE_OK_A3     
USE YOMCST,   ONLY: RPI
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE GOM_PLUS, ONLY: TYPE_GOM_PLUS

IMPLICIT NONE
         
!* Common variables
TYPE(IFS_DBASE_VIEW), INTENT(INOUT)     :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER (KIND=JPIM), INTENT    (IN) :: KOBS, KLEV, KMAXCHANNELS

TYPE (MWAVE_PHYS_TYPE), INTENT (IN) :: YD_MWAVE_PHYS_FW (KOBS), YD_MWAVE_PHYS_TL (KOBS)
TYPE (MWAVE_RAD_TYPE) , INTENT (IN) :: YD_MWAVE_RAD     (KOBS)

TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5 
TYPE(CLASS_VARBC), INTENT(IN) :: YDVARBC 

!* Local variables
INTEGER (KIND=JPIM), PARAMETER :: JPHYS = 3
REAL (KIND=JPRB), TARGET :: ZPHYS_P    (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_PH   (KOBS,KLEV+1,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_T    (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_Z    (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_Q    (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_CC   (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_CWC  (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_CIC  (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_RFL  (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_SFL  (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_CRFL (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_CSFL (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_PFRC (KOBS,KLEV,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_U10  (KOBS,JPHYS) 
REAL (KIND=JPRB), TARGET :: ZPHYS_V10  (KOBS,JPHYS) 
REAL (KIND=JPRB), TARGET :: ZPHYS_T2M  (KOBS,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_Q2M  (KOBS,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_TSK  (KOBS,JPHYS) 
REAL (KIND=JPRB), TARGET :: ZPHYS_LSM  (KOBS,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_SIM  (KOBS,JPHYS)
REAL (KIND=JPRB), TARGET :: ZPHYS_OROG (KOBS,JPHYS)
              
TYPE (MWAVE_PHYS_TYPE) :: YL_PHYS_FW (KOBS), YL_PHYS_TL (KOBS), YL_PHYS_AD (KOBS)
TYPE (MWAVE_RAD_TYPE)  :: YL_ZRAD    (SIZE(YD_MWAVE_RAD))

REAL (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZTB_FW, ZTB_FD, ZTB_TL, ZTB_LIN
REAL (KIND=JPRB), DIMENSION (KOBS,KMAXCHANNELS) :: ZEE_FW

REAL    (KIND=JPRB) :: ZIP_TL, ZIP_AD, ZZ, ZMP, ZDTOR
INTEGER (KIND=JPIM) :: I, ILEV, ICHANNELS, JSAT, INCHAN, INALLOBS

INTEGER (KIND=JPIM), PARAMETER :: JPKS = KIND (ZZ)

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
#include "mwave_obsop.intfb.h"
#include "mwave_obsop_tl.intfb.h"
#include "mwave_obsop_ad.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_OBSOP_TEST',0,ZHOOK_HANDLE)

INALLOBS = SIZE(YD_MWAVE_RAD)

ZDTOR = RPI / 180.0_JPRB 

!* Local allocation
DO I = 1, KOBS
  YL_PHYS_FW (I) % NLEVELS   = KLEV

  YL_PHYS_FW (I) % P   => ZPHYS_P   (I,:,1)
  YL_PHYS_FW (I) % PH  => ZPHYS_PH  (I,:,1)
  YL_PHYS_FW (I) % T   => ZPHYS_T   (I,:,1)
  YL_PHYS_FW (I) % Z   => ZPHYS_Z   (I,:,1)
  YL_PHYS_FW (I) % Q   => ZPHYS_Q   (I,:,1)
  YL_PHYS_FW (I) % RFL => ZPHYS_RFL (I,:,1)
  YL_PHYS_FW (I) % SFL => ZPHYS_SFL (I,:,1)
  YL_PHYS_FW (I) % CRFL => ZPHYS_CRFL (I,:,1)
  YL_PHYS_FW (I) % CSFL => ZPHYS_CSFL (I,:,1)
  YL_PHYS_FW (I) % CWC => ZPHYS_CWC   (I,:,1)
  YL_PHYS_FW (I) % CIC => ZPHYS_CIC   (I,:,1)
  YL_PHYS_FW (I) % CC  => ZPHYS_CC    (I,:,1)
  YL_PHYS_FW (I) % PFRC => ZPHYS_PFRC (I,:,1)
  YL_PHYS_FW (I) % U10   => ZPHYS_U10 (I,1)
  YL_PHYS_FW (I) % V10   => ZPHYS_V10 (I,1)
  YL_PHYS_FW (I) % T2M   => ZPHYS_T2M (I,1)
  YL_PHYS_FW (I) % Q2M   => ZPHYS_Q2M (I,1)
  YL_PHYS_FW (I) % TSK   => ZPHYS_TSK (I,1)
  YL_PHYS_FW (I) % LSM   => ZPHYS_LSM (I,1)
  YL_PHYS_FW (I) % SIM   => ZPHYS_SIM (I,1)
  YL_PHYS_FW (I) % OROG  => ZPHYS_OROG (I,1)

  YL_PHYS_TL (I) % NLEVELS   = KLEV 

  YL_PHYS_TL (I) % P   => ZPHYS_P   (I,:,2)
  YL_PHYS_TL (I) % PH  => ZPHYS_PH  (I,:,2)
  YL_PHYS_TL (I) % T   => ZPHYS_T   (I,:,2)
  YL_PHYS_TL (I) % Z   => ZPHYS_Z   (I,:,2)
  YL_PHYS_TL (I) % Q   => ZPHYS_Q   (I,:,2)
  YL_PHYS_TL (I) % RFL => ZPHYS_RFL (I,:,2)
  YL_PHYS_TL (I) % SFL => ZPHYS_SFL (I,:,2)
  YL_PHYS_TL (I) % CRFL => ZPHYS_CRFL (I,:,2)
  YL_PHYS_TL (I) % CSFL => ZPHYS_CSFL (I,:,2)
  YL_PHYS_TL (I) % CWC => ZPHYS_CWC (I,:,2)
  YL_PHYS_TL (I) % CIC => ZPHYS_CIC (I,:,2)
  YL_PHYS_TL (I) % CC  => ZPHYS_CC  (I,:,2)
  YL_PHYS_TL (I) % PFRC => ZPHYS_PFRC (I,:,2)
  YL_PHYS_TL (I) % U10   => ZPHYS_U10 (I,2)
  YL_PHYS_TL (I) % V10   => ZPHYS_V10 (I,2)
  YL_PHYS_TL (I) % T2M   => ZPHYS_T2M (I,2)
  YL_PHYS_TL (I) % Q2M   => ZPHYS_Q2M (I,2)
  YL_PHYS_TL (I) % TSK   => ZPHYS_TSK (I,2)
  YL_PHYS_TL (I) % LSM   => ZPHYS_LSM (I,2)
  YL_PHYS_TL (I) % SIM   => ZPHYS_SIM (I,2)
  YL_PHYS_TL (I) % OROG  => ZPHYS_OROG (I,2)

  YL_PHYS_AD (I) % NLEVELS   = KLEV    

  YL_PHYS_AD (I) % P   => ZPHYS_P   (I,:,3)
  YL_PHYS_AD (I) % PH  => ZPHYS_PH  (I,:,3)
  YL_PHYS_AD (I) % T   => ZPHYS_T   (I,:,3)
  YL_PHYS_AD (I) % Z   => ZPHYS_Z   (I,:,3)
  YL_PHYS_AD (I) % Q   => ZPHYS_Q   (I,:,3)
  YL_PHYS_AD (I) % RFL => ZPHYS_RFL (I,:,3)
  YL_PHYS_AD (I) % SFL => ZPHYS_SFL (I,:,3)
  YL_PHYS_AD (I) % CRFL => ZPHYS_CRFL (I,:,3)
  YL_PHYS_AD (I) % CSFL => ZPHYS_CSFL (I,:,3)
  YL_PHYS_AD (I) % CWC => ZPHYS_CWC (I,:,3)
  YL_PHYS_AD (I) % CIC => ZPHYS_CIC (I,:,3)
  YL_PHYS_AD (I) % CC  => ZPHYS_CC  (I,:,3)
  YL_PHYS_AD (I) % PFRC => ZPHYS_PFRC (I,:,3)
  YL_PHYS_AD (I) % U10   => ZPHYS_U10 (I,3)
  YL_PHYS_AD (I) % V10   => ZPHYS_V10 (I,3)
  YL_PHYS_AD (I) % T2M   => ZPHYS_T2M (I,3)
  YL_PHYS_AD (I) % Q2M   => ZPHYS_Q2M (I,3)
  YL_PHYS_AD (I) % TSK   => ZPHYS_TSK (I,3)
  YL_PHYS_AD (I) % LSM   => ZPHYS_LSM (I,3)
  YL_PHYS_AD (I) % SIM   => ZPHYS_SIM (I,3)
  YL_PHYS_AD (I) % OROG  => ZPHYS_OROG (I,3)
ENDDO

DO I = 1, INALLOBS       
  YL_ZRAD (I) = YD_MWAVE_RAD (I)
ENDDO

!*** Linearity test
DO I = 1, KOBS
  YL_PHYS_FW (I) % P   (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % P   (1:KLEV)  
  YL_PHYS_FW (I) % PH  (1:KLEV+1) = YD_MWAVE_PHYS_FW (I) % PH  (1:KLEV+1)
  YL_PHYS_FW (I) % T   (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % T   (1:KLEV)  
  YL_PHYS_FW (I) % Q   (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % Q   (1:KLEV)  

  YL_PHYS_FW (I) % RFL (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % RFL (1:KLEV)  
  YL_PHYS_FW (I) % SFL (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % SFL (1:KLEV)  
  YL_PHYS_FW (I) % CRFL (1:KLEV)  = YD_MWAVE_PHYS_FW (I) % CRFL (1:KLEV)  
  YL_PHYS_FW (I) % CSFL (1:KLEV)  = YD_MWAVE_PHYS_FW (I) % CSFL (1:KLEV) 
  YL_PHYS_FW (I) % CWC (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CWC (1:KLEV)  
  YL_PHYS_FW (I) % CIC (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CIC (1:KLEV)  
  YL_PHYS_FW (I) % CC  (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CC  (1:KLEV)  
  YL_PHYS_FW (I) % PFRC(1:KLEV)   = YD_MWAVE_PHYS_FW (I) % PFRC(1:KLEV)  

  YL_PHYS_FW (I) % T2M            = YD_MWAVE_PHYS_FW (I) % T2M           
  YL_PHYS_FW (I) % Q2M            = YD_MWAVE_PHYS_FW (I) % Q2M           
  YL_PHYS_FW (I) % U10            = YD_MWAVE_PHYS_FW (I) % U10           
  YL_PHYS_FW (I) % V10            = YD_MWAVE_PHYS_FW (I) % V10           
  YL_PHYS_FW (I) % TSK            = YD_MWAVE_PHYS_FW (I) % TSK           

  YL_PHYS_FW (I) % LSM            = YD_MWAVE_PHYS_FW (I) % LSM           
  YL_PHYS_FW (I) % SIM            = YD_MWAVE_PHYS_FW (I) % SIM      
  YL_PHYS_FW (I) % OROG           = YD_MWAVE_PHYS_FW (I) % OROG  
 
  YL_PHYS_TL (I) % P   (1:KLEV)   = YD_MWAVE_PHYS_TL (I) % P   (1:KLEV)  
  YL_PHYS_TL (I) % PH  (1:KLEV+1) = YD_MWAVE_PHYS_TL (I) % PH  (1:KLEV+1)
  YL_PHYS_TL (I) % T   (1:KLEV)   = YD_MWAVE_PHYS_TL (I) % T   (1:KLEV)  
  YL_PHYS_TL (I) % Q   (1:KLEV)   = YD_MWAVE_PHYS_TL (I) % Q   (1:KLEV)  

  YL_PHYS_TL (I) % RFL (1:KLEV)   = YD_MWAVE_PHYS_TL (I) % RFL (1:KLEV)  
  YL_PHYS_TL (I) % SFL (1:KLEV)   = YD_MWAVE_PHYS_TL (I) % SFL (1:KLEV)  
  YL_PHYS_TL (I) % CRFL (1:KLEV)  = YD_MWAVE_PHYS_TL (I) % CRFL (1:KLEV)  
  YL_PHYS_TL (I) % CSFL (1:KLEV)  = YD_MWAVE_PHYS_TL (I) % CSFL (1:KLEV) 
  YL_PHYS_TL (I) % CWC (1:KLEV)   = YD_MWAVE_PHYS_TL (I) % CWC (1:KLEV)  
  YL_PHYS_TL (I) % CIC (1:KLEV)   = YD_MWAVE_PHYS_TL (I) % CIC (1:KLEV)  
  YL_PHYS_TL (I) % CC  (1:KLEV)   = YD_MWAVE_PHYS_TL (I) % CC  (1:KLEV)  
  YL_PHYS_TL (I) % PFRC(1:KLEV)   = YD_MWAVE_PHYS_TL (I) % PFRC(1:KLEV)  

  YL_PHYS_TL (I) % T2M            = YD_MWAVE_PHYS_TL (I) % T2M           
  YL_PHYS_TL (I) % Q2M            = YD_MWAVE_PHYS_TL (I) % Q2M           
  YL_PHYS_TL (I) % U10            = YD_MWAVE_PHYS_TL (I) % U10           
  YL_PHYS_TL (I) % V10            = YD_MWAVE_PHYS_TL (I) % V10                  
  YL_PHYS_TL (I) % TSK            = YD_MWAVE_PHYS_TL (I) % TSK        

  YL_PHYS_TL (I) % LSM            = 0.0_JPRB  
  YL_PHYS_TL (I) % SIM            = 0.0_JPRB      
  YL_PHYS_TL (I) % OROG           = 0.0_JPRB 
   
ENDDO

CALL MWAVE_OBSOP_TL (ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                   & KOBS, KLEV, KMAXCHANNELS, YL_PHYS_FW, YL_PHYS_TL, YL_ZRAD, LDMWAVE_ADTEST = .TRUE.)
                     
DO I = 1, KOBS

  ZTB_FW (I,1:KMAXCHANNELS) = YL_ZRAD (I) % FW (1:KMAXCHANNELS)
  ZTB_TL (I,1:KMAXCHANNELS) = YL_ZRAD (I) % TL (1:KMAXCHANNELS)
  ZEE_FW (I,1:KMAXCHANNELS) = YL_ZRAD (I) % EMIS_RTIN (1:KMAXCHANNELS)

  YL_PHYS_FW (I) % P   (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % P   (1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % P   (1:KLEV)   
  YL_PHYS_FW (I) % PH  (1:KLEV+1) = YD_MWAVE_PHYS_FW (I) % PH  (1:KLEV+1) &
                                  & + YD_MWAVE_PHYS_TL (I) % PH  (1:KLEV+1) 
  YL_PHYS_FW (I) % T   (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % T   (1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % T   (1:KLEV)   
  YL_PHYS_FW (I) % Q   (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % Q   (1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % Q   (1:KLEV)   

  YL_PHYS_FW (I) % RFL (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % RFL (1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % RFL (1:KLEV)   
  YL_PHYS_FW (I) % SFL (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % SFL (1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % SFL (1:KLEV)   
  YL_PHYS_FW (I) % CRFL (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CRFL (1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % CRFL (1:KLEV)   
  YL_PHYS_FW (I) % CSFL (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CSFL (1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % CSFL (1:KLEV)   
  YL_PHYS_FW (I) % CWC (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CWC (1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % CWC (1:KLEV)   
  YL_PHYS_FW (I) % CIC (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CIC (1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % CIC (1:KLEV)   
  YL_PHYS_FW (I) % CC  (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CC  (1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % CC  (1:KLEV)   
  YL_PHYS_FW (I) % PFRC(1:KLEV)   = YD_MWAVE_PHYS_FW (I) % PFRC(1:KLEV)   &
                                  & + YD_MWAVE_PHYS_TL (I) % PFRC(1:KLEV)   

  YL_PHYS_FW (I) % T2M = YD_MWAVE_PHYS_FW (I) % T2M + YD_MWAVE_PHYS_TL (I) % T2M            
  YL_PHYS_FW (I) % Q2M = YD_MWAVE_PHYS_FW (I) % Q2M + YD_MWAVE_PHYS_TL (I) % Q2M            
  YL_PHYS_FW (I) % U10 = YD_MWAVE_PHYS_FW (I) % U10 + YD_MWAVE_PHYS_TL (I) % U10            
  YL_PHYS_FW (I) % V10 = YD_MWAVE_PHYS_FW (I) % V10 + YD_MWAVE_PHYS_TL (I) % V10         
  YL_PHYS_FW (I) % TSK = YD_MWAVE_PHYS_FW (I) % TSK + YD_MWAVE_PHYS_TL (I) % TSK            
ENDDO

CALL MWAVE_OBSOP (ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                & KOBS, KLEV, KMAXCHANNELS, YL_PHYS_FW, YL_ZRAD, YDGP5, YDVARBC)

DO I = 1, KOBS 

  JSAT   = YL_ZRAD(I) % ISAT
  INCHAN = MWAVE_ID(JSAT) % NCHANNELS                   

    ! Sometimes adding FW to TL gives negative Q and a failure code, so ignore those
    ! by checking yl_zrad rather than yd_mwave_rad
  IF (MWAVE_OK_A1(YL_ZRAD (I) % SCREEN(1:INCHAN))) THEN   

    ZTB_FD  (I,1:INCHAN) = YL_ZRAD (I) % FW (1:INCHAN)
    ZTB_LIN (I,1:INCHAN) = 999.9_JPRB

    WHERE (ZTB_TL (I,1:INCHAN) /= 0.0_JPRB) ZTB_LIN (I,1:INCHAN) = &
      & (ZTB_FD (I,1:INCHAN) - ZTB_FW  (I,1:INCHAN)) / ZTB_TL (I,1:INCHAN)

      WRITE (NULERR,"(a23,i5,1x,i5,1x,f10.5,1x,f10.5,30(1x,f10.5))") &
        & 'MWAVE_OBSOP_TEST TL: ', I, JSAT, &
        & YL_ZRAD (I) % LAT, YL_ZRAD (I) % LON, &
      & ZTB_LIN (I,1:INCHAN)

    ENDIF
  ENDDO

!*** Adjoint test
!* Produce RTTOVSCATT_AD input: TB's, tendencies and surface precip
DO I = 1, KOBS
  YL_PHYS_FW (I) % P   (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % P   (1:KLEV)  
  YL_PHYS_FW (I) % PH  (1:KLEV+1) = YD_MWAVE_PHYS_FW (I) % PH  (1:KLEV+1)
  YL_PHYS_FW (I) % T   (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % T   (1:KLEV)  
  YL_PHYS_FW (I) % Q   (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % Q   (1:KLEV)  

  YL_PHYS_FW (I) % RFL (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % RFL (1:KLEV)  
  YL_PHYS_FW (I) % SFL (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % SFL (1:KLEV)  
  YL_PHYS_FW (I) % CRFL (1:KLEV)  = YD_MWAVE_PHYS_FW (I) % CRFL (1:KLEV)  
  YL_PHYS_FW (I) % CSFL (1:KLEV)  = YD_MWAVE_PHYS_FW (I) % CSFL (1:KLEV)  
  YL_PHYS_FW (I) % CWC (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CWC (1:KLEV)  
  YL_PHYS_FW (I) % CIC (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CIC (1:KLEV)  
  YL_PHYS_FW (I) % CC  (1:KLEV)   = YD_MWAVE_PHYS_FW (I) % CC  (1:KLEV)  
  YL_PHYS_FW (I) % PFRC(1:KLEV)   = YD_MWAVE_PHYS_FW (I) % PFRC(1:KLEV)

  YL_PHYS_FW (I) % T2M            = YD_MWAVE_PHYS_FW (I) % T2M           
  YL_PHYS_FW (I) % Q2M            = YD_MWAVE_PHYS_FW (I) % Q2M           
  YL_PHYS_FW (I) % U10            = YD_MWAVE_PHYS_FW (I) % U10           
  YL_PHYS_FW (I) % V10            = YD_MWAVE_PHYS_FW (I) % V10           
  YL_PHYS_FW (I) % TSK            = YD_MWAVE_PHYS_FW (I) % TSK           

  YL_PHYS_FW (I) % LSM            = YD_MWAVE_PHYS_FW (I) % LSM           
  YL_PHYS_FW (I) % SIM            = YD_MWAVE_PHYS_FW (I) % SIM      
  YL_PHYS_FW (I) % OROG           = YD_MWAVE_PHYS_FW (I) % OROG  

  !* Initialize
  YL_PHYS_AD (I) % P   (1:KLEV)   = 0.0_JPRB
  YL_PHYS_AD (I) % PH  (1:KLEV+1) = 0.0_JPRB 
  YL_PHYS_AD (I) % T   (1:KLEV)   = 0.0_JPRB 
  YL_PHYS_AD (I) % Q   (1:KLEV)   = 0.0_JPRB 

  YL_PHYS_AD (I) % RFL (1:KLEV)   = 0.0_JPRB 
  YL_PHYS_AD (I) % SFL (1:KLEV)   = 0.0_JPRB 
  YL_PHYS_AD (I) % CRFL (1:KLEV)  = 0.0_JPRB 
  YL_PHYS_AD (I) % CSFL (1:KLEV)  = 0.0_JPRB 
  YL_PHYS_AD (I) % CWC (1:KLEV)   = 0.0_JPRB 
  YL_PHYS_AD (I) % CIC (1:KLEV)   = 0.0_JPRB 
  YL_PHYS_AD (I) % CC  (1:KLEV)   = 0.0_JPRB 
  YL_PHYS_AD (I) % PFRC(1:KLEV)   = 0.0_JPRB 

  YL_PHYS_AD (I) % T2M            = 0.0_JPRB 
  YL_PHYS_AD (I) % Q2M            = 0.0_JPRB 
  YL_PHYS_AD (I) % U10            = 0.0_JPRB 
  YL_PHYS_AD (I) % V10            = 0.0_JPRB 
  YL_PHYS_AD (I) % TSK            = 0.0_JPRB

  YL_PHYS_AD (I) % LSM            = 0.0_JPRB 
  YL_PHYS_AD (I) % SIM            = 0.0_JPRB      
  YL_PHYS_AD (I) % OROG           = 0.0_JPRB 

  JSAT   = YL_ZRAD(I) % ISAT
    INCHAN = MWAVE_ID(JSAT) % NCHANNELS                                       
                                    
    DO ICHANNELS = 1, INCHAN
    IF (MWAVE_OK(YD_MWAVE_RAD (I) % SCREEN(ICHANNELS))) THEN
      YL_ZRAD (I) % AD (ICHANNELS) = ZTB_TL (I,ICHANNELS)
      ELSE
      YL_ZRAD (I) % AD (ICHANNELS) = 0.0_JPRB
      ENDIF
    ENDDO

  YL_ZRAD (I) % EMIS_RTIN (1:KMAXCHANNELS) = ZEE_FW (I,1:KMAXCHANNELS)
  YL_ZRAD (I) % SCREEN(:) = YD_MWAVE_RAD (I) % SCREEN(:)
  YL_ZRAD (I) % OERR(:)   = YD_MWAVE_RAD (I) % OERR(:)
  YL_ZRAD (I) % ZENITH(:) = YD_MWAVE_RAD (I) % ZENITH(:)
  YL_ZRAD (I) % AZIMUTH   = YD_MWAVE_RAD (I) % AZIMUTH

  ENDDO
      
CALL MWAVE_OBSOP_AD (ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                   & KOBS, KLEV, KMAXCHANNELS, 0, YL_PHYS_FW, YL_PHYS_AD, YL_ZRAD, LDMWAVE_ADTEST = .TRUE.) 

ZIP_TL = 0.0_JPRB
ZIP_AD = 0.0_JPRB

!* 1st scalar product: operator output   
DO I = 1, KOBS 

  JSAT   = YL_ZRAD(I) % ISAT
  INCHAN = MWAVE_ID(JSAT) % NCHANNELS                   
 
      DO ICHANNELS = 1, INCHAN
    IF (MWAVE_OK(YD_MWAVE_RAD (I) % SCREEN(ICHANNELS))) THEN
      ZIP_TL = ZIP_TL + ZTB_TL (I,ICHANNELS) * ZTB_TL (I,ICHANNELS)
      ENDIF
      ENDDO
  ENDDO
         
!* 2nd scalar product: operator input   
DO I = 1, KOBS                   
  DO ILEV = 1, KLEV
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % P   (ILEV) * YL_PHYS_TL (I) % P   (ILEV) 
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % PH  (ILEV) * YL_PHYS_TL (I) % PH  (ILEV) 
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % T   (ILEV) * YL_PHYS_TL (I) % T   (ILEV) 
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % Q   (ILEV) * YL_PHYS_TL (I) % Q   (ILEV) 

    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % RFL (ILEV) * YL_PHYS_TL (I) % RFL (ILEV) 
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % SFL (ILEV) * YL_PHYS_TL (I) % SFL (ILEV) 
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % CRFL(ILEV) * YL_PHYS_TL (I) % CRFL(ILEV) 
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % CSFL(ILEV) * YL_PHYS_TL (I) % CSFL(ILEV) 
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % CWC (ILEV) * YL_PHYS_TL (I) % CWC (ILEV) 
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % CIC (ILEV) * YL_PHYS_TL (I) % CIC (ILEV) 
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % CC  (ILEV) * YL_PHYS_TL (I) % CC  (ILEV) 
    ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % PFRC(ILEV) * YL_PHYS_TL (I) % PFRC(ILEV) 
  ENDDO

  ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % PH (KLEV+1) * YL_PHYS_TL (I) % PH (KLEV+1) 

  ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % T2M * YL_PHYS_TL (I) % T2M 
  ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % Q2M * YL_PHYS_TL (I) % Q2M 
  ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % U10 * YL_PHYS_TL (I) % U10 
  ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % V10 * YL_PHYS_TL (I) % V10 
  ZIP_AD = ZIP_AD + YL_PHYS_AD (I) % TSK * YL_PHYS_TL (I) % TSK 

ENDDO

!* Evaluate vs. machine precision  
IF (MWAVE_OK_A3(INALLOBS,KOBS,YD_MWAVE_RAD)) THEN  
  IF (ZIP_TL == 0.0) THEN
      ZZ = 1.0_JPRB
  ELSE
      ZZ = ZIP_TL
  ENDIF
  ZMP = ABS(REAL(REAL(ZIP_TL,JPKS)-REAL(ZIP_AD,JPKS),JPKS)/EPSILON(ZZ)/ZZ)

  WRITE (NULERR,"(a23,1x,F20.1,2(1x,e30.10))") 'MWAVE_OBSOP_TEST AD: ', ZMP, ZIP_TL, ZIP_AD

ENDIF

IF (LHOOK) CALL DR_HOOK ('MWAVE_OBSOP_TEST',1,ZHOOK_HANDLE) 

END SUBROUTINE MWAVE_OBSOP_TEST
