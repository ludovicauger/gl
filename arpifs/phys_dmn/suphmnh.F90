SUBROUTINE SUPHMNH(KULOUT)

!**** *SUPHMNH*   - Initialize common meso_NH MODD_ used in physics for AROME

!     Purpose.
!     --------
!           Initialize MODD_PARAMETERS, MODD_CST, MODD_CONF,
!           MODD_RAIN_ICE_DESCR, MODD_RAIN_ICE_PARAM, MODD_BUDGET  
!           parameters used in meso_NH Physics and aladin/meso_NH physics
!           interface 

!**   Interface.
!     ----------
!        *CALL* *SUPHMNH(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY2

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation AROME 

!     Author.
!     -------
!        Y. Seity and S. Malardel

!     Modifications.
!     --------------
!        Original : 03-02-20
!        G. Hello : 04-01-01 Initialization of convection
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN, ONLY : TSTEP
USE YOMMNH, ONLY : NSPLITR,NRR, NRRL, NRRI,NSV,NSWB_MNH,NGPAR,MINPRR,MACPRR,&
 &MINPRS,MACPRS,MINPRG,MACPRG,MALBDIR,MALBSCA,MVTS,MVEMIS,MSWDIR,MSWDIF,MSFU,&
 &MSFV,MSFRV,MSFTH,MFRTHDS,MUM,MVM,MTM,MQVM,MPABSM,MPSURF,MZZ,MRHODREF,MSFSV,&
 &XSW_BANDS,LOSUBG_COND,LOSUBG_AUCV,LOWARM,LOSIGMAS,LSQUALL,NREFROI1,NREFROI2,&
 &VSQUALL,NPTP,NPRINTFR,NDIAGFR,LDIAGWMAX,NDIAGWMAX,NDTCHEM

USE YOMCST,ONLY : RMD,RDAY,REA,REPSM 
USE YOMDIM,ONLY : NPROMA,NUNDEFLD,NDGLG,NDGUXG,NDLON,NDLUXG
USE YOMARPHY, ONLY :  LGROUND, LKFBCONV,LUSECHEM, LRDUST, LORILAM
USE YOMIOS, ONLY : NPCKFGP 
USE YOMLUN, ONLY : NULNAM
USE YOMGPPB, ONLY : GPARBUF
USE GRIDPOINT_BUFFERS , ONLY :  &
 & ALLOCATE_GRIDPOINT_BUFFER  
USE YOMRIP, ONLY : RSOVR, RSIDEC, RCODEC, NINDAT,RTIMST,RHGMT,NSSSSS,RDECLI,&
 &  REQTIM
USE YOMGC, ONLY : GELAM, GEMU
USE YOMGEM, ONLY : NGPTOT,NGPTOT_CAP
USE YOMCT0 ,ONLY : LTWOTL
USE YEMGEO, ONLY : LMAP
USE YOM_YGFL, ONLY : NGFL_EXT
USE YOMNSV   , ONLY : NSV_CHEMBEG, NSV_CHEMEND, NSV_DSTBEG, NSV_DSTEND, &
 &                    NSV_AERBEG, NSV_AEREND
USE YOMPHY , ONLY : LRAYFM

IMPLICIT NONE
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM)               :: KULOUT ! UNDETERMINED INTENT
INTEGER(KIND=JPIM) ::INDEF,J

REAL(KIND=JPRB) :: ZTSTEP
REAL(KIND=JPRB) :: ZCO2, ZTETA 
REAL(KIND=JPRB), DIMENSION (:,:),ALLOCATABLE :: ZGPAR   
REAL(KIND=JPRB), DIMENSION (:,:),ALLOCATABLE :: ZGPAR2   
INTEGER(KIND=JPIM) :: IEXT,JEXT,IENDC,JKGLO,JF,JLON,IDAY,IMONTH,IYEAR,IMYPROC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"
#include "sc2wrg.intfb.h"
#include "sucvmnh.intfb.h"
#include "abor1.intfb.h"
#include "aroini_cstmnh.h"
#include "aroini_micro.h"
#include "aroini_budget.h"
#include "aroini_turb.h"
#include "aroini_surf.h"
#include "aroini_nsv.h"
#include "aroini_mnhc.h"
#include "whichproc.intfb.h"
#include "fctast.h"
!     ------------------------------------------------------------------
#include "namparar.h"
!     ------------------------------------------------------------------
!         1. Set implicit default values for YOMMNH
!  certaines à mettre en namelist ?
! for microphysics
IF (LHOOK) CALL DR_HOOK('SUPHMNH',0,ZHOOK_HANDLE)
NRR=6      
NRRL=2
NRRI=3
NSWB_MNH=6
!Gwen test condensation sous-maille)
!LOSUBG_COND=.FALSE.
LOSUBG_COND=.FALSE.
LOSIGMAS=.FALSE.
LOSUBG_AUCV=.FALSE.
LOWARM=.TRUE.
NPRINTFR=3600*36
NDIAGFR=-1
LDIAGWMAX=.FALSE.
NDIAGWMAX=1
! for surface
NSV=NGFL_EXT
! for squall line academic case
LSQUALL=.FALSE.
NREFROI1=1
NREFROI2=1 
VSQUALL=0._JPRB 
NPTP=1
! defaultvalue for chemical time step factor
NDTCHEM=1_JPIM

!read namelist for parametrisations
CALL POSNAM(NULNAM,'NAMPARAR')
READ (NULNAM,NAMPARAR)

!       2. Initialisation of MesoNH contantes

CALL AROINI_CSTMNH (KULOUT,LTWOTL,.NOT.LMAP)

!       3. Initialisation for microphysics scheme

ZTSTEP=TSTEP
CALL AROINI_MICRO (KULOUT,ZTSTEP,NSPLITR) 

!       4. Initialisation of Budget

CALL AROINI_BUDGET

!       5. Initialisation of Turbulence scheme

CALL AROINI_TURB

!      6. initialisation of chemistry, aerosols and dust scheme

!IF ((LUSECHEM).OR.(LORILAM).OR.(LRDUST)) THEN
! ANNEE
!
WRITE(KULOUT,*)'NINDAT =',NINDAT
IYEAR = NINDAT / 10000
! MOIS
!
IMONTH = (NINDAT - 10000*IYEAR ) / 100
! JOUR DU MOIS
!
IDAY = NINDAT - 10000*IYEAR - 100*IMONTH
 CALL WHICHPROC(IMYPROC)
 CALL AROINI_MNHC(LUSECHEM, LORILAM, LRDUST, IDAY, IMONTH,&
 &                   IYEAR, KULOUT,IMYPROC)


!      7. initialisation nsv/csv
!
!print*,'avant AROINI_NSV : NSV_CHEMBEG, NSV_CHEMEND =',NSV_CHEMBEG, NSV_CHEMEND

  CALL AROINI_NSV(NSV_CHEMBEG, NSV_CHEMEND, NSV_AERBEG, NSV_AEREND, &
   &               NSV_DSTBEG, NSV_DSTEND)


!      8.Initialisation du buffer contenant les variables pseudo-historiques
! initialisation de la dimension du buffer
IF (LGROUND) THEN
    NGPAR=4*NSWB_MNH+21+NGFL_EXT
ELSE
    NGPAR=0
ENDIF

! allocation du buffer 
IF (NGPAR /= 0) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GPARBUF',GPARBUF,NGPAR,NPCKFGP)
  ALLOCATE (ZGPAR(NGPTOT,NGPAR))
  ALLOCATE (ZGPAR2(NPROMA,NGPAR))
  ZGPAR=0.0_JPRB
  ZGPAR2=0.0_JPRB
  WRITE (KULOUT,*)'GPARBUF%IFIELDS et GPARBUF%IPACK',GPARBUF%IFIELDS,&
   & GPARBUF%IPACK  
ENDIF

INDEF=NUNDEFLD
! initialisation des pointeurs
IF (NGPAR /= 0) THEN
  MINPRR=1
  MACPRR=2
  MINPRS=3
  MACPRS=4
  MINPRG=5
  MACPRG=6
  MALBDIR=7
  MALBSCA=7+NSWB_MNH
  MVTS=MALBSCA+NSWB_MNH
  MVEMIS=MVTS+1
  MSWDIR=MVEMIS+1
  MSWDIF=MSWDIR+NSWB_MNH 
  MSFU=MSWDIF+NSWB_MNH 
  MSFV=MSFU+1
  MSFRV=MSFV+1
  MSFTH=MSFRV+1
  MFRTHDS=MSFTH+1
  MUM=MFRTHDS+1
  MVM=MUM+1
  MTM=MVM+1
  MQVM=MTM+1
  MPABSM=MQVM+1
  MPSURF=MPABSM+1
  MZZ=MPSURF+1
  MRHODREF=MZZ+1
  MSFSV=MRHODREF+1
ELSE
  MINPRR=INDEF
  MACPRR=INDEF
  MINPRS=INDEF
  MACPRS=INDEF
  MINPRG=INDEF
  MACPRG=INDEF
  MALBDIR=INDEF
  MALBSCA=INDEF
  MVTS=INDEF
  MVEMIS=INDEF
  MSWDIR=INDEF
  MSWDIF=INDEF
  MSFU=INDEF 
  MSFV=INDEF
  MSFRV=INDEF
  MSFTH=INDEF
  MFRTHDS=INDEF
  MUM=INDEF
  MVM=INDEF
  MTM=INDEF
  MQVM=INDEF
  MPABSM=INDEF
  MPSURF=INDEF
  MZZ=INDEF
  MRHODREF=INDEF
  MSFSV=INDEF
ENDIF

!       9. Initialisation of surface scheme

!initialisation de ZCO2 pour la surface (Il sera écrasé ensuite sous suecrad/surdi)
ZCO2=360.E-06_JPRB*44.0/RMD
IF (.NOT.ALLOCATED(XSW_BANDS)) ALLOCATE (XSW_BANDS(NSWB_MNH))
!  DO J=1,NSWB_MNH
!    XSW_BANDS(J)=((RLIMIT(J)+RLIMIT(J+1))/2.)*10E-6
!  ENDDO
!On initialise en dur pour l'instant xsw_bands, mais il serait mieux de le
!faire dans le setup du rayonnement (suswn)
IF(NSWB_MNH==6) THEN
  XSW_BANDS(1)=0.215_JPRB
  XSW_BANDS(2)=0.345_JPRB
  XSW_BANDS(3)=0.565_JPRB
  XSW_BANDS(4)=0.94_JPRB
  XSW_BANDS(5)=1.785_JPRB
  XSW_BANDS(6)=3.19_JPRB
  XSW_BANDS=XSW_BANDS*0.000001_JPRB
ELSE
  CALL ABOR1('NSWB_MNH /= 6 not coded in AROME')
ENDIF

IF (LGROUND) THEN
  ! calculation of astronomical parameters needed by ini_surf
  RHGMT=REAL(MOD(NSSSSS,NINT(RDAY)),JPRB) 
  ZTETA=RTETA(RTIMST)
  RDECLI=RDS(ZTETA)
  REQTIM=RET(ZTETA)
  RSOVR =REQTIM+RHGMT
  RCODEC=COS(RDECLI)
  RSIDEC=SIN(RDECLI)

  JEXT=NDGLG-NDGUXG
  IEXT=NDLON-NDLUXG

  CALL AROINI_SURF (NGPTOT,NGPTOT_CAP,NPROMA,NGFL_EXT,NSWB_MNH,IEXT,&
   & JEXT,ZCO2,GEMU,GELAM,RSOVR,&
   & RSIDEC,RCODEC,&
   & ZGPAR(:,MALBDIR:MALBDIR+NSWB_MNH-1),ZGPAR(:,MALBSCA:MALBSCA+NSWB_MNH-1),&
   & ZGPAR(:,MVEMIS),ZGPAR(:,MVTS),XSW_BANDS)  

  DO JKGLO=1,NGPTOT,NPROMA
    IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
    DO JF=1,NGPAR
      DO JLON=1,IENDC
        ZGPAR2(JLON,JF)=ZGPAR(JKGLO+JLON-1,JF)
      ENDDO
    ENDDO
 
    CALL SC2WRG (GPARBUF,1 ,JKGLO,1 ,IENDC , ZGPAR2, 1,NGPAR )
  ENDDO
  DEALLOCATE(ZGPAR)
  DEALLOCATE(ZGPAR2)
  
ENDIF

!         10. Write in kulout
WRITE(UNIT=KULOUT,FMT='('' COMMON YOMMNH '')')
WRITE(UNIT=KULOUT,FMT='('' LOSUBG_COND = '',L5, &
 & '' LOSUBG_AUCV = '',L5,''LOSIGMAS ='',L5,''LSQUALL = '',L5)')&
 & LOSUBG_COND, LOSUBG_AUCV,LOSIGMAS,LSQUALL  
DO J=1,NSWB_MNH
   WRITE(UNIT=KULOUT,FMT='('' XSW_BANDS = '',f10.9,I3)') XSW_BANDS(J),J
 ENDDO
WRITE(UNIT=KULOUT,FMT='('' NREFROI1 = '',I3, &
 & '' NREFROI2 = '',I3,'' VSQUALL = '',f6.2)')NREFROI1, NREFROI2,VSQUALL  
WRITE(UNIT=KULOUT,FMT='('' NGPAR = '',I3, &
 & '' MINPRR = '',I3,'' MACPRR = '',I3,'' MINPRS = '',I3,&
 & '' MACPRS = '',I3,'' MINPRG = '',I3,'' MACPRG = '',I3)')&
 & NGPAR,MINPRR,MACPRR,MINPRS,MACPRS,MINPRG,MACPRG  
WRITE(UNIT=KULOUT,FMT='(''MSFU  = '',I3, &
 & '' MSFV = '',I3,'' MSFRV = '',I3,'' MSFTH = '',I3,&
 & '' MFRTHDS = '',I3,'' MUM = '',I3,'' MVM = '',I3)')&
 & MSFU,MSFV ,MSFRV ,MSFTH ,MFRTHDS ,MUM,MVM  
WRITE(UNIT=KULOUT,FMT='(''MTM  = '',I3, &
 & '' MQVM = '',I3,'' MPABSM = '',I3,'' MPSURF = '',I3,&
 & '' MZZ = '',I3,'' MSFVS = '',I3)')&
 & MTM ,MQVM,MPABSM ,MPSURF , MZZ, MSFSV
WRITE(UNIT=KULOUT,FMT='('' MALBDIR = '',I3, &
 & '' MALBSCA = '',I3,'' MVTS = '',I3,'' MVEMIS = '',I3,&
 & ''NSWB_MNH = '',I3,''NPRINTFR = '',I3,''MSWDIR = '',I3,&
 & ''MSWDIF = '',I3,'' NPTP = '',I3,'' NDIAGFR = '',I3)')&
 & MALBDIR,MALBSCA,MVTS,MVEMIS,NSWB_MNH,NPRINTFR,MSWDIR,MSWDIF,NPTP,NDIAGFR  
WRITE(UNIT=KULOUT,FMT='('' LDIAGWMAX = '',L5, &
 & '' NDIAGWMAX = '',I3,'' NDTCHEM = '',I3)')&
 & LDIAGWMAX, NDIAGWMAX,NDTCHEM  
WRITE(UNIT=KULOUT,FMT='('' NSV_CHEMBEG = '',I3, &
 & '' NSV_CHEMEND = '',I3,'' NSV_AERBEG = '',I3,'' NSV_AEREND = '',I3,&
 & ''NSV_DSTBEG = '',I3,''NSV_DSTEND = '',I3)')&
 & NSV_CHEMBEG,NSV_CHEMEND,NSV_AERBEG,NSV_AEREND,NSV_DSTBEG,NSV_DSTEND 

IF(LKFBCONV) THEN
  CALL SUCVMNH(KULOUT)
ENDIF


! -----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPHMNH',1,ZHOOK_HANDLE)
END SUBROUTINE SUPHMNH
