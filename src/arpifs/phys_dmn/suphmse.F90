SUBROUTINE SUPHMSE(KULOUT)

!**** *SUPHMSE*   - Initialize common meso_NH MODD_ used in physics for AROME

!     Purpose.
!     --------
!           Initialize MODD_PARAMETERS, MODD_CST, MODD_CONF,
!           MODD_RAIN_ICE_DESCR, MODD_RAIN_ICE_PARAM, MODD_BUDGET  
!           parameters used in meso_NH Physics and aladin/meso_NH physics
!           interface 

!**   Interface.
!     ----------
!        *CALL* *SUPHMSE(KULOUT)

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
!        R. Zaaboul

!     Modifications.
!     --------------
!        Original : 28-Feb-2006
!        Y. Seity : 28-March-2007 Move chemistry setup from suphmpa
!        A. Alias : 13-June-2007 Set IIEXT and IJEXT for LELAM=.F. and 
!                                new call to aroini_surf when ARPEGE
!        A. Alias : 26-Sept-2007 Call to aroini_surf modified
!        Y. Seity : 11-Jan-2008 Call to aroini_surf modified to check date
!        Y. Seity : 30-01-2008 Add arguments to aroini_surf 
!        M. Mkhtari:01-02-2011 add aroini_wet_dep and the key LMDUST   
!        B. Decharme : 12-2010 Add arguments to aroini_surf for Earth System Model 
!        B. Decharme : 12-2009 Zenithal angle as in ARPEGE/ALADIN 
!        R. El Khatib 16-Jun-2010 Namelist
!        P.Marguinaud 10-Aug-2010 More namelist parameters
!        Y. Seity : 14-Feb-2011 Init modd_frommpa and new args to aroini_surf
!        K. Yessad: Sep 2010 : organigramme simplification
!        A. Alias : Mar-2011 LASTRF to prevent any drift in insolation (A.Voldoire)
!        G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!        2011-06: M. Jerczynski - some cleaning to meet norms
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN    ,ONLY : NULOUT, NULNAM
USE YOMPARAR  ,ONLY : NSV,NSWB_MNH,NGPAR,&
                  &MALBDIR,MALBSCA,MVTS,MVEMIS,MLSM,XSW_BANDS
USE YOMCST    ,ONLY : RMD,RDAY,REA,REPSM,RPI 
USE YOMDIM    ,ONLY : NPROMA,NDGLG,NDGUXG,NDLON,NDLUXG,NDGSAG,NDGENG
USE YOMDYN,   ONLY : TSTEP
USE YOMARPHY  ,ONLY :  LMPA,LUSECHEM, LRDUST, LORILAM, LRDEPOS,&
                 &   LINITCHEM, LINITDUST, LINITORILAM, KSURFEXCTL, &
                 &   LMDUST
USE YOMGPPB   ,ONLY : GPARBUF
USE YOMRIP    ,ONLY : RSOVR, RSIDEC, RCODEC,NINDAT,RTIMST,RHGMT,NSSSSS,RDECLI,&
                &  REQTIM, RSIVSR, RCOVSR, RWSOVR, LASTRF
USE YOMGC     ,ONLY : YRGSGEOM_NB
USE YOMGEM    ,ONLY : NGPTOT, NGPTOT_CAP, NGPTOTG, RLOCEN, RSTRET,NLOENG,NGPTOTL
USE YOMCT0    ,ONLY : LELAM    ,LTWOTL,N_REGIONS ,N_REGIONS_NS ,N_REGIONS_EW, &
 & NPRINTLEV,NPROC
USE YOM_YGFL  ,ONLY : NGFL_EXT
USE YEMGEO    ,ONLY : LMAP
USE YOMPHY    ,ONLY : LRAYFM15
USE YOMNSV    ,ONLY : NSV_CHEMBEG, NSV_CHEMEND, NSV_DSTBEG, NSV_DSTEND, &
 &                    NSV_AERBEG, NSV_AEREND, NSV_CO2,NSV_DSTDEPBEG, &
 &                    NSV_DSTDEPEND
USE YOMMP     ,ONLY : MYPROC   ,NSTA     ,NONL     ,&
 & NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NPRCIDS ,NGPSET2PE, &
 & M_BARRINC_DIWRGRID, L_GATHERV_WRGP
USE YOMTAG    ,ONLY : MTAGDISTGP
USE YOMTRANS  ,ONLY : RDISTR_E
USE YOMMCC   ,ONLY  : LMCC03


!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)   :: KULOUT

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZCO2 ,ZTETA, ZTI
REAL(KIND=JPRB), DIMENSION (:,:),ALLOCATABLE :: ZGPAR   
REAL(KIND=JPRB), DIMENSION (:,:),ALLOCATABLE :: ZGPAR2   
REAL(KIND=JPRB), DIMENSION (:),  ALLOCATABLE :: ZMU0
INTEGER(KIND=JPIM) :: IIEXT,IJEXT,IENDC,JKGLO,JF,JLON
INTEGER(KIND=JPIM) :: IDAY, IMONTH, IYEAR, IMYPROC, IA0,IM0,IJ0,IS0, ISSADD
CHARACTER(LEN=128) :: CLSURFEX_FNAME
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sc2wrg.intfb.h"
#include "abor1.intfb.h"
#include "fctast.h"
#include "fcttim.h"
!#include "aroini_frommpa.h"
#include "aroini_mnhc.h"
#include "aroini_nsv.h"
#include "aroini_surf.h"
#include "posnam.intfb.h"
!#include "aroini_wet_dep.h"
NAMELIST/NAMPHMSE/CLSURFEX_FNAME
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPHMSE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CLSURFEX_FNAME='TEST'
CALL POSNAM(NULNAM,'NAMPHMSE')
READ(NULNAM,NAMPHMSE)
WRITE(NULOUT,*) 'CLSURFEX_FNAME = ',CLSURFEX_FNAME


IF (LRAYFM15) CALL ABOR1('SUPHMSE: FM15 NOT SUPPORTED WITH SURFEX!')

! Initialize MNH constants if not LMPA

IF (.NOT.LMPA) THEN
  CALL AROINI_CSTMNH(KULOUT,LTWOTL,.NOT.LMAP)
ENDIF


!     initialisation of chemistry, aerosols and dust scheme
! ANNEE

WRITE(KULOUT,*)'NINDAT =',NINDAT
IYEAR = NINDAT / 10000
! MOIS

IMONTH = (NINDAT - 10000*IYEAR ) / 100
! JOUR DU MOIS

IDAY = NINDAT - 10000*IYEAR - 100*IMONTH

 IMYPROC=MYPROC

 CALL AROINI_MNHC(LUSECHEM, LORILAM, LRDUST, LRDEPOS,  &
  &                LINITCHEM, LINITDUST, LINITORILAM,   &
  &                IDAY, IMONTH, IYEAR, KULOUT,IMYPROC)

!       Initialisation of aerosols dust wet deposition for Aladin

IF (LMDUST.AND.(NGFL_EXT/=0).AND.LRDEPOS) THEN
 CALL AROINI_WET_DEP 
ENDIF
!       initialisation nsv
 CALL AROINI_NSV(NSV_CHEMBEG, NSV_CHEMEND, NSV_AERBEG, NSV_AEREND,    &
   &             NSV_DSTBEG, NSV_DSTEND, NSV_DSTDEPBEG, NSV_DSTDEPEND,&
   &             NSV_CO2)
   WRITE(UNIT=KULOUT,FMT='('' NSV_CHEMBEG = '',I3, &
 & '' NSV_CHEMEND = '',I3,'' NSV_AERBEG = '',I3,'' NSV_AEREND = '',I3, &
 & ''NSV_DSTBEG = '',I3,''NSV_DSTEND = '',I3,                          &
 & ''NSV_DSTDEPBEG = '',I3,''NSV_DSTDEPEND = '',I3,''NSV_CO2 = '',I3)')&
 & NSV_CHEMBEG,NSV_CHEMEND,NSV_AERBEG,NSV_AEREND,NSV_DSTBEG,NSV_DSTEND,&
 & NSV_DSTDEPBEG,NSV_DSTDEPEND,NSV_CO2

!     Initialisation of variables from modd_frommpa.F90
CALL AROINI_FROMMPA

!     Initialisation of surface scheme
! for surface
NSV=NGFL_EXT

!initialisation de ZCO2 pour la surface (Il sera écrasé ensuite sous suecrad/surdi)
ZCO2=360.E-06_JPRB*44.0/RMD


IF (.NOT.ALLOCATED(XSW_BANDS)) ALLOCATE (XSW_BANDS(NSWB_MNH))

!  DO J=1,NSWB_MNH
!    XSW_BANDS(J)=((RLIMIT(J)+RLIMIT(J+1))/2.)*10E-6
!  ENDDO
!On initialise en dur pour l'instant xsw_bands, mais il serait mieux de le
!faire dans le setup du rayonnement (suswn)

SELECT CASE (NSWB_MNH)
  CASE (1)
    XSW_BANDS(1)=999.
  CASE (2)
    XSW_BANDS(1)=0.47_JPRB
    XSW_BANDS(2)=2.345_JPRB
    XSW_BANDS=XSW_BANDS*0.000001_JPRB
  CASE (4)
    XSW_BANDS(1)=0.47_JPRB
    XSW_BANDS(2)=0.94_JPRB
    XSW_BANDS(3)=1.785_JPRB
    XSW_BANDS(4)=3.19_JPRB
    XSW_BANDS=XSW_BANDS*0.000001_JPRB
  CASE (6)
    XSW_BANDS(1)=0.215_JPRB
    XSW_BANDS(2)=0.345_JPRB
    XSW_BANDS(3)=0.565_JPRB
    XSW_BANDS(4)=0.94_JPRB
    XSW_BANDS(5)=1.785_JPRB
    XSW_BANDS(6)=3.19_JPRB
    XSW_BANDS=XSW_BANDS*0.000001_JPRB
  CASE DEFAULT
    CALL ABOR1('SUPHMSE: NSWB_MNH /= 1,2,4,6 not coded')
ENDSELECT

! calculation of astronomical parameters needed by ini_surf
! as it is done in updtim.f90
ALLOCATE (ZMU0(NGPTOT))

RHGMT=REAL(MOD(NSSSSS,NINT(RDAY)),JPRB) 
IF (LTWOTL) THEN
  ISSADD=NINT(TSTEP*0.5_JPRB)
ELSE
  ISSADD=0._JPRB
ENDIF
IF (LASTRF) THEN
  IJ0=NDD(NINDAT)
  IM0=NMM(NINDAT)
  IA0=NCCAA(NINDAT)
  ! Keep a year close to year 2000 (reference year) 
  ! so that RET is correctly used
  IA0 = MOD(IA0,4)+2000
  IS0 = INT(RHGMT)
  ZTI=RTIME(IA0,IM0,IJ0,IS0,RDAY)+ISSADD
  ZTETA=RTETA(ZTI)
ELSE
  ZTI=RTIMST+ISSADD
  ZTETA =RTETA(ZTI)
ENDIF
RDECLI=RDS(ZTETA)
REQTIM=RET(ZTETA)
RSOVR =REQTIM+RHGMT
RWSOVR=RSOVR*2.0_JPRB*RPI/RDAY
RCODEC=COS(RDECLI)
RSIDEC=SIN(RDECLI)
RCOVSR=COS(RWSOVR)
RSIVSR=SIN(RWSOVR)
DO JKGLO=1,NGPTOT
  ZMU0(JKGLO)=MAX( RSIDEC*YRGSGEOM_NB%GEMU(JKGLO)&
  & -RCODEC*RCOVSR*SQRT(1.0_JPRB-YRGSGEOM_NB%GEMU(JKGLO)**2)*COS(YRGSGEOM_NB%GELAM(JKGLO))&
  & +RCODEC*RSIVSR*SQRT(1.0_JPRB-YRGSGEOM_NB%GEMU(JKGLO)**2)*SIN(YRGSGEOM_NB%GELAM(JKGLO))&
  & ,0.0_JPRB)
ENDDO

IF (LELAM) THEN
   IJEXT=NDGLG-NDGUXG
   IIEXT=NDLON-NDLUXG
ELSE
   IJEXT=0
   IIEXT=0
ENDIF

! allocation du buffer
IF (NGPAR /= 0) THEN
   ALLOCATE (ZGPAR(NGPTOT,NGPAR))
   ALLOCATE (ZGPAR2(NPROMA,NGPAR))
   ZGPAR=0.0_JPRB
   ZGPAR2=0.0_JPRB
ENDIF

IF (KSURFEXCTL > 0) THEN 

  IF(LELAM) THEN
      CALL AROINI_SURF (CLSURFEX_FNAME,KULOUT,NPRINTLEV,&
     & NGPTOT,NGPTOT_CAP,NPROMA,&
     & NGFL_EXT,NSWB_MNH,N_REGIONS_NS, N_REGIONS_EW,SIZE(N_REGIONS,1),&
     & N_REGIONS,NDGSAG, NDGENG,NPROC,M_BARRINC_DIWRGRID,MTAGDISTGP,&
     & NSTA,NONL,NPTRFRSTLAT,NFRSTLAT ,NLSTLAT,NPRCIDS ,NGPSET2PE,&
     & NLOENG,NGPTOTL,NDGLG,NDGUXG,NDLON,RDISTR_E,L_GATHERV_WRGP,&
     & IYEAR, IMONTH, IDAY, NSSSSS,&
     & IIEXT, IJEXT,IMYPROC,ZCO2,ZMU0,&
     & ZGPAR(:,MALBDIR:MALBDIR+NSWB_MNH-1),&
     & ZGPAR(:,MALBSCA:MALBSCA+NSWB_MNH-1),&
     & ZGPAR(:,MVEMIS),ZGPAR(:,MVTS),XSW_BANDS,LMCC03,ZGPAR(:,MLSM))  
    ELSE
    ! ARPEGE (gaussian Grid)
      CALL AROINI_SURF (CLSURFEX_FNAME,KULOUT,NPRINTLEV,&
     & NGPTOT,NGPTOT_CAP,NPROMA,&
     & NGFL_EXT,NSWB_MNH,N_REGIONS_NS, N_REGIONS_EW,SIZE(N_REGIONS,1),&
     & N_REGIONS,NDGSAG, NDGENG,NPROC,M_BARRINC_DIWRGRID,MTAGDISTGP,&
     & NSTA,NONL,NPTRFRSTLAT,NFRSTLAT ,NLSTLAT,NPRCIDS ,NGPSET2PE,&
     & NLOENG,NGPTOTL,NDGLG,NDGUXG,NDLON,RDISTR_E,L_GATHERV_WRGP,&
     & IYEAR, IMONTH, IDAY, NSSSSS,&
     & IIEXT, IJEXT,IMYPROC,ZCO2,ZMU0,&
     & ZGPAR(:,MALBDIR:MALBDIR+NSWB_MNH-1),&
     & ZGPAR(:,MALBSCA:MALBSCA+NSWB_MNH-1),&
     & ZGPAR(:,MVEMIS),ZGPAR(:,MVTS),XSW_BANDS,LMCC03,ZGPAR(:,MLSM),&
     & KGPGLO=NGPTOTG,PLOCEN=RLOCEN,PSTRET=RSTRET)  
    ENDIF

ENDIF

DO JKGLO=1,NGPTOT,NPROMA
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  DO JF=1,NGPAR
    DO JLON=1,IENDC
      ZGPAR2(JLON,JF)=ZGPAR(JKGLO+JLON-1,JF)
    ENDDO
  ENDDO
 
  CALL SC2WRG (GPARBUF,JKGLO,1,IENDC,ZGPAR2,1,NGPAR )
ENDDO
DEALLOCATE(ZGPAR)
DEALLOCATE(ZGPAR2)
DEALLOCATE(ZMU0)

! -----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPHMSE',1,ZHOOK_HANDLE)
END SUBROUTINE SUPHMSE
