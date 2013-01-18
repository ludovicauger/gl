!OPTIONS XOPT(NOEVAL)
SUBROUTINE SURDI15

!**** *SURDI15*   - INITIALIZE COMMON YOMRDI15 CONTROLLING RADINT
!****               FROZEN VERSION (CYCLE 15) OF SURDI

!     PURPOSE.
!     --------
!           INITIALIZE YOMRDI15, THE COMMON THAT CONTROLS THE
!           RADIATION INTERFACE

!**   INTERFACE.
!     ----------
!        CALL *SURDI15* FROM *SUECRAD*
!              -------        -------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOMRDI15

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "IN CORE MODEL"

!     AUTHOR.
!     -------
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 88-12-15 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Alias       05-12-2005 greenhouse gases variables (M.Deque)
!        A.Alias       13-06-2006 RI0 value can be changed via namscen.h
!        A.Alias       29-11-2007 RI0 modified through SUCST and 
!                                 introduction of YOMSCEN
!        A.Voldoire    08-2009    YOMSCEN, NAMSCEN replaced by YOERDI, NAERAD
!        A.Alias       03-2011    RSUNDUR added
!        H.Hersbach    01-04-2011 declare new variables required by naerad.h
!        2011-06: M. Jerczynski - some cleaning to meet norms
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULNAM

USE YOERDI   , ONLY : RCCO2, RCCH4, RCN2O, RCCFC11, RCCFC12, RSUNDUR
USE YOERAD   , ONLY : NAER    , NOZOCL   , NRADFR   ,NRADPFR  ,&
 & NRADPLA  ,NOVLP   ,NRPROMA ,NSW      ,&
 & NCSRADF  ,NMODE   ,NLNGR1H ,NUV       ,LERAD1H   ,&
 & LEPO3RA  ,LONEWSW ,LCCNL   ,LCCNO     ,LECSRAD  ,&
 & LHVOLCA  ,LNEWAER ,LRRTM   ,LSRTM     ,LDIFFC    ,LEMODAL  ,&
 & NRADINT  ,NRADRES ,NGHGRAD ,CRTABLEDIR,CRTABLEFIL,NICEOPT  ,&
 & NLIQOPT  ,NRADIP  ,NRADLP  ,NINHOM    ,NLAYINH   ,LRAYL    ,&
 & RCCNLND  ,RCCNSEA ,RLWINHF ,RSWINHF   ,RRe2De    ,RMINICE  ,&
 & RPERTOZ  ,NPERTOZ ,NMCICA  ,LNOTROAER ,LETRACGMS ,LPERPET  ,&
 & NPERTAER ,LECO2VAR,LHGHG   ,NHINCSOL  ,NSCEN     ,LEDBUG   ,&
 & LESO4HIS ,LAERCLIM                                         ,&
 & LVOLCSPEC,LVOLCDAMP,RVOLCSPEC,NVOLCVERT,NDECOLAT ,NMINICE  ,&
 & LDIAGFORCING
USE YOEAERC   ,ONLY : LVOLCDATA,CVOLCDATA,CLISTSO4
USE YOECMIP5 , ONLY : NRCP, LGHGCMIP5, GHGDATADIR, CO3DATADIR, LEO3VAR
USE YOE_UVRAD, ONLY : LUVPROC, LUVTDEP, LUVDBG, NRADUV, NUVTIM, RUVLAM, RMUZUV

USE YOMRDI15 , ONLY : RSDTSN15 ,RRAE15   ,RMU0015  ,RALBICE15,&
 & RALBSEA15,RALBSNM15,RALBSNO15,RCARDI15 ,REMISS15 ,&
 & RSNOWAL15,RVLBDC15 ,RCH415   ,RN2O15   ,RCFC1115 ,&
 & RCFC1215 ,REPALB15 ,REPCLC15 ,REPH2O15  
USE YOMRDU15 , ONLY : REPSEC15

IMPLICIT NONE

REAL(KIND=JPRB) :: ZAIRMWG, ZC11MWG, ZC12MWG, ZCH4MWG, ZCO2MWG, ZN2OMWG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "naerad.h"
#include "posnam.intfb.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

IF (LHOOK) CALL DR_HOOK('SURDI15',0,ZHOOK_HANDLE)
RSDTSN15  = 5.0_JPRB

RRAE15 = 0.1277E-02_JPRB
RMU0015 = RRAE15/SQRT(RRAE15*(RRAE15+2.0_JPRB))

!* Threshold for computing sunshine duration (W/m2)
RSUNDUR=120._JPRB

RALBICE15 = 0.55_JPRB
RALBSEA15 = 0.07_JPRB
RALBSNO15 = 0.80_JPRB
RALBSNM15 = 0.40_JPRB
RSNOWAL15 = 0.01_JPRB
!*  Concentration of the various trace gases (IPCC/SACC values for 1990)
!        CO2         CH4        N2O        CFC11       CFC12
!      353ppmv     1.72ppmv   310ppbv     280pptv     484pptv

RCCO2  = 353.E-06_JPRB
RCCH4    = 1.72E-06_JPRB
RCN2O    = 310.E-09_JPRB
RCCFC11  = 280.E-12_JPRB
RCCFC12  = 484.E-12_JPRB

ZAIRMWG = 28.970_JPRB
ZCO2MWG = 44.011_JPRB
ZCH4MWG = 16.043_JPRB
ZN2OMWG = 44.013_JPRB
ZC11MWG = 137.3686_JPRB
ZC12MWG = 120.9140_JPRB

CALL POSNAM(NULNAM,'NAERAD')
READ       (NULNAM, NAERAD)

WRITE(NULOUT,'( &
 & '' CO2   = '',E14.7,'' CH4   = '',E14.7 &
 & ,'' N2O   = '',E14.7,'' CFC11 = '',E14.7 &
 & ,'' CFC12 = '',E14.7 &
 & )') RCCO2,RCCH4,RCN2O,RCCFC11,RCCFC12  

RCARDI15  = RCCO2*ZCO2MWG/ZAIRMWG
RCH415    = RCCH4*ZCH4MWG/ZAIRMWG
RN2O15    = RCN2O*ZN2OMWG/ZAIRMWG
RCFC1115  = RCCFC11*ZC11MWG/ZAIRMWG
RCFC1215  = RCCFC12*ZC12MWG/ZAIRMWG
REMISS15  = 0.996_JPRB
!ZSUPSAT = 0.01_JPRB
RVLBDC15  = 0.5_JPRB

REPSEC15=1.E-12_JPRB
REPCLC15=1.E-12_JPRB
REPH2O15=1.E-12_JPRB
REPALB15=1.E-12_JPRB

!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURDI15',1,ZHOOK_HANDLE)
END SUBROUTINE SURDI15
