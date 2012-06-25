SUBROUTINE SUEOPH

!**** *SUEOPH* - Routine to prepare input/output handling

!     Purpose.   To set uo common block YOMOP which contains file-
!     --------   handling parameters.

!**   Interface.
!     ----------
!        *CALL* *SUEOPH*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments : COMMONS YOMOP and YOMOPC
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Radmila Bubnova GMAP/COMPAS stage *MICECO*

!     Modifications.
!     --------------
!        Original : 92-07-04
!        V. Ducrocq (92-07-06) lateral boundary coupling files names
!        R. El Khatib : 92-09-16 parameterization of trajectory file
!                       name in output
!        Modified by P. Le Moigne : 94-04-29 Subroutine SUEFRAME
!        J.Boutahar : 95-12-14 Introduction the NEDOM key
!ms      M.Siroka : 97-05-?? Incremental DFI for LELAM => new NBIAS name
!        R. El Khatib : 98-01-30  : "exact" majoration for MAXFIELD
!        R. El Khatib : 99-12-06 : short formula for unpacked subtruncation
!        R. El Khatib : 00-06-05 : LTIMEP0
!        M. Szczech   : 01-03-14 : Phasing ->AL15 ( + no more lmessp)
!        R. El Khatib : 01-08-07 Pruning options
!        M. Janousek  : 01-04-16 : NCADFORM, read NAMOPH before call SUEFRAME
!        M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!        JD. Gril     : 10-02-2005 add LMRT (mercator rotated/tilted flag)
!        JD. Gril     : 03-feb-2006 : default NCADFORM=1
!        A.Bogatchev  : 06-10-18 : replace NGP with NSURFL
!        B.Chapnik    : 09-sep-2008 : introduces 'FGIN', 'ANIN' and SURF case for traj in 4D-var
!     ------------------------------------------------------------------
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIM   , ONLY : JPMXLE
USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NMSMAX   ,&
 & NSMAX    ,NS3D     ,NS2D     ,NDGUNG   ,NDGUXG   ,&
 & NDLUNG   ,NDLUXG   
USE YEMDIM   , ONLY : NBZONG   ,NBZONL   ,NEDOM
USE YOMCT0   , ONLY : CNMEXP   ,LARPEGEF ,NCONF 
USE YOMCST   , ONLY : RDAY
USE YOMOP    , ONLY : CFNSH    ,CFNTLSH  ,CFNGG    ,CFNISH   ,&
 & CFNIGG   ,CFNPL    ,CNMCA    ,CFNRF    ,CFNAN    ,&
 & CFNGR    ,CFNFUN   ,CFNSNC   ,CFNIT0   ,CFNPT0   ,&
 & CFNHWF   ,CFNOPA   ,CFNDEP   ,CFNGSH   ,CFNGGG   ,&
 & CFNDDH   ,CFPATH   ,CFNBS    ,LINC     ,NLPATH   ,&
 & CFNANI   ,CFNFGI   ,CFANS  ,&
 & MAXFIELD ,LTIMEP0  ,NCADFORM  
USE YEMOP    , ONLY : CEFLS    ,CEFNLSH
USE YOMGEM   , ONLY : VALH     ,VBH      ,VP00
USE YEMGEO   , ONLY : ERPK     ,&
 & ELONC    ,ELATC    ,ELON1    ,ELAT1    ,ELON2    ,&
 & ELAT2    ,ELON0    ,ELAT0    ,EDELX    ,EDELY    ,&
 & ELX      ,ELY      ,EXWN     ,EYWN     ,LMAP     ,LMRT
USE YOMLUN   , ONLY : NULNAM   ,NULOUT
USE SURFACE_FIELDS_MIX   , ONLY : NSURFL
USE YOMCFU   , ONLY : NFDCFU
USE YOMXFU   , ONLY : NFDXFU
USE YOMFPC   , ONLY : NFP3DF   ,NFP2DF  ,NFPPHY   ,NFPCFU   ,NFPXFU
USE YOM_YGFL , ONLY : YGFL

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ISTRON

LOGICAL :: LLGARD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"
#include "suarpio.intfb.h"
#include "sueframe.intfb.h"

#include "namoph.h"

#include "fcttim.h"

!     ------------------------------------------------------------------

!*       1.    SET FILE NAME FORMATS
!              ---------------------

IF (LHOOK) CALL DR_HOOK('SUEOPH',0,ZHOOK_HANDLE)
IF(LARPEGEF) THEN
  MAXFIELD=MAX(NS3D+(YGFL%NUMFLDS-YGFL%NUMSPFLDS),NFP3DF)*JPMXLE&
   & +MAX(NS2D,NFP2DF)  +MAX(NSURFL,NFPPHY)&
   & +MAX(NFDCFU,NFPCFU)+MAX(NFDXFU,NFPXFU)  
  CALL SUARPIO(1)
ENDIF

!*       1.1  WORK FILES AND DIAGNOSTIC OUTPUT
NLPATH=INDEX(CFPATH,' ')-1
CFNSH  =CFPATH(1:NLPATH)//CNMEXP(1:4)//'0000'//'   '
CFNTLSH='ICMTL'//CNMEXP(1:4)//'0000'//'   '
CFNGG  ='ICMGG'//CNMEXP(1:4)//'0000'//'   '
CFNRF  ='ICMRF'//CNMEXP(1:4)//'0000'//'   '
CFNFUN ='ICMCF'//CNMEXP(1:4)//'0000'//'   '
CFNSNC ='ICMSC'//CNMEXP(1:4)//'0000'//'   '
CFNIT0 ='ICMD0'//CNMEXP(1:4)//'0000'//'   '
CFNPT0 ='ICMS0'//CNMEXP(1:4)//'0000'//'   '
CFNOPA ='ECMWF'//CNMEXP(1:4)//'0000'//'   '

!*       1.2  DIAGNOSTIC OUTPUT FILE NAMES
!*            PX: PRESSURE LEVEL, CONTROL VARIABLE
!*            MX: MODEL LEVEL, CONTROL VARIABLE
!*            MG: MODEL LEVEL, GRADIENT
!*            MD: MODEL LEVEL, DEPARTURES (for 151)
CFNPL ='PX'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNAN ='MX'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNGR ='MG'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNDEP='MD'//CNMEXP(1:4)//'000'//'+'//'0000'

!     ------------------------------------------------------------------

!*       2.    PREPARE INITIAL AND LBC DATA UNITS.
!              ----------------------------
!          2.1 INITIAL DATA units

CFNISH='ICMSH'//CNMEXP(1:4)//'INIT'//'   '
CFNIGG='ICMGG'//CNMEXP(1:4)//'INIT'//'   '
CFNGSH='ICMSH'//CNMEXP(1:4)//'IMIN'//'   '
CFNGGG='ICMGG'//CNMEXP(1:4)//'IMIN'//'   '
CFNDDH='DHFTT'//CNMEXP(1:4)//'IMIN'//'   '
!ms
CFNBS ='ICMSH'//CNMEXP(1:4)//'BIAS'//'   '
!ms
CFNFGI ='ICMSH'//CNMEXP(1:4)//'FGIN'//'   ' !low res guess
CFNANI ='ICMSH'//CNMEXP(1:4)//'ANIN'//'   ' !low res analysis
CFANS = 'ICMSH'//CNMEXP(1:4)//'SURF'//'   ' !output of 'traj'

!       2.2  Lateral Boundary coupling data units

CEFLS='ELSCF'//CNMEXP(1:4)//'COMP'//'    '
CEFNLSH='ELSCF'//CNMEXP(1:4)//'ALBC'//'    '

!     ------------------------------------------------------------------

!*       3.    INITIALISE INCREMENTAL SWITCH
!              -----------------------------
LINC=.FALSE.
CFNHWF='hiwif'
LTIMEP0 = (NCONF == 1)
NCADFORM = 1

CALL POSNAM(NULNAM,'NAMOPH')
READ(NULNAM,NAMOPH)

WRITE(NULOUT,'('' LINC = '',L2,'' CFNHWF = '',A12,'' LTIMEP0 = '',L2)') &
 & LINC, CFNHWF, LTIMEP0  
WRITE(NULOUT,'('' NCADFORM = '',I2)') NCADFORM

!     ------------------------------------------------------------------

!*       4.    INITIALISE STANDARD FRAME OF *FA*
!              ---------------------------------

CNMCA = 'CADRE.STANDARD.E'
LLGARD = .TRUE.
ISTRON=MAX(0,MIN(11,NMSMAX,NSMAX)-1)

CALL SUEFRAME(CNMCA,LMAP,NMSMAX,NSMAX,NDGLG,NDLON,&
 & LLGARD,LMRT,ELON0,ELAT0,ELONC,ELATC,EDELX,EDELY,&
 & ELON1,ELAT1,ELON2,ELAT2,ERPK,&
 & ELX,ELY,EXWN,EYWN,&
 & NDLUNG,NDLUXG,NDGUNG,NDGUXG,NBZONL,NBZONG,&
 & NFLEVG,VP00,VALH,VBH,NEDOM,ISTRON)  

IF (LHOOK) CALL DR_HOOK('SUEOPH',1,ZHOOK_HANDLE)
END SUBROUTINE SUEOPH
