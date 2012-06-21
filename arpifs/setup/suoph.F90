SUBROUTINE SUOPH

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NSMAX
USE YOMCT0   , ONLY : CNMEXP   ,CFCLASS  ,CTYPE    ,NCONF    ,&
 & NSTOP    ,LFDBOP   ,LARPEGEF   
USE YOMCT0B  , ONLY : LECMWF
USE YOMCST   , ONLY : RDAY
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMOP    , ONLY : CFNSH    ,CFNTLSH  ,CFNGG    ,CFNISH   ,&
 & CFNIGG   ,CFNPL    ,CNMCA    ,CFNRF    ,CFNAN    ,&
 & CFNGR    ,CFNINSH  ,CFNINGG  ,CFNFUN   ,CFNSNC   ,CFNIT0   ,&
 & CFNPT0   ,CFNHWF   ,CFNOPA   ,CFNDEP   ,CFNGSH   ,&
 & CFNGGG   ,CFNDDH   ,CFPATH   ,CFNBS    ,CFNBGV   ,&
 & CFNCGL   ,CFNFGI   ,CFNANI   ,CFNFGIG  ,CFNANIG  ,&
 & CFNSKFY  ,CFNSKFZ  ,CFNTC    ,LINC     ,&
 & NFDBREF  ,NLPATH   ,MAXFIELD ,CFANS    ,LTIMEP0  ,NCADFORM  ,&
 & CFNTRAJHRGRID,CFNTRAJHRSPEC,CFNTRAJHRSURF,CFNTRAJHR
USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,&
 & VBH      ,NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00  
USE YOMLEG   , ONLY : RMU
USE YOMLUN   , ONLY : NULNAM   ,NULERR   ,NULOUT
USE YOMGRB   , ONLY : NTOTENS  ,NSTREAM
USE YOMDYN   , ONLY : TSTEP
USE YOMDPHY  , ONLY : NGP
USE YOMVAR   , ONLY : LFDBERR
USE FDBSUBS

#ifdef DOC

!**** *SUOPH* - Routine to prepare input/output handling

!     Purpose.   To set uo common block YOMOP which contains file-
!     --------   handling parameters.

!**   Interface.
!     ----------
!        *CALL* *SUOPH*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments : COMMONS YOMOP and YOMOPC
!        --------------------

!     Method.
!     -------

!     Externals :   FAGIOT, SUFRAME
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-03-01
!        F.Rabier and J.N Thepaut : 91-01-15
!        Y.Bouteloup : 92-04-15 Poles in standard frame except
!          for NCONF equal 951 and 952 (CPREP2 and CPREP3)
!        R. El Khatib : 92-06-12 History Witness File
!        R. El Khatib : 92-09-16 parameterization of trajectory file
!                       name in output
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        D. Giard     : 93-08-24 File for bias : filtered guess - guess
!        Modified by M.Hanmrud    : 93-07-05 Use of ARPEGE file optional
!        Modified by R. EL Khatib : 94-04-29 Subroutine SUFRAME
!        Modified by M.Hamrud     : 94-09-19 New FDB software
!        Modified by M.Fisher     : 95-02-08 added CFNBGV and CFNCGL
!        Modified by J.N Thepaut  : 96-02-14 added CFNFGI and CFNANI
!        E. Andersson : 96-04-25 added CFNFGIG and CFNANIG
!        Modified by M. Janiskova : 96-11-13 added CFNTC for transmission
!                                            coef. for simpl.rad.scheme
!        Modified by M.Fisher     : 97-01-28 added CFNSKFY and CFNSKFZ
!        R. El Khatib : 98-01-30  : "exact" majoration for MAXFIELD
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of LLPOLE, LLPOLE1 and these variables in CALL SUFRAME.
!        R. El Khatib : 00-06-05 : LTIMEP0
!        M. Janousek: 01-11-26 : NCADFORM - format of FA file frame
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        G. Desroziers and K. Yessad (sept 2005):
!         - split option LTRAJHR into LTRAJHR_ALTI and LTRAJHR_SURF.
!         - adapt option LTRAJHR to METEO-FRANCE configurations.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER :: CLDATE*8,CLTIME*2,CLFDB*4
INTEGER(KIND=JPIM) :: ILMO(12)

INTEGER(KIND=JPIM) :: ID1, IDAYINC, IDD, IDMOPL, IINDAT, &
 & IM1, IMM, INBCSP, INBPDG, INGRIB, IPUILA, &
 & ISECRUN, ISSSSS, ISTAT, ISTRON, IYYYY, IYYYY1  

LOGICAL :: LLGARD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namoph.h"

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "suarpio.intfb.h"
#include "suframe.intfb.h"
#include "updcal.intfb.h"

#include "fcttim.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUOPH',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    SET FILE NAME FORMATS
!              ---------------------

IF(LARPEGEF) THEN
  MAXFIELD=MAX(NGP,1)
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
!*            MB: MODEL LEVEL, RANDOM BACKGROUND VECTOR
!*            ME: MODEL LEVEL, (SCALED) EIGENVECTOR OF THE HESSIAN
CFNPL ='PX'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNAN ='MX'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNGR ='MG'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNINSH ='MISH'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNINGG ='MIGG'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNDEP='MD'//CNMEXP(1:4)//'000'//'+'//'0000'
CFNBGV='MB'//CNMEXP(1:4)//'000'
CFNCGL='ME'//CNMEXP(1:4)//'000'
CFNSKFY='MY'//CNMEXP(1:4)//'000'
CFNSKFZ='MZ'//CNMEXP(1:4)//'000'

!*       1.3 TRANSMISSION COEFFICIENTS FILE NAME

CFNTC='ICMRC'//CNMEXP(1:4)//'0000'//'   '

!*       1.4 HIGH RESOLUTION TRAJECTORY FILE NAME

IF (LECMWF) THEN
  CFNTRAJHRGRID='TRAJHR00/trajgrid'
  CFNTRAJHRSPEC='TRAJHR00/trajspec'
  CFNTRAJHRSURF='TRAJHR00/trajsurf000'
ELSE
  CFNTRAJHRGRID='TRAJHR00_trajgrid'
  CFNTRAJHRSPEC='TRAJHR00_trajspec'
  CFNTRAJHRSURF='TRAJHR00_trajsurf000'
ENDIF
CFNTRAJHR='TRAJ'//CNMEXP(1:4)//'0000    '

!     ------------------------------------------------------------------

!*       2.    PREPARE INITIAL DATA UNITS.
!              ----------------------------
CFNISH='ICMSH'//CNMEXP(1:4)//'INIT'//'   '
CFNIGG='ICMGG'//CNMEXP(1:4)//'INIT'//'   '
CFNGSH='ICMSH'//CNMEXP(1:4)//'IMIN'//'   '
CFNGGG='ICMGG'//CNMEXP(1:4)//'IMIN'//'   '
CFNDDH='DHFTT'//CNMEXP(1:4)//'IMIN'//'   '
CFNBS ='ICMSH'//CNMEXP(1:4)//'BIAS'//'   '
CFANS ='ICMSH'//CNMEXP(1:4)//'SURF'//'   '

CFNFGI ='ICMSH'//CNMEXP(1:4)//'FGIN'//'   '
CFNANI ='ICMSH'//CNMEXP(1:4)//'ANIN'//'   '
CFNFGIG='ICMGG'//CNMEXP(1:4)//'FGIN'//'   '
CFNANIG='ICMGG'//CNMEXP(1:4)//'ANIN'//'   '

!     ------------------------------------------------------------------

!*       3.    INITIALISE STANDARD FRAME OF *FA*
!              ---------------------------------
IF(LARPEGEF) THEN
!*       3.1  MODIFICATION OF IMPLICITS OPTIONS
  IF (NSMAX <= 11) THEN
    INGRIB=2
    INBPDG=24
    INBCSP=24
    ISTRON=NSMAX-1
    IPUILA=0
    IDMOPL=10
    CALL FAGIOT(INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
  ENDIF

!*       3.2  DEFINE STANDARD FRAME

  CNMCA = 'CADRE.STANDARD  '
  LLGARD = .TRUE.
  CALL SUFRAME(CNMCA,RMUCEN,RLOCEN,RSTRET,NSTTYP,NSMAX,&
   & NDGLG,NDLON,NLOENG(1),NMENG(1),RMU(1),LLGARD,NFLEVG,&
   & VP00,VALH,VBH)  

ENDIF

!     ------------------------------------------------------------------

!*       4.    INITIALISE INCREMENTAL SWITCH AND WITNESS FILE NAME
!              ---------------------------------------------------

!        4.1 Set implicit default values

LINC=.FALSE.
CFNHWF='hiwif'
LTIMEP0 = (NCONF == 1)
NCADFORM=0

!        4.2 Modify default values according to LECMWF

IF (LECMWF) THEN
ELSE
ENDIF

CALL POSNAM(NULNAM,'NAMOPH')
READ(NULNAM,NAMOPH)

WRITE(NULOUT,'('' LINC = '',L2,'' CFNHWF = '',A12,'' LTIMEP0 = '',L2)') &
 & LINC, CFNHWF, LTIMEP0  
WRITE(NULOUT,'('' NCADFORM = '',I2)') NCADFORM

! -------------------------------------------------------------------

!*       5.    PREPARE FOR USE OF FIELDS DATA BASE.
!              ------------------------------------

IF (LFDBOP .OR. LFDBERR) THEN

!*       5.1   SET UP FDB
  IF (IABS(NCONF)/100 == 8) THEN
    ISECRUN = NSTOP * TSTEP
    ISSSSS  = ISECRUN+NSSSSS
    IDAYINC = ISSSSS/86400
    IDD     = NDD(NINDAT)
    IMM     = NMM(NINDAT)
    IYYYY   = NCCAA(NINDAT)
    CALL UPDCAL(IDD,IMM,IYYYY,IDAYINC,ID1,IM1,IYYYY1,ILMO,-1)
    IINDAT  = ID1+100*IM1+10000*IYYYY1
    ISSSSS  = MOD(ISSSSS,86400)
  ELSE
    IINDAT  = NINDAT
    ISSSSS  = NSSSSS
  ENDIF

  ISTAT = IINITFDBSUBS()
  IF(NTOTENS == 0) THEN
    CLFDB='fdb '
  ELSE
    CLFDB='eps '
  ENDIF
  IF(NSTREAM == 1090.OR.NSTREAM == 1220) THEN
    CLFDB='seas'
  ENDIF
  IF(NSTREAM == 1200) THEN
    CLFDB='seas'
  ENDIF
  IF(NSTREAM == 1201) THEN
    CLFDB='seas'
  ENDIF
  ISTAT = IOPENFDBSUBS(CLFDB,NFDBREF,'w')

  IF(ISTAT /= 0) THEN
    WRITE(NULERR,'(A,I4)') 'ERROR OPENING FDB,ISTAT = ',ISTAT
    CALL ABOR1('SUOPH-ERROR OPENING FDB')
  ENDIF

  WRITE(CLDATE,'(I8.8)') IINDAT
  WRITE(CLTIME,'(I2.2)') NCTH(ISSSSS)
  ISTAT = ISETVALFDBSUBS(NFDBREF,'class',  CFCLASS(1:2))
  IF(NSTREAM == 1026) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','scda')
  ELSEIF(NSTREAM == 1027) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','scwv')
  ELSEIF(NSTREAM == 1028) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','dcda')
  ELSEIF(NSTREAM == 1029) THEN
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','dcwv')
  ELSE
    ISTAT = ISETVALFDBSUBS(NFDBREF,'stream', 'oper')
  ENDIF
  ISTAT = ISETVALFDBSUBS(NFDBREF,'domain', 'g')
  ISTAT = ISETVALFDBSUBS(NFDBREF,'expver', CNMEXP(1:4))
  ISTAT = ISETVALFDBSUBS(NFDBREF,'date',   CLDATE)
  ISTAT = ISETVALFDBSUBS(NFDBREF,'time',   CLTIME)
  ISTAT = ISETVALFDBSUBS(NFDBREF,'type',   CTYPE(1:2))

ENDIF

! -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUOPH',1,ZHOOK_HANDLE)
END SUBROUTINE SUOPH
