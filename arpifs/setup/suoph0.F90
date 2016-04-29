SUBROUTINE SUOPH0

!**** *SUOPH0* - Routine to prepare input/output handling

!     Purpose.   To set up common block YOMOPH which contains file-
!     --------   handling parameters.

!**   Interface.
!     ----------
!        *CALL* *SUOPH*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals :
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-03-01

!     Modifications.
!     --------------
!      M. Janousek: 01-11-26 : NCADFORM - format of FA file frame
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R.Buizza      23-May-2005 Added CFNVAREPS (input file with VAREPS accum fields)
!      G. Desroziers and K. Yessad (sept 2005):
!       - split option LTRAJHR into LTRAJHR_ALTI and LTRAJHR_SURF.
!       - adapt option LTRAJHR to METEO-FRANCE configurations.
!      JD Gril : 03-feb-2006 : default NCADFORM=1
!      R. El Khatib : 23-Oct-2008 : CFPATH now a directory ending with a '/'
!        and used also for CFNHWF + merge with sueoph + cleanings + CEFNLSH in namelist
!      E.Holm        13-Nov-2008 Added CFNBGHRSH/GG, background 
!                                at outer loop resolution.
!      K. Yessad (Jan 2010): remove useless variables.
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!      P.Marguinaud : 26-Apr-2012 : Handle new parameter NTIMEFMT
!      P. Bechtold 14/05/2012 replace 86400 by INT(RDAY)
!      R. El Khatib 27-Sep-2013 Boyd window in frame
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      M.Hamrud  (Jan 2015) ! Remove FDB stuff from here
!      R. El Khatib : 03-Dec-2014 skeleton of the configuration 903
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : CNMEXP, NCONF, LECMWF
USE YOMOPH0  , ONLY : CFNSH, CFNGG, CFNISH, CFNIGG, CFNPL, CFNVAREPS, CNMCA, &
 & CFNRF, CFNAN, CFNGR, CFNINSH, CFNINGG, CFNHWF, CFNGSH, CFNGGG, CFNDDH, &
 & CFPATH, CFNBS, CFNBGV, CFNCGL, CFNFGI, CFNANI, CFNFGIG, CFNANIG, LINC, NTIMEFMT, &
 & NFDBREF, NLPATH, CFANS, LTIMEP0, NCADFORM, CEFLS, CEFNLSH, LBCINC, &
 & CFNTRAJHRGRID, CFNTRAJHRSPEC, CFNTRAJHRSURF, CFNTRAJHR, &
 & CFNTRAJBGGRID, CFNTRAJBGSPEC, CFNTRAJBG, CFNBGHRSH, CFNBGHRGG, &
 & CFNRFBDP, CFNGSHBDP 
USE YOMLUN   , ONLY : NULNAM, NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ILEN

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namoph.nam.h"

#include "posnam.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUOPH0',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       0.    READ NAMELIST
!              -------------

!        0.1 Set implicit default values

CFPATH='./ '
LINC=.FALSE.
LBCINC=.FALSE.
LTIMEP0 = (NCONF == 1.OR.NCONF == 302.OR.NCONF == 903)
NCADFORM=1
CEFNLSH='ELSCF'//CNMEXP(1:4)//'ALBC'

CALL POSNAM(NULNAM,'NAMOPH')
READ(NULNAM,NAMOPH)

NLPATH=INDEX(CFPATH,' ')-1
IF (NLPATH >=1) THEN
  CFNHWF=CFPATH(1:NLPATH)//'hiwif'
ELSE
  CFNHWF='hiwif'
ENDIF


WRITE(NULOUT,'('' LINC = '',L2,'' CFNHWF = '',A12,'' LTIMEP0 = '',L2,&
 & '' LBCINC = '',L2)') LINC, CFNHWF, LTIMEP0, LBCINC
WRITE(NULOUT,'('' NCADFORM = '',I2)') NCADFORM
ILEN=INDEX(CEFNLSH,' ')-1
WRITE(NULOUT,'('' CEFNLSH = '',A)') CEFNLSH(1:ILEN)

!     ------------------------------------------------------------------

!*       1.    SET FILE NAME FORMATS
!              ---------------------

!*       1.1  WORK FILES AND DIAGNOSTIC OUTPUT

IF (NLPATH >=1) THEN
  CFNSH=CFPATH(1:NLPATH)//'ICMSH'//CNMEXP(1:4)//'0000'//'   '
ELSE
  CFNSH ='ICMSH'//CNMEXP(1:4)//'0000'//'   '
ENDIF
CFNGG  ='ICMGG'//CNMEXP(1:4)//'0000'//'   '
CFNRF  ='ICMRF'//CNMEXP(1:4)//'0000'//'   '
CFNRFBDP = 'ICMRF'//CNMEXP(1:4)//'0000'//'   '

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
CFNBGV='MB'//CNMEXP(1:4)//'000'
CFNCGL='ME'//CNMEXP(1:4)//'000'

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

!*       1.5 BACKGROUND FILE NAME

IF (LECMWF) THEN
  CFNTRAJBGGRID='TRAJBG00/bckggrid'
  CFNTRAJBGSPEC='TRAJBG00/bckgspec'
ELSE
  CFNTRAJBGGRID='TRAJBG00_bckggrid'
  CFNTRAJBGSPEC='TRAJBG00_bckgspec'
ENDIF

! ky: I am not yet sure of the name of this file, to be validated
!     and maybe fixed later according to the validations we expect to
!     do with a 4DVAR-LTRAJHR OLIVE script.
CFNTRAJBG=CFNRF

!*       1.6 BACKGROUND AT OUTER LOOP RESOLUTION
!            The high resolution background is needed at all times
!            where the increments are added.

CFNBGHRSH='ICMSH'//CNMEXP(1:4)//'BGHR'//'   '
CFNBGHRGG='ICMGG'//CNMEXP(1:4)//'BGHR'//'   '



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

CFNGSHBDP='ICMSH'//CNMEXP(1:4)//'IBDP'//'   '

! Initial condition file with accum fields for VAREPS
CFNVAREPS ='ICVEP'//CNMEXP(1:4)//'INIT'//'   '

CFNFGI ='ICMSH'//CNMEXP(1:4)//'FGIN'//'   '
CFNANI ='ICMSH'//CNMEXP(1:4)//'ANIN'//'   '
CFNFGIG='ICMGG'//CNMEXP(1:4)//'FGIN'//'   '
CFNANIG='ICMGG'//CNMEXP(1:4)//'ANIN'//'   '

! Lateral Boundary coupling data units

CEFLS='ELSCF'//CNMEXP(1:4)//'COMP'//'    '

! -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUOPH0',1,ZHOOK_HANDLE)
END SUBROUTINE SUOPH0
