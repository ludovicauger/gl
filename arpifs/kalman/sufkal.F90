SUBROUTINE SUFKAL

!**** *SUFKAL*  - Initialize parameters for the Kalman filter

!     Purpose.
!     --------
!        Initialization.

!**   Interface.
!     ----------
!        *CALL* *SUFKAL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Input  : namelist NAMKAL
!        Output : common YOMKAL

!     Method.
!     -------
!        1.Setup defaults values
!        2.read namelist NAMKAL
!        3.check parameters  with CHEKAL

!     Externals.
!     ----------
!        CHEKAL

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Meteo-France/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *METEO-FRANCE* 7 sept 1992

!     Modifications.
!     --------------
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX
USE YOMCT0   , ONLY : NSTOP
USE YOMCT0B  , ONLY : LECMWF
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMKAL   , ONLY : NSTOPKF  ,NEVOCOV  ,NSUCOV   ,NANALY   ,&
            &NCORREL  ,NCORDIA  ,NUMKF    ,ERRDYN   ,ERRMOD   ,&
            &ERRLARG  ,ERRSMAL  ,RADINIT  ,ERRSINI  ,ERRZNOR  ,&
            &ERRZSOU  ,ERRTROP  ,ERREQUA  ,ERREDEQ  ,NCUTERR  ,&
            &NGROUP   ,NFITVAR  ,NCARLO   ,NLANCZ   ,NFRKAL   ,&
            &NKALTS   ,NKALTY   ,LVERBAN  ,LCPROB   ,LANOI    ,&
            &LOICR    ,LOICO    ,LOIER    ,LOIGA    ,LOIOB    ,&
            &LOIMO    ,ALACORR  ,ALOCORR  ,THRESCO  ,NKALTIM  ,&
            &NKALDT   ,NLTRA    ,LEXPJB   ,LVORCOV  ,LNHEMIS  ,&
            &LWRHESS


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: JJ, NTIMLOC

#include "namkal.h"
!     ------------------------------------------------------------------

!*       1.    Initialize default values
!              -------------------------


!        1.1 Set implicit default values

!      Reset arrays
DO JJ=1,100
  NKALTS(JJ)=_ZERO_
  NKALTY(JJ)=_ZERO_
  ALACORR(JJ)=_ZERO_
  ALOCORR(JJ)=_ZERO_
ENDDO
!      Control of covariance prediction
NSTOPKF=NSTOP
NEVOCOV=1
ERRDYN=0._JPRB
ERRMOD=0._JPRB
NGROUP=1
ERRMOD=0._JPRB
ERRLARG=0._JPRB
NCUTERR=NSMAX
ERRSMAL=2._JPRB
!      Control of initial matrix setup
NSUCOV=1
RADINIT=565000._JPRB
ERRSINI=2.E6_JPRB
ERRZNOR=16.6_JPRB
ERRZSOU=19.3_JPRB
ERRTROP=25._JPRB
ERREQUA=19._JPRB
ERREDEQ=.7_JPRB
NFITVAR=1
!      Control of interruptions
NFRKAL=MAX(1,NSTOP)
NKALTS(0)=0
NKALTY(0)=0
NKALTY(1)=99
!      Control of the analysis
NANALY=0
NLTRA=1
LVERBAN=.FALSE.
LCPROB=.TRUE.
!      Control of the correlation sampling
NCORREL=1
ALOCORR(1)=59._JPRB
ALACORR(1)=08._JPRB
THRESCO=0.15_JPRB
!      Control of the global matrix diagnostics
NCORDIA=0
!      Control of analysis debugging
LANOI=.FALSE.
LOICR=.FALSE.
LOICO=.FALSE.
LOIER=.FALSE.
LOIGA=.FALSE.
LOIOB=.FALSE.
LOIMO=.FALSE.
!      Control of Explicit Kalman filter
LWRHESS=.FALSE.
LVORCOV=.FALSE.
LNHEMIS=.FALSE.
LEXPJB=.FALSE.

!        1.2 Modify default values according to LECMWF


IF (LECMWF) THEN
ELSE
ENDIF

!     ------------------------------------------------------------------

!*       2.    Read and display actual values
!              ------------------------------

CALL POSNAM(NULNAM,'NAMKAL')
READ(NULNAM,NAMKAL)
WRITE(NULOUT,*) '------------------------------------------------'
WRITE(NULOUT,*) 'SUFKAL - Kalman Filter Configuration'
WRITE(NULOUT,*) '------------------------------------'
WRITE(NULOUT,*) ' Covariances prediction :'
WRITE(NULOUT,*) 'NEVOCOV=',NEVOCOV,' ERRDYN=',ERRDYN,' NGROUP=',NGROUP
WRITE(NULOUT,*) 'ERRMOD=',ERRMOD,' ERRLARG=',ERRLARG
WRITE(NULOUT,*) 'NCUTERR=',NCUTERR,' ERRSMAL=',ERRSMAL
WRITE(NULOUT,*) ' Setup of the initial covariances :'
WRITE(NULOUT,*) 'NSUCOV=',NSUCOV
WRITE(NULOUT,*) 'RADINIT=',RADINIT,' ERRSINI=',ERRSINI
WRITE(NULOUT,*) 'ERRZNOR=',ERRZNOR,' ERRZSOU=',ERRZSOU,' ERRTROP=',ERRTROP
WRITE(NULOUT,*) 'ERREQUA=',ERREQUA,' ERREDEQ=',ERREDEQ
WRITE(NULOUT,*) 'NFITVAR=',NFITVAR
WRITE(NULOUT,*) ' Interruptions :'
WRITE(NULOUT,*) 'NFRKAL=',NFRKAL
WRITE(NULOUT,*) 'NKALTS=',(NKALTS(JJ),JJ=0,100)
WRITE(NULOUT,*) 'NKALTY=',(NKALTY(JJ),JJ=0,100)
WRITE(NULOUT,*) ' Configuration of the analysis :'
WRITE(NULOUT,*) 'NANALY=',NANALY,' NLTRA=',NLTRA,&
 &' LVERBAN=',LVERBAN,' LCPROB=',LCPROB
WRITE(NULOUT,*) ' Configuration of the correlation samplings :'
WRITE(NULOUT,*) 'NCORREL=',NCORREL
WRITE(NULOUT,*) 'ALOCORR=',(ALOCORR(JJ),JJ=1,NCORREL)
WRITE(NULOUT,*) 'ALACORR=',(ALACORR(JJ),JJ=1,NCORREL)
WRITE(NULOUT,*) ' Configuration of the global diagnostics :'
WRITE(NULOUT,*) 'NCORDIA=',NCORDIA
WRITE(NULOUT,*) 'THRESCO=',THRESCO
WRITE(NULOUT,*) ' Debugging control :'
WRITE(NULOUT,*) 'LANOI=',LANOI,' LOICR=',LOICR
WRITE(NULOUT,*) 'LOICO=',LOICO,' LOIER=',LOIER
WRITE(NULOUT,*) 'LOIGA=',LOIGA,' LOIOB=',LOIOB
WRITE(NULOUT,*) 'LOIMO=',LOIMO
WRITE(NULOUT,*) 'LWRHESS=',LWRHESS,' LEXPJB=',LEXPJB
WRITE(NULOUT,*) 'LVORCOV=',LVORCOV,' LNHEMIS=',LNHEMIS
!     -------------------------------------------------------
!*       3. Check it

CALL CHEKAL

RETURN
END SUBROUTINE SUFKAL
