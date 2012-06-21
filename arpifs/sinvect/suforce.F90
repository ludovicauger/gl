SUBROUTINE SUFORCE


!**** *SUFORCE*   - Routine to initialize forcing SV arrays 

!     Purpose.
!     --------
!           Initialize forcing SV arrays 
!**   Interface.
!     ----------
!        *CALL* *SUFORCE

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMLCZ

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Authors.
!     -------
!        Jan Barkmeijer  *ECMWF*

!     Modifications.
!     --------------
!        Original : 2000.10.01
!     -----------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA  ,NGPBLKS
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0   , ONLY : NCONF    ,NSTART
USE YOMLCZ   , ONLY : LFORCE   ,GPFORCEU ,GPFORCEV ,GPFORCET  ,&
                     &GPFORCEQ ,GPFORCESP,RSPFORCE ,LFORCEWR
USE YOMCVA   , ONLY : NVADIM
USE YOMNMIA  , ONLY : LNMIRQ,NITNMI
USE YOMSTOPH , ONLY : LFORCENL 
USE YOMVWRK  , ONLY : NPCKGPTRAJ


IMPLICIT NONE

REAL_B :: ZWORK(NVADIM)
CHARACTER*16 CLFILE

INTERFACE
#include "readvec.h"
END INTERFACE

!     ------------------------------------------------------------------

IF (NPCKGPTRAJ > 1) CALL ABOR1('SUFORCE: NPCKGPTRAJ>1 NOT ALLOWED')

ALLOCATE(GPFORCEU(NPROMA,NFLEVG,NGPBLKS,(NSTART-NITNMI):1))
ALLOCATE(GPFORCEV(NPROMA,NFLEVG,NGPBLKS,(NSTART-NITNMI):1))
ALLOCATE(GPFORCET(NPROMA,NFLEVG,NGPBLKS,(NSTART-NITNMI):1))
ALLOCATE(GPFORCEQ(NPROMA,NFLEVG,NGPBLKS,(NSTART-NITNMI):1))
ALLOCATE(GPFORCESP(NPROMA,NGPBLKS,(NSTART-NITNMI):1))


GPFORCEU(:,:,:,:)=_ZERO_
GPFORCEV(:,:,:,:)=_ZERO_
GPFORCET(:,:,:,:)=_ZERO_
GPFORCEQ(:,:,:,:)=_ZERO_
GPFORCESP(:,:,:) =_ZERO_


WRITE(NULOUT,9990) 'GPFORCEU ',SIZE(GPFORCEU),SHAPE(GPFORCEU)
WRITE(NULOUT,9990) 'GPFORCEV ',SIZE(GPFORCEV),SHAPE(GPFORCEV)
WRITE(NULOUT,9990) 'GPFORCET ',SIZE(GPFORCET),SHAPE(GPFORCET)
WRITE(NULOUT,9990) 'GPFORCEQ ',SIZE(GPFORCEQ),SHAPE(GPFORCEQ)  
WRITE(NULOUT,9990) 'GPFORCESP ',SIZE(GPFORCESP),SHAPE(GPFORCESP)


! spectral array used in adjoint integration
IF(.NOT.LFORCENL) THEN
  ALLOCATE(RSPFORCE(NVADIM))
  RSPFORCE(:)=_ZERO_

  WRITE(NULOUT,9990) 'RSPFORCE  ',SIZE(RSPFORCE),SHAPE(RSPFORCE)
ENDIF

IF (LFORCENL) THEN
  WRITE(NULOUT,*) 'APPLY FORCING'

  CLFILE = 'perturb'
  CALL READVEC (CLFILE)
 
  LFORCEWR=.TRUE.
  CALL STEPO('0AA000000')
  LFORCEWR=.FALSE.
  CALL SUALSPA
ENDIF
  
  
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
END SUBROUTINE SUFORCE
