SUBROUTINE WVRG2XF(PBETARG,NWVFIELDS,KLEN)


#include "tsmbkind.h"

USE PTRGP0   , ONLY : MWAVES0
USE PTRGP9   , ONLY : MWAVES9
USE YOMDIM   , ONLY : NPROMA
USE YOMDPHY  , ONLY : NGP
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT
USE YOMGPPB  , ONLY : GPPBUF

#ifdef DOC

!**** *WVRG2XF*  - stores charnock parameter into work array 

!     Purpose.
!     --------
!                 stores charnock parameter into work array

!**   Interface.
!     ----------
!        *CALL* *WVRG2XF(PBETARG,NWVFIELDS,KLEN)*

!        Explicit arguments : 
!        ------------------
!            PBETARG   - The fields to be passed from WAVE to ATM
!            NWVFIELDS - Number of fields passed from WAVE to ATM
!            KLEN      - Number of grid points

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------


!     Author.
!     -------
!        LARS ISAKSEN *ECMWF*
!        JIM DOYLE

!     Modifications:
!     --------------
!        J. Bidlot  97-06-13: Use of the wave specific parts of the work array.
!        S. Abdalla 01-11-27: Generalised interface.

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEN, IFLD



!     LOCAL INTEGER SCALARS
INTEGER_M :: ICHFLD, ICHFLD9, IEND, IPCT, IST, JROF, JSTGLO



INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "gpnorm2.h"
END INTERFACE

INTEGER_M :: NWVFIELDS

REAL_B :: PBETARG(KLEN,NWVFIELDS)
REAL_B :: ZFLOCAL(NGPTOT,NWVFIELDS)
REAL_B :: ZGP(NPROMA,NGP)


DO IFLD=1,NWVFIELDS
  CALL IDISGPF(PBETARG(1,IFLD),ZFLOCAL(1,IFLD))
ENDDO

!*       READ WORK FILE
CALL GSTATS(1426,0)
!$OMP PARALLEL DO SCHEDULE(STATIC)&
!$OMP&PRIVATE(JSTGLO,IST,IEND,IPCT,IFLD,ICHFLD,ICHFLD9,JROF,ZGP)
DO JSTGLO=1,NGPTOT,NPROMA
  IST    = 1
  IEND   = MIN(NPROMA,NGPTOT-JSTGLO+1)
  IPCT   = 1

  CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP)

!*       COPY DATA INTO WORKFILE
  DO IFLD=1, NWVFIELDS
    ICHFLD = MWAVES0+IFLD-1
    ICHFLD9 = MWAVES9+IFLD-1
    DO JROF =IST,IEND
      ZGP(JROF,ICHFLD) = ZFLOCAL(JSTGLO+JROF-1,IFLD)
      ZGP(JROF,ICHFLD9) = ZFLOCAL(JSTGLO+JROF-1,IFLD)
    ENDDO
  ENDDO
  CALL SC2WRG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1426,1)

!!! for efficiency the norm is now computed in WAM
!!! But it is the norm on the wave model grid !!!!
!!!WRITE(NULOUT,*) ' In WVRG2XF : Grid point norm for Charnock '
!!!ICHFLD = MWAVES0
!!!CALL GPNORM2(1,ICHFLD,GPPBUF)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WVRG2XF
