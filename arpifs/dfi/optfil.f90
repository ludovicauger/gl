SUBROUTINE OPTFIL(PTAUP,PTAUS,PDT,KLEN,LDPRINT,PHW)

#ifdef DOC

!**** *OPTFIL* -  Computing DFI weights for optimal filter

!     Purpose :  Computes filtering weights used during
!     -------    digital filter initialization : optimal filter


!** Interface :
!   ----------
!              *CALL* *OPTFIL(..)*

!              Explicit arguments :
!              -------------------
!  Input :
! PTAUP   :  Period of pass-band edge (seconds)
! PTAUS   :  Period of stop-band edge (seconds)
! PDT     :  Time-step (seconds)
! KLEN    :  Half-length of the filter
! LDPRINT :  Logical switch for messages
!  Output :
! PHW :  Impulse Response / Weights : PHW(i)= weight of x(i-1) i=1,2*KLEN+1

!              Implicit arguments :  None
!              -------------------

!     Method : see reference
!     ------

!     Externals : OPTFILB , ABORT
!     ---------

!     Reference :     Documentation of ARPEGE/ALADIN
!     ---------       HIRLAM Technical Report nr 10

!     Author :        G. Radnoti  *CNRM/GMAP/MICECO*
!     ------

!     Modifications :
!     -------------
!        Original : 93-01-20
!        D. Giard : 95-04-07  splitting , doctor form
!        D. Giard : 96-01-18  deviations are no longer output arguments
!----------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEN

!     DUMMY LOGICAL SCALARS
LOGICAL LDPRINT

!     DUMMY REAL SCALARS
REAL_B :: PDT
REAL_B :: PTAUP
REAL_B :: PTAUS


REAL_B :: ZF(20),ZFX(10),ZWTX(10),ZDEVIA(10)
REAL_B :: PHW(181)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBANDS, IGRID, ILEN, ITYPE, J

!     LOCAL REAL SCALARS
REAL_B :: ZCV, ZDF, ZDT, ZDTAU, ZFC, ZSUMH, ZTAUC


!        1. Fill the control vectors for MCCPAR

! Length of filter
ILEN = 2*KLEN+1
IF (ILEN < 3.OR. ILEN > 128)&
  &CALL ABOR1(' Check number of timesteps for OPTFIL')
! The following three should always be the same :
ITYPE = 1
IBANDS = 2
IGRID = 16
! Calculate transition frequencies
! (f=Dt/TAU : 1-> f=0  2-> pass-band (TAUP)  3-> stop-band (TAUS)  4-> TAU=2*Dt)
ZDT = ABS(PDT)
ZF(1) = _ZERO_
ZF(2) = ZDT/PTAUP
ZF(3) = ZDT/PTAUS
ZF(4) = _HALF_
IF(ZF(2) < _ZERO_) CALL ABOR1(' TAUP too large in OPTFIL')
IF(ZF(3) > _HALF_) CALL ABOR1(' TAUS too small in OPTFIL')
! Slopes
ZFX(1) = _ONE_
ZFX(2) = _ZERO_
! Relative weights in pass(1)- and stop(2)-bands.
ZWTX(1) = _ONE_
ZWTX(2) = _ONE_

!        2. Compute weights

CALL OPTFILB(ILEN,ITYPE,IBANDS,IGRID,LDPRINT,ZF,ZFX,ZWTX,ZDEVIA,PHW)
! Fill out the array PHW (only first half filled in MCCPAR).
DO J=1,KLEN
  PHW(ILEN+1-J) = PHW(J)
ENDDO
! Normalize the sums to be unity.
ZSUMH = _ZERO_
DO J=1,ILEN
  ZSUMH = ZSUMH + PHW(J)
ENDDO
DO J=1,ILEN
  PHW(J) = PHW(J)/ZSUMH
ENDDO

!        2. Printings


!   TAUP: period of pass-band edge (s)  TAUS: period of stop-band edge (s)
!   TAUC: cut-off period (s)            DTAU: transition half-width (s)
!   FP = DT/TAUP  ,  FS = DT/TAUS  ,  FC = DT/TAUC  ,  DF = DT/DTAU
! (FP,FC,FS) is an arithmetic progression :
!   FP = FC - DF  ,  FS = FC + DF  ,  FC =(FS+FP)/2 ,  DF =(FS-FP)/2
! so (1/FS,1/FC,1/FP) is a harmonic one :
!   TAUP= 1/( (1/TAUC)-(1/DTAU) )       TAUS = 1/( (1/TAUC)+(1/DTAU) )
!   TAUC= 2/( (1/TAUS)+(1/TAUP) )       DTAU = 2/( (1/TAUS)-(1/TAUP) )

IF (LDPRINT) THEN
  ZTAUC = _TWO_/((_ONE_/PTAUS)+(_ONE_/PTAUP))
  ZDTAU = _TWO_/((_ONE_/PTAUS)-(_ONE_/PTAUP))
  ZFC = ZDT/ZTAUC
  ZDF = ZDT/ZDTAU
  ZCV = 3600._JPRB
  WRITE(6,'('' Optimal Filter '')')
  WRITE(6,'('' TAUs TAUp TAUc dTAU (h)'',4F8.3)')&
   &PTAUS/ZCV,PTAUP/ZCV,ZTAUC/ZCV,ZDTAU/ZCV
  WRITE(6,'(''  Fs   Fp   Fc   dF     '',4F8.5)')ZF(3),ZF(2),ZFC,ZDF
  WRITE(6,'('' Weights in stop and pass bands    '',2F8.4)')ZWTX(2),ZWTX(1)
  WRITE(6,'('' Deviations in stop and pass bands '',2F8.4)')&
   &ZDEVIA(2),ZDEVIA(1)
ENDIF

RETURN
END SUBROUTINE OPTFIL



