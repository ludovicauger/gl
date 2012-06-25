PROGRAM MASTER911

! ---------------------------------------------------------------------------
! Program MASTER for configuration 911
! Makes dilatation-contraction matrices.
! Requires following projects: XRD, XLA, TFL.

!     Method.
!     -------
!        See documentation about conf 911.

!     Externals.
!     ----------
!       SUDIL,SUGAW36,SUNCMAX.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP).

!     Modifications.
!     --------------
!        Original : June 2009
! ---------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB     ,JPIM
USE PARKIND2  ,ONLY : JPRH
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE MPL_MODULE, ONLY : MPL_INIT ,MPL_MYRANK

! ---------------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZFACTD,ZFACTDREF,ZSIZE,ZSIZEREF,ZSTRET
REAL(KIND=JPRB) :: ZRA,ZPI,ZCST(2)
REAL(KIND=JPRB) :: ZSEUIL,ZNCS,ZDLON,ZDGL
REAL(KIND=JPRH),ALLOCATABLE :: ZDLMU(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSQM2(:),ZZW(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZFN(:,:), ZFNLAT(:)
REAL(KIND=JPRB) :: ZFNN

INTEGER(KIND=JPIM) :: INIMES
INTEGER(KIND=JPIM) :: IULOUT,IULNAM,IULDILA,IULCONT,IPRINTLEV,INPROC
INTEGER(KIND=JPIM) :: IMYPROC,ITAG
INTEGER(KIND=JPIM) :: INSMAX,INSMIN,INDGLG,INDGNH,IOUTENV(4),IFACTD
INTEGER(KIND=JPIM) :: ISTART,IK,IODD,JN,JGL

LOGICAL :: LLPROVIDED_NSMAX
LOGICAL :: LLIMST

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ---------------------------------------------------------------------------

!--------------------------------------------------------------------
! NAM911: contains variables for externalised configuration 911
!--------------------------------------------------------------------

! IPRINTLEV: printings level
! INPROC   : total numbers of processors.
! INSMAX   : upper truncation.
! INSMIN   : lower truncation.
! INDGLG   : number of Gaussian latitudes (must be an even number)
! ZSTRET   : stretching coefficient.
! LLPROVIDED_NSMAX: T (resp. F): INSMAX,INDGLG are provided
!            (resp. not provided) in the namelist. If F, INSMAX,INDGLG
!            are automatically recomputed in the code.

NAMELIST / NAM911 / IPRINTLEV,INPROC,INSMAX,INSMIN,INDGLG,ZSTRET, &
 & LLPROVIDED_NSMAX

! ---------------------------------------------------------------------------

INTERFACE
#include "sudil.h"
#include "sugaw36.h"
#include "suncmax.h"
END INTERFACE

! ---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MASTER911',0,ZHOOK_HANDLE)
! ---------------------------------------------------------------------------

!       1. Computes some default values.

! Logical units (must be consistent with arp/yomlun.F90 ones).
IULOUT=20
IULNAM=4
IULDILA=46
IULCONT=47

! Printings.
IPRINTLEV=0

! Distributed memory environment.
INPROC=1

! Dimensions and geometry.
INSMAX=159
INSMIN=42
INDGLG=240
ZSTRET=3.0_JPRB
LLPROVIDED_NSMAX=.TRUE.

!       2. Reads namelist.

READ (IULNAM,NAM911)

!       3. Sets-up non modifiable constants.

! Universal constants (must be consistent with arp/yomcst.F90 ones).
ZRA=6371229._JPRB
ZPI=2.0_JPRB*ASIN(1.0_JPRB)
ZCST(1)=ZRA
ZCST(2)=ZPI

!       4. Sets-up distributed memory environment.

! CLOSE(IULNAM)
IF (INPROC>1) THEN
  CALL MPL_INIT(KOUTPUT=IPRINTLEV,KUNIT=IULOUT)
ENDIF
! OPEN(IULNAM,ACTION="READ")

IF (INPROC>1) THEN
  IMYPROC=MPL_MYRANK()
ELSE
  IMYPROC=1
ENDIF

ITAG=600

!       5. Other set-up and some printings.

! * Automatic calculation of INSMAX,INDGLG,INDGNH knowing INSMIN,ZSTRET.
!   Compilation with quadruple precision is highly recommended.
IF (.NOT.LLPROVIDED_NSMAX) THEN
  ZSEUIL=1.E-13_JPRB
  CALL SUNCMAX(INSMIN,ZSTRET,ZSEUIL,INSMAX)
  IF (ZSTRET > 1.0_JPRB) THEN
    ZNCS=3._JPRB
  ELSE
    ZNCS=1._JPRB
  ENDIF
  ZDLON=3._JPRB*REAL(INSMAX,JPRB)+ZNCS
  ZDGL=0.5_JPRB*ZDLON
  INDGLG=NINT(ZDGL)
  INDGLG=INDGLG+MOD(INDGLG,2)
ENDIF

INDGNH=INDGLG/2

! * Printings of namelist values:
WRITE(UNIT=IULOUT,FMT='('' '')')
WRITE(UNIT=IULOUT,FMT='('' MASTER911 printings: namelist variables '')')
WRITE(UNIT=IULOUT,FMT='('' IPRINTLEV = '',I6)') IPRINTLEV
WRITE(UNIT=IULOUT,FMT='('' INPROC = '',I6)') INPROC
WRITE(UNIT=IULOUT,FMT='('' INSMAX = '',I6)') INSMAX
WRITE(UNIT=IULOUT,FMT='('' INSMIN = '',I6)') INSMIN
WRITE(UNIT=IULOUT,FMT='('' INDGLG = '',I6)') INDGLG
WRITE(UNIT=IULOUT,FMT='('' ZSTRET = '',E20.14)') ZSTRET
WRITE(UNIT=IULOUT,FMT='('' LLPROVIDED_NSMAX = '',L2)') LLPROVIDED_NSMAX
WRITE(UNIT=IULOUT,FMT='('' '')')
CALL FLUSH(IULOUT)

! * IOUTENV for outputs environment.
IOUTENV(1)=IULOUT
IOUTENV(2)=IPRINTLEV
IOUTENV(3)=IULDILA
IOUTENV(4)=IULCONT

! * Granularity factor for dilatation-contraction matrices (IFACTD).
!   Must be consistent with the content of arp/setup/sufrag.F90
IF (ZSTRET > 1.0_JPRB) THEN
  ZSIZEREF=6232525._JPRB
  ZFACTDREF=10._JPRB
  ZSIZE=0.5_JPRB*REAL(INSMIN+1,JPRB)*REAL(INSMIN+2,JPRB)*REAL(INSMAX+1,JPRB)&
   & -(1.0_JPRB/6._JPRB)*REAL(INSMIN,JPRB)*REAL(INSMIN+1,JPRB)*REAL(INSMIN+2,JPRB)
  ZFACTD=ZFACTDREF*ZSIZE/ZSIZEREF
  IFACTD=MAX(1,NINT(ZFACTD))
  ! upper bound to 120 to be consistent with the limits of the LFI software.
  IFACTD=MIN(MAX(IFACTD,1),120)
ELSE
  IFACTD=1
ENDIF
WRITE(UNIT=IULOUT,FMT='('' MASTER911 printings: granularity factor '')')
WRITE(UNIT=IULOUT,FMT='('' IFACTD = '',I6)') IFACTD
WRITE(UNIT=IULOUT,FMT='('' '')')
CALL FLUSH(IULOUT)

! * Calculation of Gaussian weights for truncation INSMAX:
ISTART=1
ALLOCATE(ZFN(0:INDGLG,0:INDGLG))
ALLOCATE(ZFNLAT(0:INDGLG/2)) 
ALLOCATE(ZSQM2(INDGLG)) 
ALLOCATE(ZDLMU(INDGLG)) 
ALLOCATE(ZZW(INDGLG)) 
! Belousov, Swarztrauber use ZFN(0,0)=SQRT(2._JPRB)
! IFS normalisation chosen to be 0.5*Integral(Pnm**2) = 1
ZFN(0,0)=2._JPRB
DO JN=ISTART,INDGLG
  ZFNN=ZFN(0,0)
  DO JGL=1,JN
    ZFNN=ZFNN*SQRT(1._JPRB-0.25_JPRB/REAL(JGL**2,JPRB))
  ENDDO
  IODD=MOD(JN,2)
  ZFN(JN,JN)=ZFNN
  DO JGL=2,JN-IODD,2
    ZFN(JN,JN-JGL)=ZFN(JN,JN-JGL+2) &
     & *REAL((JGL-1)*(2*JN-JGL+2),JPRB)/REAL(JGL*(2*JN-JGL+1),JPRB)
  ENDDO
ENDDO
IODD=MOD(INDGLG,2)
IK=IODD   
DO JGL=IODD,INDGLG,2
  ZFNLAT(IK)=ZFN(INDGLG,JGL)
  IK=IK+1
ENDDO 
CALL SUGAW36(IOUTENV,ZCST,INDGLG,ZFNLAT,ZSQM2(1),ZDLMU,ZZW)
DEALLOCATE(ZSQM2)
DEALLOCATE(ZFN)
DEALLOCATE(ZFNLAT)

!       6. Calls SUDIL.

CALL SUDIL(INSMAX,INSMIN,INDGLG,INDGNH,INPROC,IMYPROC,IOUTENV,ZSTRET,LLIMST,&
 & INIMES,IFACTD,ITAG,ZDLMU,ZZW) 
DEALLOCATE(ZDLMU) 
DEALLOCATE(ZZW) 

! ---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MASTER911',1,ZHOOK_HANDLE)
END PROGRAM MASTER911
