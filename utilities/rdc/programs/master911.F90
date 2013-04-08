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

USE MPL_MODULE, ONLY : MPL_INIT ,MPL_MYRANK ,MPL_BUFFER_METHOD

! ---------------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZFACTD,ZFACTDREF,ZSIZE,ZSIZEREF,ZSTRET
REAL(KIND=JPRB) :: ZSEUIL,ZNCS,ZDLON,ZDGL
REAL(KIND=JPRH),ALLOCATABLE :: ZDLMU(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSQM2(:),ZZW(:)

INTEGER(KIND=JPIM) :: INIMES
INTEGER(KIND=JPIM) :: IULOUT,IULNAM,IULDILA,IULCONT,IULPNMS,IULPNMC,IOPROC
INTEGER(KIND=JPIM) :: IPRINTLEV,IMPL_OUTPUT,INPROC
INTEGER(KIND=JPIM) :: IMBX_SIZE,IMP_TYPE
INTEGER(KIND=JPIM) :: IMYPROC,ITAG
INTEGER(KIND=JPIM) :: INSMAX,INSMIN,INSLIM,INDGLG,INDGNH,IOUTENV(8),IFACTD
INTEGER(KIND=JPIM) :: INREG
INTEGER(KIND=JPIM) :: ITEST

LOGICAL :: LLIN_GRID
LOGICAL :: LLPROVIDED_NSMAX
LOGICAL :: LLIMST
LOGICAL :: LLIO_PNM
LOGICAL :: LLOPT_PNM
LOGICAL :: LLOPT_NSLIM
LOGICAL :: LL_PERLAT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ---------------------------------------------------------------------------

!--------------------------------------------------------------------
! NAM911: contains variables for externalised configuration 911
!--------------------------------------------------------------------

! IPRINTLEV       : printings level (0, 1 or 2).
! IMPL_OUTPUT     : printings level in MPL communications (put 2 for more printings)
! INPROC          : total numbers of processors.
! IMBX_SIZE       : user-provided mailbox size
! IMP_TYPE        : 1=blocked   (MPI_SEND/RECV)
!                 : 2=buffered  (MPI_BSEND/MPI_BRECV)
!                 : 3=immediate (MPI_ISEND/MPI_IRECV)
! INSMAX          : upper truncation.
! INSMIN          : lower truncation.
! INSLIM          : intermediate truncation for optimisations, assumed to be >= INSMIN.
!                   if INSMIN <= INSLIM < INSMAX, DILA/CONT articles are split
!                    into WNUM and WNUC.
! LLOPT_NSLIM     : active only if INSMIN <= INSLIM < INSMAX; in this case
!                   articles named WNUC are not written.
! INDGLG          : number of Gaussian latitudes (must be an even number)
! ZSTRET          : stretching coefficient.
! LLIN_GRID       : T/F if linear/quadratic Gaussian grid used to compute PNM.
! LLPROVIDED_NSMAX: T (resp. F): INSMAX,INDGLG are provided
!                   (resp. not provided) in the namelist. If F, INSMAX,INDGLG
!                   are automatically recomputed in the code.
! LLIO_PNM        : T: alternate architecture storing PNM in LFI files (call to SUDIL_IO).
!                   F: architecture which does not store PNM in LFI files (call to SUDIL).
! LLOPT_PNM       : T: use SUPLIC instead of SUPLIS to compute PNM
!                   (SUPLIC = optimised version of SUPLIS using OpenMp).
! INREG           : Number of regions, if LLIO_PNM=T.
!                   Increasing INREG reduces memory, and increases the number of articles
!                   stored on files FILPNMS and FILPNMC.
! LL_PERLAT       : T: transpositions on PNM are done latitude per latitude.
!                   F: all latitudes for transpositions on PNM are done at the same time.
! ITEST           : For testing in DILATB (between 0 and 2).

NAMELIST / NAM911 / IPRINTLEV,IMPL_OUTPUT,INPROC,IMBX_SIZE,IMP_TYPE, &
 & INSMAX,INSMIN,INSLIM,LLOPT_NSLIM,INDGLG,ZSTRET,LLIN_GRID,&
 & LLPROVIDED_NSMAX,LLIO_PNM,LLOPT_PNM,INREG,LL_PERLAT,ITEST

! ---------------------------------------------------------------------------

INTERFACE
#include "sudil.h"
#include "sudil_io.h"
#include "sugaw36.h"
#include "suncmax.h"
#include "sucst_ifsaux.h"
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
IULPNMS=48
IULPNMC=49

! Printings.
IPRINTLEV=0
IMPL_OUTPUT=0

! Distributed memory environment.
INPROC=1
IMBX_SIZE=4000000
IMP_TYPE=2

! Optimisations.
LLOPT_PNM=.TRUE.
LL_PERLAT=.TRUE.

! Dimensions and geometry.
INSMAX=159
INSMIN=42
INSLIM=9999
INDGLG=160
ZSTRET=3.0_JPRB
LLIN_GRID=.TRUE.
LLPROVIDED_NSMAX=.TRUE.

! Use of LFI files to store PNM.
LLIO_PNM=.FALSE.
INREG=1

! Other control variables for LFI files.
LLIMST=.FALSE.
INIMES=0
LLOPT_NSLIM=.FALSE.

! Testing.
IF (INSMAX <= 200) THEN
  ITEST=2
ELSE
  ITEST=1
ENDIF

!       2. Reads namelist.

OPEN(IULNAM,ACTION="READ")
READ (IULNAM,NAM911)

!       3. Sets-up non modifiable constants.

CALL SUCST_IFSAUX

!       4. Sets-up distributed memory environment.

IF (INPROC>1) THEN
  CLOSE(IULNAM)
  CALL MPL_INIT(KOUTPUT=IMPL_OUTPUT,KUNIT=IULOUT)
  OPEN(IULNAM,ACTION="READ")
ENDIF

IF (INPROC>1) THEN
  IMYPROC=MPL_MYRANK()
ELSE
  IMYPROC=1
ENDIF

IF (INPROC>1) THEN
  CALL MPL_BUFFER_METHOD(KMP_TYPE=IMP_TYPE,KMBX_SIZE=IMBX_SIZE)
ENDIF

LL_PERLAT=LL_PERLAT.AND.(INPROC>1).AND.(.NOT.LLIO_PNM)

ITAG=600
IOPROC=1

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
  IF (LLIN_GRID) THEN
    ZDLON=2._JPRB*REAL(INSMAX,JPRB)+ZNCS
  ELSE
    ZDLON=3._JPRB*REAL(INSMAX,JPRB)+ZNCS
  ENDIF
  ZDGL=0.5_JPRB*ZDLON
  INDGLG=NINT(ZDGL)
  INDGLG=INDGLG+MOD(INDGLG,2)
ENDIF

INDGNH=INDGLG/2

! * Printings of namelist values:
WRITE(UNIT=IULOUT,FMT='('' '')')
WRITE(UNIT=IULOUT,FMT='('' MASTER911 printings: namelist variables '')')
WRITE(UNIT=IULOUT,FMT='('' IPRINTLEV = '',I6)') IPRINTLEV
WRITE(UNIT=IULOUT,FMT='('' IMPL_OUTPUT = '',I6)') IMPL_OUTPUT
WRITE(UNIT=IULOUT,FMT='('' INPROC = '',I6)') INPROC
WRITE(UNIT=IULOUT,FMT='('' IMBX_SIZE = '',I12)') IMBX_SIZE
WRITE(UNIT=IULOUT,FMT='('' IMP_TYPE = '',I2)') IMP_TYPE
WRITE(UNIT=IULOUT,FMT='('' INSMAX = '',I6)') INSMAX
WRITE(UNIT=IULOUT,FMT='('' INSMIN = '',I6)') INSMIN
WRITE(UNIT=IULOUT,FMT='('' INSLIM = '',I6)') INSLIM
WRITE(UNIT=IULOUT,FMT='('' LLOPT_NSLIM = '',L2)') LLOPT_NSLIM
WRITE(UNIT=IULOUT,FMT='('' INDGLG = '',I6)') INDGLG
WRITE(UNIT=IULOUT,FMT='('' ZSTRET = '',E20.14)') ZSTRET
WRITE(UNIT=IULOUT,FMT='('' LLIN_GRID = '',L2)') LLIN_GRID
WRITE(UNIT=IULOUT,FMT='('' LLPROVIDED_NSMAX = '',L2)') LLPROVIDED_NSMAX
WRITE(UNIT=IULOUT,FMT='('' LLIO_PNM = '',L2)') LLIO_PNM
WRITE(UNIT=IULOUT,FMT='('' LLOPT_PNM = '',L2)') LLOPT_PNM
WRITE(UNIT=IULOUT,FMT='('' INREG = '',I4)') INREG
WRITE(UNIT=IULOUT,FMT='('' LL_PERLAT = '',L2)') LL_PERLAT
WRITE(UNIT=IULOUT,FMT='('' ITEST = '',I4)') ITEST
WRITE(UNIT=IULOUT,FMT='('' '')')
CALL FLUSH(IULOUT)

! * IOUTENV for outputs environment.
IOUTENV(1)=IULOUT
IOUTENV(2)=IPRINTLEV
IOUTENV(3)=IOPROC
IF (IMYPROC == IOPROC) THEN
  IOUTENV(4)=1
ELSE
  IOUTENV(4)=0
ENDIF
IOUTENV(5)=IULDILA
IOUTENV(6)=IULCONT
IOUTENV(7)=IULPNMS
IOUTENV(8)=IULPNMC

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

!       6. Checkings.

IF(LLIO_PNM) THEN
  IF (INPROC > INREG) CALL ABOR1(' MASTER911: INPROC must be <= INREG')
  IF (MOD(INREG,INPROC)/=0) CALL ABOR1(' MASTER911: INREG must a multiple of INPROC')
  IF (INREG > 300) CALL ABOR1(' MASTER911: INREG must be <= 300')
  IF (2*INREG > 2+INSMIN-MOD(INSMIN,2)) CALL ABOR1(' MASTER911: 2*INREG must be <= 2+INSMIN-MOD(INSMIN,2)')
ENDIF
IF(INSLIM < INSMIN) THEN
  CALL ABOR1(' MASTER911: INSLIM >= INSMIN')
ENDIF

CALL FLUSH(IULOUT)

!       7. Calculation of Gaussian weights for truncation INSMAX.

ALLOCATE(ZSQM2(INDGLG)) 
ALLOCATE(ZDLMU(INDGLG)) 
ALLOCATE(ZZW(INDGLG)) 
CALL SUGAW36(IOUTENV(1:4),INDGLG,ZSQM2,ZDLMU,ZZW)
DEALLOCATE(ZSQM2)

!       8. Calls SUDIL or SUDIL_IO.

IF(LLIO_PNM) THEN
  CALL SUDIL_IO(INSMAX,INSMIN,INSLIM,INDGLG,INDGNH,INREG,INPROC,IMYPROC,IOUTENV(1:8),ZSTRET,LLIMST,&
   & INIMES,IFACTD,ITAG,ZDLMU,ZZW,LLOPT_NSLIM,LLOPT_PNM,ITEST)
ELSE
  CALL SUDIL(INSMAX,INSMIN,INSLIM,INDGLG,INDGNH,INPROC,IMYPROC,IOUTENV(1:6),ZSTRET,LLIMST,&
   & INIMES,IFACTD,ITAG,ZDLMU,ZZW,LLOPT_NSLIM,LLOPT_PNM,LL_PERLAT,ITEST)
ENDIF

!       9. Deallocations.

DEALLOCATE(ZDLMU) 
DEALLOCATE(ZZW) 

! ---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MASTER911',1,ZHOOK_HANDLE)
END PROGRAM MASTER911
