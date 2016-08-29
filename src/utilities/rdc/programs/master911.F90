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
!        R. El Khatib 26-Jun-2013 Modularization, optimization.
! ---------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB     ,JPIM
USE PARKIND2  ,ONLY : JPRH
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE MPL_MODULE, ONLY : MPL_INIT ,MPL_MYRANK ,MPL_BUFFER_METHOD, MPL_END, MPL_NPROC

! ---------------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZFACTD,ZFACTDREF,ZSIZE,ZSIZEREF,ZSTRET
REAL(KIND=JPRB) :: ZSEUIL,ZDGL

INTEGER(KIND=JPIM) :: IULOUT
INTEGER(KIND=JPIM) :: INIMES
INTEGER(KIND=JPIM) :: IULNAM,IULDILA,IULCONT,IOPROC
INTEGER(KIND=JPIM) :: IPRINTLEV,IMPL_OUTPUT,INPROC
INTEGER(KIND=JPIM) :: IMBX_SIZE,IMP_TYPE
INTEGER(KIND=JPIM) :: IMYPROC,ITAG
INTEGER(KIND=JPIM) :: INSMAX,INSMIN,INSLIM,INDGLG,IOUTENV(6),IFACTD
INTEGER(KIND=JPIM) :: ITEST, ITESTIO, IDLON, IDGLH, IDGLHRAW

LOGICAL :: LLPROVIDED_NSMAX
LOGICAL :: LLIMST
LOGICAL :: LLIO_PNM
LOGICAL :: LLOPT_NSLIM

CHARACTER(LEN=32) :: CLENV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ---------------------------------------------------------------------------

!--------------------------------------------------------------------
! NAM911: contains variables for externalised configuration 911
!--------------------------------------------------------------------

! IPRINTLEV       : printings level (0, 1 or 2).
! IMPL_OUTPUT     : printings level in MPL communications (put 2 for more printings)
! INPROC          : number of mpi tasks.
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
! LLPROVIDED_NSMAX: T (resp. F): INSMAX,INDGLG are provided
!                   (resp. not provided) in the namelist. If F, INSMAX,INDGLG
!                   are automatically recomputed in the code.
! LLIO_PNM        : T: alternate architecture storing PNM in LFI files (call to SUDIL_IO).
!                   F: architecture which does not store PNM in LFI files (call to SUDIL).
! ITEST           : For testing in DILATB (between 0 and 2).
! ITESTIO         : For testing : 0 = No I/Os ; 1 = with I/Os 

NAMELIST / NAM911 / IPRINTLEV,IMPL_OUTPUT,IMBX_SIZE,IMP_TYPE, &
 & INSMAX,INSMIN,INSLIM,LLOPT_NSLIM,INDGLG,ZSTRET,ITESTIO,&
 & LLPROVIDED_NSMAX,LLIO_PNM,ITEST,IULOUT

! ---------------------------------------------------------------------------

#include "sudil.h"
#include "suncmax.h"

! ---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MASTER911',0,ZHOOK_HANDLE)
! ---------------------------------------------------------------------------

!       0. Sets-up distributed memory environment.

CALL GET_ENVIRONMENT_VARIABLE('DR_HOOK_NOT_MPI',CLENV)
IF (CLENV == '1' .OR. CLENV == 'true' .OR. CLENV == 'TRUE') THEN
  CALL MPL_INIT
ENDIF

!       1. Computes some default values.

! Logical units (must be consistent with arp/yomlun.F90 ones).
IULOUT=6
IULNAM=4
IULDILA=46
IULCONT=47

! Printings.
IPRINTLEV=0
IMPL_OUTPUT=0

! Distributed memory environment.
IMBX_SIZE=4000000
IMP_TYPE=2

! Dimensions and geometry.
INSMAX=159
INSMIN=42
INSLIM=9999
INDGLG=160
ZSTRET=3.0_JPRB
LLPROVIDED_NSMAX=.TRUE.

! Use of LFI files to store PNM.
LLIO_PNM=.FALSE.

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
ITESTIO=1

!       2. Reads namelist.

OPEN(IULNAM,ACTION="READ")
READ (IULNAM,NAM911)

!       3. Sets-up non modifiable constants.

INPROC=MPL_NPROC()
IMYPROC=MPL_MYRANK()
CALL MPL_BUFFER_METHOD(KMP_TYPE=IMP_TYPE,KMBX_SIZE=IMBX_SIZE)


ITAG=600
IOPROC=1

!       5. Other set-up and some printings.

! * Automatic calculation of INSMAX and INDGLG knowing INSMIN,ZSTRET.
!   Compilation with quadruple precision is highly recommended.
IF (.NOT.LLPROVIDED_NSMAX) THEN
  ZSEUIL=1.E-13_JPRB
  CALL SUNCMAX(INSMIN,ZSTRET,ZSEUIL,INSMAX)
! INDGLG should be a multiple of 4 to fit the spectral transforms package.
  IDGLHRAW=(INSMAX+1)/2
  IDGLH=2*((IDGLHRAW+1)/2)
  INDGLG=2*IDGLH
  IDLON=2*INDGLG
! ZSTRET > 1 assumed
  INSMAX=(IDLON-3)/2
ENDIF

! * Printings of namelist values:
IF (IMYPROC==1) THEN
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
  WRITE(UNIT=IULOUT,FMT='('' LLPROVIDED_NSMAX = '',L2)') LLPROVIDED_NSMAX
  WRITE(UNIT=IULOUT,FMT='('' LLIO_PNM = '',L2)') LLIO_PNM
  WRITE(UNIT=IULOUT,FMT='('' ITEST = '',I4, '' ITESTIO = '',I4)') ITEST, ITESTIO
  WRITE(UNIT=IULOUT,FMT='('' '')')
  CALL FLUSH(IULOUT)
ENDIF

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
IF (IMYPROC==1) THEN
  WRITE(UNIT=IULOUT,FMT='('' MASTER911 printings: granularity factor '')')
  WRITE(UNIT=IULOUT,FMT='('' IFACTD = '',I6)') IFACTD
  WRITE(UNIT=IULOUT,FMT='('' '')')
ENDIF

!       6. Checkings.

IF(INSLIM < INSMIN) THEN
  CALL ABOR1(' MASTER911: INSLIM >= INSMIN')
ENDIF

CALL SUDIL(INSMAX,INSMIN,INSLIM,INDGLG,INPROC,IMYPROC,IOUTENV,ZSTRET,LLIMST,&
 & INIMES,IFACTD,ITAG,LLOPT_NSLIM,ITEST,ITESTIO,LLIO_PNM,IMBX_SIZE)

CALL MPL_END

! ---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MASTER911',1,ZHOOK_HANDLE)
END PROGRAM MASTER911
