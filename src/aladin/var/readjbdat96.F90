SUBROUTINE READJBDAT96(YDGEOMETRY,YD_JB_STRUCT,CDFILE,KSMAX,KMSMAX,KFLEVG,PFCOVTPS,PFCOVP,PFCOVD,PFCOVQ,KPRT)

!**** *READJBDAT* - Input data for the background constraint Jb for Aladin

!    Purpose. Read and prepare data for the error covariance model.
!    --------

!    Interface. CALL READJBDAT96
!    ----------

!    Implicit arguments : 
!    --------------------

!    Explicit arguments : 
!    -------------------- 
!                         

!    Method.
!    -------
!    1. Read data from Jbtype-dependent files. Split from SUEJBDAT96

!    Externals: see below.
!    ----------

!    Author : Y. Michel, CNRM/GMAP
!    --------
!     2015-10-28 Original

!    Modifications :
!    ---------------
!    ------------------------------------------------------------------
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,RESERVE_LUN, FREE_LUN
USE YOMMP0   , ONLY : NPROC, MYPROC
USE YOMJG    , ONLY : TYPE_JB_STRUCT
!    ------------------------------------------------------------------
IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)       :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT
CHARACTER(LEN=*) ,INTENT(IN)    :: CDFILE ! stabal96.cv
INTEGER(KIND=JPIM), INTENT(INOUT)           :: KSMAX
INTEGER(KIND=JPIM), INTENT(INOUT)           :: KMSMAX
INTEGER(KIND=JPIM), INTENT(INOUT)           :: KFLEVG
! note: order of args as in suejbdat96 (warning)
REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT)   :: PFCOVTPS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT)   :: PFCOVP(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT)   :: PFCOVD(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT)   :: PFCOVQ(:,:,:)
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL     :: KPRT ! print level

!    ------------------------------------------------------------------

!  file-specific data
REAL(KIND=JPRB), ALLOCATABLE :: ZPDAT(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZDUM(:,:,:)

!  GSA file-specific data
CHARACTER :: CLID*10,CLCOM*70
CHARACTER(LEN=10), PARAMETER :: CLJBTYPE='STABAL96'

INTEGER(KIND=JPIM) :: ICHKWD, IDATE, IDIM1, IDIM2, ILENDEF, &
     & INBMAT, INBSET, IORIG, IPAR1, IPAR2, ISETDIST, &
     & ITIME, ITYPDI1, ITYPDI2, ITYPMAT, &
     & IWEIGHT, JJ, JK, JN, IDGL, IDGUX, IDLON, &
     & IDLUX, IULTMP
INTEGER(KIND=JPIM), PARAMETER :: IOMASTER = 1

REAL(KIND=JPRB) :: ZLAT0, ZLAT1, ZLAT2, ZLON0, ZLON1, ZLON2, ZDUMMY
#ifdef PARKIND1_SINGLE
REAL(KIND=JPRD) :: ZPDAT8(YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRD) :: Z8LAT0, Z8LAT1, Z8LAT2, Z8LON0, Z8LON1, Z8LON2, Z8DUM
REAL(KIND=JPRD), ALLOCATABLE :: ZARR8(:,:)
#endif
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "commjbdat.intfb.h"
#include "edog.intfb.h"

!    ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READJBDAT96',0,ZHOOK_HANDLE)
!    ------------------------------------------------------------------

!  1. Read raw data

!  1.1 Read GSA files for STABAL
!      (later we would like to introduce the domain parameters control)

WRITE(NULOUT,*) '1. READING STABAL96 GSA COVARIANCES'
!         GSA file header
IULTMP = RESERVE_LUN()
OPEN(IULTMP,FILE=CDFILE,FORM='unformatted')
READ(IULTMP) CLID
WRITE(NULOUT,*) 'GSA ID=',CLID
IF(CLID/='ALADIN98') CALL ABOR1('Bad ID in GSA file')
READ(IULTMP) CLCOM
WRITE(NULOUT,*) ' Description : ',CLCOM
READ(IULTMP) IORIG,IDATE,ITIME,INBSET
WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,' Time=',ITIME

!         GSA set 0 header : model geometry definition (LAM case !)
READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2

IF (ITYPMAT/=0) CALL ABOR1('No model geometry description')
IF ((IDIM1/=1).OR.(IDIM2/=13).OR.(IPAR1/=50).OR.(IPAR2/=0)&
     & .OR.(ITYPDI1/=0).OR.(ITYPDI2/=0)) CALL ABOR1 &
     & ('Nonexpected parameters for model geometry description')  

READ(IULTMP)
READ(IULTMP)

#ifdef PARKIND1_SINGLE
READ(IULTMP) Z8LON1,Z8LAT1,Z8LON2,Z8LAT2,Z8LON0,Z8LAT0,&
     & IDGL,IDLON,IDGUX,IDLUX,KISMAX,KMSMAX,KFLEVG,ICHKWD
ZLON1 = Z8LON1
ZLAT1 = Z8LAT1
ZLON2 = Z8LON2
ZLAT2 = Z8LAT2
ZLON0 = Z8LON0
ZLAT0 = Z8LAT0
#else
READ(IULTMP) ZLON1,ZLAT1,ZLON2,ZLAT2,ZLON0,ZLAT0,&
     & IDGL,IDLON,IDGUX,IDLUX,KSMAX,KMSMAX,KFLEVG,&
     & ICHKWD  
#endif
IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')

!  1.0 Allocate raw data arrays

!! optional last argument= .false. in edog so that there is no abort
!! if model resolution ~= B stat resolution.
CALL EDOG(YDGEOMETRY,ZLON0,ZLAT0,ZLON1,ZLAT1,ZLON2,ZLAT2,&
     & IDGL,IDLON,IDGUX,IDLUX,KSMAX,KMSMAX,KFLEVG,.FALSE.)  

ALLOCATE(PFCOVTPS(KFLEVG+1,KFLEVG+1,0:KSMAX))
ALLOCATE(PFCOVQ(KFLEVG,KFLEVG,0:KSMAX))
ALLOCATE(PFCOVD(KFLEVG,KFLEVG,0:KSMAX))
ALLOCATE(PFCOVP(KFLEVG,KFLEVG,0:KSMAX))
ALLOCATE(ZPDAT(KFLEVG+1))
ALLOCATE(ZDUM(KFLEVG,KFLEVG,KSMAX))

!  check model geometry description
!    (LELAM case, adapted for VPP files only, for CRAY files will not work !!!)

!!only 1 proc reads the stats 

IF (MYPROC==IOMASTER) THEN
   CALL GSTATS(1705,0)

   !         GSA set 1 header : vertical level definition
   READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   IF ((IDIM1/=IDIM2).OR.(IPAR1/=IPAR2)&
        & .OR.(ITYPDI1/=ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')  
   WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
   IF(IDIM1<=0) CALL ABOR1(' Bad matrix dimensions')
   IF(IDIM1/=KFLEVG) CALL ABOR1('code/data dim mismatch')
   READ(IULTMP)
   READ(IULTMP)
   IF(ITYPDI1/=1) CALL ABOR1('Matrix not on pressure levels')
   IF(IPAR1/=4) CALL ABOR1('Not vorticity in GSA set 1')

   !          GSA set 1: reading vorticity covariance matrices
<<<<<<< HEAD
#ifdef PARKIND1_SINGLE
   ALLOCATE(ZARR8(KFLEVG+1,KFLEVG+1))
#endif
   DO JN=0,ITRUNC
#ifdef PARKIND1_SINGLE
      READ(IULTMP) Z8DUM
      READ(IULTMP) ((ZARR8(JJ,JK),JJ=1,KFLEVG),JK=1,KFLEVG),ICHKWD
      PFCOVP(1:KFLEVG,1:KFLEVG,JN) = ZARR8(1:KFLEVG,1:KFLEVG)
#else
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((PFCOVP(JJ,JK,JN),JJ=1,YDGEOMETRY%YRDIMV%NFLEVG),JK=1,YDGEOMETRY%YRDIMV%NFLEVG),ICHKWD
#endif
=======
   DO JN=0,KSMAX
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((PFCOVP(JJ,JK,JN),JJ=1,KFLEVG),JK=1,KFLEVG),ICHKWD
>>>>>>> mf-CY46T1_bf.02
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 1')
   ENDDO

   !         GSA set 2 : expecting unbalanced div
   READ(IULTMP)
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   IF(IPAR1/=12) CALL ABOR1('Not unbal div in GSA set 2')
   READ(IULTMP)
   READ(IULTMP)
<<<<<<< HEAD
   DO JN=0,ITRUNC
#ifdef PARKIND1_SINGLE
      READ(IULTMP) Z8DUM
      READ(IULTMP) ((ZARR8(JJ,JK),JJ=1,KFLEVG),JK=1,KFLEVG),ICHKWD
      PFCOVD(1:KFLEVG,1:KFLEVG,JN) = ZARR8(1:KFLEVG,1:KFLEVG)
#else
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((PFCOVD(JJ,JK,JN),JJ=1,YDGEOMETRY%YRDIMV%NFLEVG),JK=1,YDGEOMETRY%YRDIMV%NFLEVG),ICHKWD
#endif
=======
   DO JN=0,KSMAX
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((PFCOVD(JJ,JK,JN),JJ=1,KFLEVG),JK=1,KFLEVG),ICHKWD
>>>>>>> mf-CY46T1_bf.02
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO

   !         GSA set 3 : expecting unbalanced T,lnps with level def
   READ(IULTMP)
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   IF(IPAR1/=14) CALL ABOR1('Not unbal T,lnps in GSA set 3')
<<<<<<< HEAD
   IF(IDIM1/=YDGEOMETRY%YRDIMV%NFLEVG+1) CALL ABOR1('code/data dim mismatch')
#ifdef PARKIND1_SINGLE
   READ(IULTMP) (ZPDAT8(JJ),JJ=1,IDIM1)
   ZPDAT(1:IDIM1) = ZPDAT8(1:IDIM1)
#else
=======
   IF(IDIM1/=KFLEVG+1) CALL ABOR1('code/data dim mismatch')
>>>>>>> mf-CY46T1_bf.02
   READ(IULTMP) (ZPDAT(JJ),JJ=1,IDIM1)
#endif
   READ(IULTMP)
   IF(PRESENT(KPRT) .AND. KPRT>=1) WRITE(NULOUT,*) ' Matrix input p-levs=',ZPDAT(:)
<<<<<<< HEAD
   DO JN=0,ITRUNC
#ifdef PARKIND1_SINGLE
      READ(IULTMP) Z8DUM
      READ(IULTMP) ((ZARR8(JJ,JK),JJ=1,KFLEVG+1),JK=1,KFLEVG+1),ICHKWD
      PFCOVTPS(1:KFLEVG+1,1:KFLEVG+1,JN) = ZARR8(1:KFLEVG+1,1:KFLEVG+1)
#else
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((PFCOVTPS(JJ,JK,JN),JJ=1,YDGEOMETRY%YRDIMV%NFLEVG+1),JK=1,YDGEOMETRY%YRDIMV%NFLEVG+1),ICHKWD
#endif
=======
   DO JN=0,KSMAX
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((PFCOVTPS(JJ,JK,JN),JJ=1,KFLEVG+1),JK=1,KFLEVG+1),ICHKWD
>>>>>>> mf-CY46T1_bf.02
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO

   !         GSA set 4 : expecting unbalanced q
   READ(IULTMP)
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   IF(IPAR1/=17) CALL ABOR1('Not unbal q in GSA set 4')
   READ(IULTMP)
   READ(IULTMP)
<<<<<<< HEAD
   DO JN=0,ITRUNC
#ifdef PARKIND1_SINGLE
      READ(IULTMP) Z8DUM
      READ(IULTMP) ((ZARR8(JJ,JK),JJ=1,KFLEVG),JK=1,KFLEVG),ICHKWD
      PFCOVQ(1:KFLEVG,1:KFLEVG,JN) = ZARR8(1:KFLEVG,1:KFLEVG)
#else
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((PFCOVQ(JJ,JK,JN),JJ=1,YDGEOMETRY%YRDIMV%NFLEVG),JK=1,YDGEOMETRY%YRDIMV%NFLEVG),ICHKWD
#endif
=======
   DO JN=0,KSMAX
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((PFCOVQ(JJ,JK,JN),JJ=1,KFLEVG),JK=1,KFLEVG),ICHKWD
>>>>>>> mf-CY46T1_bf.02
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO
   CLOSE(IULTMP)
   CALL FREE_LUN(IULTMP)
   CALL GSTATS(1705,1)
#ifdef PARKIND1_SINGLE
   DEALLOCATE(ZARR8)
#endif
ENDIF
IF (MYPROC/=IOMASTER) THEN 
  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)
ENDIF

IF (NPROC > 1) THEN  
   CALL COMMJBDAT(CLJBTYPE,KFLEVG,KSMAX,ZPDAT,&
        & PFCOVTPS,PFCOVQ,PFCOVD,PFCOVP,ZDUM,YD_JB_STRUCT)  
ENDIF

DEALLOCATE(ZPDAT)
DEALLOCATE(ZDUM)
!    ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READJBDAT96',1,ZHOOK_HANDLE)
!    ------------------------------------------------------------------

END SUBROUTINE READJBDAT96
