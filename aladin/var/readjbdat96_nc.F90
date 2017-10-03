SUBROUTINE READJBDAT96_NC(YDGEOMETRY,YD_JB_STRUCT,CDFILE,KSMAX,KMSMAX,KFLEVG,PFCOVTPS,PFCOVP,PFCOVD,PFCOVQ,KPRT)

!**** *READJBDAT* - Input data for the background constraint Jb for Aladin

!    Purpose. Read and prepare data for the error covariance model.
!    --------

!    Interface. CALL READJBDAT96_NC
!    ----------

!    Implicit arguments : 
!    --------------------

!    Explicit arguments : 
!    -------------------- 
!                         

!    Method.
!    -------
!    1. Read data from Jbtype-dependent files. From readjbdat96.

!    Externals: see below.
!    ----------

!    Author : Y. Michel, CNRM/GMAP
!    --------
!      25th Aug. 2017

!    Modifications :
!    ---------------
!    ------------------------------------------------------------------
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPROC, MYPROC
USE NETCDF
USE YOMJG    , ONLY : TYPE_JB_STRUCT
!    ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)       :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT
CHARACTER(LEN=*) ,INTENT(IN)    :: CDFILE ! stabal96.cv
INTEGER(KIND=JPIM), INTENT(INOUT)           :: KSMAX
INTEGER(KIND=JPIM), INTENT(INOUT)           :: KMSMAX
INTEGER(KIND=JPIM), INTENT(INOUT)           :: KFLEVG
! note: order of args as in suejbdat96
REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT)   :: PFCOVTPS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT)   :: PFCOVP(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT)   :: PFCOVD(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT)   :: PFCOVQ(:,:,:)
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL     :: KPRT ! print level
!    ------------------------------------------------------------------
!  Dummy data for use of Jb communication routine
REAL(KIND=JPRB),ALLOCATABLE :: ZPDAT(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZDUM(:,:,:)

!  GSA file-specific data
CHARACTER :: CLID*10,CLCOM*70
CHARACTER(LEN=10), PARAMETER :: CDJBTYPE='STABAL96'

INTEGER(KIND=JPIM) :: IORIG, IDGL, IDGUX, IDLON, IDLUX, KFLEVGP1
INTEGER(KIND=JPIM) :: NCID
INTEGER(KIND=JPIM) :: NFLEV_ID
INTEGER(KIND=JPIM) :: VOR_ID,DIVU_ID,TPSU_ID,QU_ID
  
INTEGER(KIND=JPIM), PARAMETER :: IOMASTER = 1

REAL(KIND=JPRB) :: ZLAT0, ZLAT1, ZLAT2, ZLON0, ZLON1, ZLON2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    ------------------------------------------------------------------
#include "abor1.intfb.h"
#include "commjbdat.intfb.h"
#include "edog.intfb.h"
#include "ncerr.intfb.h"
!    ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READJBDAT96_NC',0,ZHOOK_HANDLE)
!    ------------------------------------------------------------------

!  1. Read raw data
!  1.1 Open GSA file for STABAL
WRITE(NULOUT,*) '1. Reading STABAL96 GSA covariances'
CALL NCERR(NF90_OPEN(TRIM(CDFILE),NF90_NOWRITE,NCID))

!  GSA file header
CALL NCERR(nf90_get_att(NCID,nf90_global,'ID',CLID))
WRITE(NULOUT,*) 'GSA ID=',CLID
IF(CLID/='ALADIN98') CALL ABOR1('Bad ID in GSA file')
CALL NCERR(nf90_get_att(NCID,nf90_global,'COMMENT',CLCOM))
WRITE(NULOUT,*) ' Description : ',CLCOM
!* check netcdf to see how date is encoded ? (not done)
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'WMO_CENTRE',IORIG))
WRITE(NULOUT,*) ' Center=',IORIG

!       GSA set 1 header : model geometry definition (LAM case !)
!       --------------------------------------------------
!* geometry : reals (coordinates)
!       --------------------------------------------------
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELON1',ZLON1))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELON2',ZLON2))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELON0',ZLON0))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELAT1',ZLAT1))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELAT2',ZLAT2))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELAT0',ZLAT0))
!* geometry : integers (grid dimensions)
!       --------------------------------------------------
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NDGL',IDGL))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NDLON',IDLON))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NDGUX',IDGUX))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NDLUX',IDLUX))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NSMAX',KSMAX))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NMSMAX',KMSMAX))

!       Get dimensions : ID then size
!       --------------------------------------------------
CALL NCERR(NF90_INQ_DIMID(NCID,'NFLEV',NFLEV_ID))
CALL NCERR(NF90_INQUIRE_DIMENSION(NCID,NFLEV_ID,LEN=KFLEVG))

!  1.0 Allocate raw data arrays
!! optional last argument= .false. in edog so that there is no abort
!! if model resolution ~= B stat resolution.
CALL EDOG(YDGEOMETRY,ZLON0,ZLAT0,ZLON1,ZLAT1,ZLON2,ZLAT2,&
     & IDGL,IDLON,IDGUX,IDLUX,KSMAX,KMSMAX,KFLEVG,.FALSE.)
KFLEVGP1=KFLEVG+1

!       Allocate
!       --------------------------------------------------
ALLOCATE(PFCOVTPS(KFLEVGP1,KFLEVGP1,0:KSMAX))
ALLOCATE(PFCOVQ(KFLEVG,KFLEVG,0:KSMAX))
ALLOCATE(PFCOVD(KFLEVG,KFLEVG,0:KSMAX))
ALLOCATE(PFCOVP(KFLEVG,KFLEVG,0:KSMAX))
ALLOCATE(ZPDAT(KFLEVGP1))
ALLOCATE(ZDUM(KFLEVG,KFLEVG,0:KSMAX))

IF (MYPROC==IOMASTER) THEN
   CALL GSTATS(1705,0)
 
   !          GSA set 1: reading vorticity covariance matrices
   CALL NCERR(NF90_INQ_VARID(NCID,'VOR_VERTCOV',VOR_ID))
   CALL NCERR(NF90_GET_VAR(NCID,VOR_ID,PFCOVP(1:KFLEVG,1:KFLEVG,0:KSMAX)))

   !         GSA set 2 : expecting unbalanced div
   CALL NCERR(NF90_INQ_VARID(NCID,'DIVU_VERTCOV',DIVU_ID))
   CALL NCERR(NF90_GET_VAR(NCID,DIVU_ID,PFCOVD(1:KFLEVG,1:KFLEVG,0:KSMAX)))

   !         GSA set 3 : expecting unbalanced T,lnps
   CALL NCERR(NF90_INQ_VARID(NCID,'TPSU_VERTCOV',TPSU_ID))
   CALL NCERR(NF90_GET_VAR(NCID,TPSU_ID,PFCOVTPS(1:KFLEVGP1,1:KFLEVGP1,0:KSMAX)))
   
   !         GSA set 4 : expecting unbalanced q
   CALL NCERR(NF90_INQ_VARID(NCID,'QU_VERTCOV',QU_ID))
   CALL NCERR(NF90_GET_VAR(NCID,QU_ID,PFCOVQ(1:KFLEVG,1:KFLEVG,0:KSMAX)))
   
   CALL GSTATS(1705,1)
ENDIF

!                  Close
!       --------------------------------------------------
CALL NCERR(NF90_CLOSE(NCID))

!  2. Distribute to other processors
!     -----------------------------------------------------------------
IF (NPROC > 1) THEN
   CALL COMMJBDAT(CDJBTYPE,KFLEVG,KSMAX,ZPDAT,&
        & PFCOVTPS,PFCOVQ,PFCOVD,PFCOVP,ZDUM,YD_JB_STRUCT)
ENDIF

DEALLOCATE(ZPDAT)
DEALLOCATE(ZDUM)
!    ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READJBDAT96_NC',1,ZHOOK_HANDLE)
!    ------------------------------------------------------------------

END SUBROUTINE READJBDAT96_NC
