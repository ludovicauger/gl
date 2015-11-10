SUBROUTINE SUEJBDAT96(YDGEOMETRY,CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVD,&
     & PCOVQ,KLEV,KNUMB,YD_JB_STRUCT)  

!**** *SUEJBDAT* - Input data for the background constraint Jb for Aladin

!    Purpose. Read and prepare data for the error covariance model.
!    --------

!    Interface. CALL SUEJBDAT96
!    ----------

!    Implicit arguments : common YOMJG and related files.
!    --------------------

!    Explicit arguments : In : CDJBTYPE = type of setups
!    -------------------- In : KPRT = print level
!                         Out : PCOVx   = covariances for parameter x

!    Method.
!    -------
!    0. Initialize Jb type and general-purpose data.
!    1. Read data from Jbtype-dependent files.
!    2. Checks the geometry correspondance between model setup and files
!       (there is no interpolation!!!) - NOT YET DONE for STABAL96 !!!
!    3. Perform a set of Jbtype-dependent monkey business like :
!          Map covariances onto model spectral representation.
!          Correct (T,Ps) covariances for hydrostati!balance.
!    4. Convert (T,Ps) into P covariances, simultaneously computing
!       the P->(T,Ps) operator.

!    Externals: see below.
!    ----------
!                       v
!    Author : G. Gregoric, based on SUJBCOV and SUNSFCE
!    --------
!     97-06-16 Original

!    Modifications :
!    ---------------
!     02-03-26  M. Jerczynski: removal of LGSA
!     03-01-22  C. Fischer: implement LCORCOSU
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     04-10-07  C.Soci: CY29 cleaning
!     09-sep_2008 B Chapnik introduces case where B stats truncature in file are =/= from working trunc. 
!     T. Montmerle: May 2011      oopsimization
!     B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!    ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,RESERVE_LUN, FREE_LUN
USE YOMMP0   , ONLY : NPROC    ,MYPROC
USE YOMJG    , ONLY : JB_STRUCT ,TYPE_JB_STRUCT  ! LCORCOSU ,NJBVERB, NSMAX_JB, NMSMAX_JB



!    ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
CHARACTER(LEN=10) ,INTENT(IN)    :: CDJBTYPE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPRT 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOVP(KLEV,KLEV,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOVD(KLEV,KLEV,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOVQ(KLEV,KLEV,0:KNUMB-1) 

!    ------------------------------------------------------------------

!  file-specific data
REAL(KIND=JPRB) :: ZPDAT(YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB),ALLOCATABLE :: ZFCOVTPS(:,:,:) , ZFCOVQ(:,:,:),&
     & ZFCOVP  (:,:,:) , ZFCOVD(:,:,:)  
REAL(KIND=JPRB) :: ZDUM(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)

!  GSA file-specific data
CHARACTER :: CLID*10,CLCOM*70

INTEGER(KIND=JPIM) :: ICHKWD, IDATE, IDIM1, IDIM2, ILENDEF, IMN,&
     & INBMAT, INBSET, IORIG, IPAR1, IPAR2, ISETDIST,&
     & ITIME, ITRUNC, ITYPDI1, ITYPDI2, ITYPMAT,&
     & IWEIGHT, JJ, JK, JN, IDGL, IDGUX, IDLON,&
     & IDLUX, IFLEVG, IMSMAX, IISMAX, IOMASTER, IULTMP  

REAL(KIND=JPRB) :: ZLAT0, ZLAT1, ZLAT2, ZLON0, ZLON1, ZLON2, ZDUMMY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "commjbdat.intfb.h"
#include "edog.intfb.h"
#include "suejbcosu.intfb.h"

!    ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBDAT96',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX)
!    ------------------------------------------------------------------

!       0. Describe initialization method

IF((KLEV /= NFLEVG).OR.(KNUMB-1 /= NSMAX))&
     & CALL ABOR1('BAD INTERFACE TO SUEJBDAT96')  
IFLEVG=KLEV

WRITE(NULOUT,*) 'SUEJBDAT: Jb data is initialized as follows:'
IF (CDJBTYPE=='STABAL96') THEN  !  only the 'STABAL96' option is implemented
   WRITE(NULOUT,*) ' covariances implied by statistical balance'
ELSE
   CALL ABOR1('Unknown Jb data config')
ENDIF

!    -----------------------------------------------------------------
IOMASTER=1


!  1. Read raw data

!  1.1 Read GSA files for STABAL
!      (later we would like to introduce the domain parameters control)


WRITE(NULOUT,*) '1.Reading STABAL96 GSA covariances'
!         GSA file header
IULTMP = RESERVE_LUN()
OPEN(IULTMP,FILE='stabal96.cv',FORM='unformatted')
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
     & .OR.(ITYPDI1/=0).OR.(ITYPDI2/=0)) CALL ABOR1&
     & ('Nonexpected parameters for model geometry description')  

READ(IULTMP)
READ(IULTMP)

READ(IULTMP) ZLON1,ZLAT1,ZLON2,ZLAT2,ZLON0,ZLAT0,&
     & IDGL,IDLON,IDGUX,IDLUX,IISMAX,IMSMAX,IFLEVG,&
     & ICHKWD  
IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
!  1.0 Allocate raw data arrays


IF (IISMAX /= JB_STRUCT%CONFIG%NSMAX_JB) CALL ABOR1 ('NSMAX_JB not the same&
     &in stabal.bal and stabal.cv')
IF (IMSMAX /= JB_STRUCT%CONFIG%NMSMAX_JB) CALL ABOR1 ('NMSMAX_JB not the same&
     &in stabal.bal and stabal.cv')

!! optional last argument= .false. in edog so that there is no abort
!! if model resolution ~= B stat resolution.
CALL EDOG(YDGEOMETRY,ZLON0,ZLAT0,ZLON1,ZLAT1,ZLON2,ZLAT2,&
     & IDGL,IDLON,IDGUX,IDLUX,IISMAX,IMSMAX,IFLEVG,.FALSE.)  

ITRUNC=IISMAX

ALLOCATE(ZFCOVTPS(NFLEVG+1,NFLEVG+1,0:ITRUNC))
ALLOCATE(ZFCOVQ(NFLEVG,NFLEVG,0:ITRUNC))
ALLOCATE(ZFCOVD (NFLEVG,NFLEVG,0:ITRUNC))
ALLOCATE(ZFCOVP (NFLEVG,NFLEVG,0:ITRUNC))


!  check model geometry description
!    (LELAM case, adapted for VPP files only, for CRAY files will not work !!!)

!! optional arg. .false. so that there is no abort &
!! if model resolution ~= B stat resolution.
CALL EDOG(YDGEOMETRY,ZLON0,ZLAT0,ZLON1,ZLAT1,ZLON2,ZLAT2,&
     & IDGL,IDLON,IDGUX,IDLUX,IISMAX,IMSMAX,IFLEVG,.FALSE.) 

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
   IF(IDIM1/=NFLEVG) CALL ABOR1('code/data dim mismatch')
   READ(IULTMP)
   READ(IULTMP)
   IF(ITYPDI1/=1) CALL ABOR1('Matrix not on pressure levels')
   IF(IPAR1/=4) CALL ABOR1('Not vorticity in GSA set 1')

   !          GSA set 1: reading vorticity covariance matrices

   DO JN=0,ITRUNC
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((ZFCOVP(JJ,JK,JN),JJ=1,NFLEVG),JK=1,NFLEVG),ICHKWD
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 1')
   ENDDO

   !         GSA set 2 : expecting unbalanced div

   READ(IULTMP)
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   IF(IPAR1/=12) CALL ABOR1('Not unbal div in GSA set 2')
   READ(IULTMP)
   READ(IULTMP)
   DO JN=0,ITRUNC
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((ZFCOVD(JJ,JK,JN),JJ=1,NFLEVG),JK=1,NFLEVG),ICHKWD
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO

   !         GSA set 3 : expecting unbalanced T,lnps with level def

   READ(IULTMP)
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   IF(IPAR1/=14) CALL ABOR1('Not unbal T,lnps in GSA set 3')
   IF(IDIM1/=NFLEVG+1) CALL ABOR1('code/data dim mismatch')
   READ(IULTMP) (ZPDAT(JJ),JJ=1,IDIM1)
   READ(IULTMP)
   IF(KPRT>=1) WRITE(NULOUT,*) ' Matrix input p-levs=',ZPDAT(:)
   DO JN=0,ITRUNC
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((ZFCOVTPS(JJ,JK,JN),JJ=1,NFLEVG+1),JK=1,NFLEVG+1),ICHKWD
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO

   !         GSA set 4 : expecting unabalanced q

   READ(IULTMP)
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   IF(IPAR1/=17) CALL ABOR1('Not unbal q in GSA set 4')
   READ(IULTMP)
   READ(IULTMP)
   DO JN=0,ITRUNC
      READ(IULTMP) ZDUMMY
      READ(IULTMP) ((ZFCOVQ(JJ,JK,JN),JJ=1,NFLEVG),JK=1,NFLEVG),ICHKWD
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO
   CLOSE(IULTMP)
   CALL FREE_LUN(IULTMP)
   CALL GSTATS(1705,1)
ENDIF
IF (MYPROC/=IOMASTER) THEN 
  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)
ENDIF

IF (NPROC > 1) THEN
   CALL COMMJBDAT(CDJBTYPE,NFLEVG,ITRUNC,ZPDAT,&
        & ZFCOVTPS,ZFCOVQ,ZFCOVD,ZFCOVP,ZDUM,YD_JB_STRUCT)  
ENDIF


!---------------------------------------------------------------------------

!  2. Vertical interpolation
!  no vertical interpolation
WRITE(NULOUT,*) ' No vertical interpolation of covariances.'
IF (NFLEVG/=IFLEVG) CALL ABOR1(&
     & 'Vertical interpolation of Jb-STABAL is not implemented.')  

! P is vor, D is unbal div, TPS is unbal (T,Lnps), Q is unbal q.

! 3. statistic truncation down to NSMAX

IMN=MIN(NSMAX,ITRUNC)
PCOVP(:,:,0:IMN)  =ZFCOVP(:,:,0:IMN)
PCOVD(:,:,0:IMN)  =ZFCOVD(:,:,0:IMN)
PCOVTPS(:,:,0:IMN)=ZFCOVTPS(:,:,0:IMN)
PCOVQ(:,:,0:IMN)  =ZFCOVQ(:,:,0:IMN)

!  Security : force dummy covariances for vor/div at n=0

PCOVP(:,:,0)=0.0_JPRB
PCOVD(:,:,0)=0.0_JPRB
DO JJ=1,NFLEVG
   PCOVP(JJ,JJ,0)=1.0_JPRB
   PCOVD(JJ,JJ,0)=1.0_JPRB
ENDDO

! here - for Arpege - they reset q correlations above 100hPa to 0 
! nothing done for ALADIN ? (ms)

!------------------------------------------------------------------------

!       5.1  Make covariance matrices compactly supported

IF (JB_STRUCT%CONFIG%LCORCOSU) THEN
   IF((CDJBTYPE=='STABAL96').OR.(CDJBTYPE=='TOTENRGY')) THEN
      CALL SUEJBCOSU(YDGEOMETRY,JB_STRUCT%CONFIG%NJBVERB,PCOVTPS,PCOVP,PCOVD,PCOVQ,&
           & SIZE(PCOVP,1),SIZE(PCOVP,3))  
   ENDIF
ENDIF

IF (ALLOCATED(ZFCOVTPS)) DEALLOCATE(ZFCOVTPS)
IF (ALLOCATED(ZFCOVD)) DEALLOCATE(ZFCOVD)
IF (ALLOCATED(ZFCOVQ)) DEALLOCATE(ZFCOVQ)
IF (ALLOCATED(ZFCOVP)) DEALLOCATE(ZFCOVP)

!    ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEJBDAT96',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBDAT96
