SUBROUTINE READJBBAL(YDGEOMETRY,CDFILE,KSMAX,KMSMAX,KFLEVG,PBFACT,PSDIV,PSTPS,PSHUM)

!**** *READJBBAL* - Read coefficients from stabal.bal file

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL READJBBAL
!     ----------

!     Explicit arguments : 
!     -------------------- 
!        CDFILE       : name of the stabal balance file, in general stabal96.bal
!        KSMAX,KMSMAX : truncations
!        KFLEVG        : vertical dimension
!        PFACT         : 
!        PSDIV         :
!        PSTPS         :
!        PSHUM         :

!     Implicit arguments : 
!     --------------------

!     Method.   
!     -------
!               Split from suejbbal

!     Externals: see below.
!     ----------

!     Author : Yann Michel, CNRM/GMAP
!     --------
!      27th Oct. 2015

!     Modifications :
!     ---------------
!      2nd Feb. 2016: phasing to cy41, then to cy43 (geometry and setup refactoring)
!     ------------------------------------------------------------------
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK      , ONLY : LHOOK,   DR_HOOK
USE YOMLUN       , ONLY : NULOUT   ,RESERVE_LUN, FREE_LUN
USE YOMMP0       , ONLY : NPROC    ,MYPROC
!     ------------------------------------------------------------------
IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
CHARACTER(LEN=*) , INTENT(IN)  :: CDFILE
INTEGER(KIND=JPIM), INTENT(INOUT):: KSMAX
INTEGER(KIND=JPIM), INTENT(INOUT):: KMSMAX
INTEGER(KIND=JPIM), INTENT(INOUT):: KFLEVG
REAL(KIND=JPRB) ,ALLOCATABLE , INTENT(OUT) :: PBFACT(:) 
REAL(KIND=JPRB) ,ALLOCATABLE , INTENT(OUT) :: PSDIV(:,:,:) 
REAL(KIND=JPRB) ,ALLOCATABLE , INTENT(OUT) :: PSTPS(:,:,:) 
REAL(KIND=JPRB) ,ALLOCATABLE , INTENT(OUT) :: PSHUM(:,:,:) 
!     ------------------------------------------------------------------

!        GSA file-specific data
CHARACTER :: CLID*10,CLCOM*70

INTEGER(KIND=JPIM) :: ICHKWD, IDATE, IDIM1, IDIM2, ILENDEF, &
 & INBMAT, INBSET, IORIG, IPAR1, IPAR2, ISETDIST, &
 & ISPEC2, ITIME, ITYPDI1, ITYPDI2, &
 & ITYPMAT, IWEIGHT, JJ, JK, JN, IDGL, IDGUX, &
 & IDLON, IDLUX, IULTMP, III

INTEGER(KIND=JPIM), PARAMETER :: IOMASTER = 1

INTEGER(KIND=JPIM),ALLOCATABLE :: ISIDOR1(:),ISIDOR2(:),ISOREL1(:),ISOREL2(:) 

REAL(KIND=JPRB) :: ZLAT0, ZLAT1, ZLAT2, ZLON0, ZLON1, ZLON2
#ifdef PARKIND1_SINGLE
REAL(KIND=JPRD) :: Z8LAT0, Z8LAT1, Z8LAT2, Z8LON0, Z8LON1, Z8LON2
REAL(KIND=JPRD), ALLOCATABLE :: ZARR8(:,:)
#endif
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
#include "abor1.intfb.h"
#include "edog.intfb.h"
#include "ecommjbbal.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READJBBAL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
!  1. Setup of the statistical balance operator (J.Derber, L.Berre)
!     -----------------------------------------------------------------
WRITE(NULOUT,*) 'READJBBAL:: Read data for statistical balance operator'

!!NO MORE ASSUMED FILE GEOMETRY
!!EVERYTHING IS READ FROM THE STABAL FILE
!!SO LET4S FIRST HAVE A LOOK AT ITS HEADER
!! This is now slightly =/= from what is done in arpege sujbbal
!   1.1 Read STABAL file

!    1.1.1 Read STABAL file, GSA style

!  GSA file header
IULTMP = RESERVE_LUN()
OPEN(IULTMP,FILE=CDFILE,FORM='unformatted')
READ(IULTMP) CLID
WRITE(NULOUT,*) 'GSA ID=',CLID
IF(CLID/='ALADIN98') CALL ABOR1('Bad ID in GSA file')
!   control word 'ALADIN98' introduced by M.Monteiro (check your festat prog.)

READ(IULTMP) CLCOM
WRITE(NULOUT,*) ' Description : ',CLCOM
READ(IULTMP) IORIG,IDATE,ITIME,INBSET
WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,ITIME

!  GSA set 0 header : model geometry definition (LAM case !)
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
     & IDGL,IDLON,IDGUX,IDLUX,KISMAX,KMSMAX,IFLEVG,ICHKWD
ZLON1 = Z8LON1
ZLAT1 = Z8LAT1
ZLON2 = Z8LON2
ZLAT2 = Z8LAT2
ZLON0 = Z8LON0
ZLAT0 = Z8LAT0
#else
READ(IULTMP) ZLON1,ZLAT1,ZLON2,ZLAT2,ZLON0,ZLAT0,&
<<<<<<< HEAD
     & IDGL,IDLON,IDGUX,IDLUX,KISMAX,KMSMAX,IFLEVG,ICHKWD  
#endif
=======
     & IDGL,IDLON,IDGUX,IDLUX,KSMAX,KMSMAX,KFLEVG,ICHKWD  
>>>>>>> mf-CY46T1_bf.02
IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')

!  check model geometry description
!  (LELAM case, adapted for some files only, check your festat prog. !)
!!optional last argument set to false so that we won't abort if stabal
!! truncature ~= guess truncature
CALL EDOG(YDGEOMETRY,ZLON0,ZLAT0,ZLON1,ZLAT1,ZLON2,ZLAT2,&
     & IDGL,IDLON,IDGUX,IDLUX,KSMAX,KMSMAX,KFLEVG,.FALSE.)  

! number of coefficients in the ellipse for KSMAX,KMSMAX.
ALLOCATE(ISOREL2(0:KSMAX))
ALLOCATE(ISIDOR2(0:KMSMAX))
ISOREL2(:)=0
ISIDOR2(:)=0
CALL ELLIPS(KSMAX,KMSMAX,ISIDOR2,ISOREL2) !! large trunc
ISPEC2=0
DO III=0,KMSMAX
   ISPEC2=ISPEC2+4*(ISIDOR2(III)+1)
ENDDO
DEALLOCATE(ISOREL2)
DEALLOCATE(ISIDOR2)

WRITE(NULOUT,*) 'FILE GEOMETRY : NSMAX=',KSMAX,' NFLEV=',KFLEVG,' NSPECG2=',ISPEC2

! Allocate 
ALLOCATE(PSDIV(KFLEVG,KFLEVG,0:KSMAX))
ALLOCATE(PSTPS(KFLEVG+1,2*KFLEVG,0:KSMAX))
ALLOCATE(PSHUM(KFLEVG,3*KFLEVG+1,0:KSMAX))
ALLOCATE(PBFACT(ISPEC2))

WRITE(NULOUT,9990) 'PSTPS   ',SIZE(PSTPS),SHAPE(PSTPS)
WRITE(NULOUT,9990) 'PSDIV   ',SIZE(PSDIV),SHAPE(PSDIV)
WRITE(NULOUT,9990) 'PSHUM   ',SIZE(PSHUM),SHAPE(PSHUM)
WRITE(NULOUT,9990) 'PBFACT  ',SIZE(PBFACT),SHAPE(PBFACT)
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (MYPROC==IOMASTER) THEN
   CALL GSTATS(1706,0)

   !  GSA set 1 : header and (fact) coefficients
   WRITE(NULOUT,*) ' reading GSA set 1'
   READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   READ(IULTMP)
   READ(IULTMP)
   IF(ITYPMAT/=4) CALL ABOR1('Not horiz balance in GSA set 1')
   IF(IDIM2/=ISPEC2) CALL ABOR1('Bad resolution in GSA set 1')
   READ(IULTMP)
#ifdef PARKIND1_SINGLE
   ALLOCATE(ZARR8(ISPEC2,1))
   READ(IULTMP) (ZARR8(JJ,1),JJ=1,ISPEC2),ICHKWD
   PBFACT(1:ISPEC2) = ZARR8(1:ISPEC2,1)
   DEALLOCATE(ZARR8)
#else
   READ(IULTMP) (PBFACT(JJ),JJ=1,ISPEC2),ICHKWD
#endif
   IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')

   !  GSA set 2 : SDIV matrices
   WRITE(NULOUT,*) ' reading GSA set 2'
   READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   READ(IULTMP)
   READ(IULTMP)
   IF(ITYPMAT/=5) CALL ABOR1('Not vert balance in GSA set 2')
   IF((IDIM1/=KFLEVG).OR.(IDIM2/=KFLEVG))&
        & CALL ABOR1('Bad vertical resolution in GSA set 2')  
   IF((IPAR1/=11).OR.(IPAR2/=15))&
<<<<<<< HEAD
        & CALL ABOR1('Not Pb->divb operator in GSA set 2')
#ifdef PARKIND1_SINGLE
   ALLOCATE(ZARR8(KFLEV+1,KFLEV+1))
#endif
   DO JN=0,ITRUNC
      READ(IULTMP)
#ifdef PARKIND1_SINGLE
      READ(IULTMP) ((ZARR8(JJ,JK),JK=1,KFLEV),JJ=1,KFLEV),ICHKWD
      PSDIV(1:KFLEV,1:KFLEV,JN) = ZARR8(1:KFLEV,1:KFLEV)
#else
      READ(IULTMP) ((PSDIV(JJ,JK,JN),JK=1,KFLEV),JJ=1,KFLEV),ICHKWD
#endif
=======
        & CALL ABOR1('Not Pb->divb operator in GSA set 2')  
   DO JN=0,KSMAX
      READ(IULTMP)
      READ(IULTMP) ((PSDIV(JJ,JK,JN),JK=1,KFLEVG),JJ=1,KFLEVG),ICHKWD
>>>>>>> mf-CY46T1_bf.02
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO

   !  GSA set 3 : STPS/Pb matrices
   WRITE(NULOUT,*) ' reading GSA set 3'
   READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   READ(IULTMP)
   READ(IULTMP)
   IF((IPAR1/=13).OR.(IPAR2/=15))&
<<<<<<< HEAD
        & CALL ABOR1('Not Pb->Tpsb operator in GSA set 3')
   DO JN=0,ITRUNC
      READ(IULTMP)
#ifdef PARKIND1_SINGLE
      READ(IULTMP) ((ZARR8(JJ,JK),JK=1,KFLEV),JJ=1,KFLEV+1),ICHKWD
      PSTPS(1:KFLEV+1,1:KFLEV,JN) = ZARR8(1:KFLEV+1,1:KFLEV)
#else
      READ(IULTMP) ((PSTPS(JJ,JK,JN),JK=1,KFLEV),JJ=1,KFLEV+1),ICHKWD
#endif
=======
        & CALL ABOR1('Not Pb->Tpsb operator in GSA set 3')  
   DO JN=0,KSMAX
      READ(IULTMP)
      READ(IULTMP) ((PSTPS(JJ,JK,JN),JK=1,KFLEVG),JJ=1,KFLEVG+1),ICHKWD
>>>>>>> mf-CY46T1_bf.02
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO

   !  GSA set 4 : STPS/divu matrices
   WRITE(NULOUT,*) ' reading GSA set 4'
   READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   READ(IULTMP)
   READ(IULTMP)
   IF((IPAR1/=13).OR.(IPAR2/=12))&
        & CALL ABOR1('Not divu->Tpsb operator in GSA set 4')  
   DO JN=0,KSMAX
      READ(IULTMP)
<<<<<<< HEAD
#ifdef PARKIND1_SINGLE
      READ(IULTMP) ((ZARR8(JJ,JK),JK=1,KFLEV),JJ=1,KFLEV+1),ICHKWD
      PSTPS(1:KFLEV+1,KFLEV+1:2*KFLEV,JN) = ZARR8(1:KFLEV+1,1:KFLEV)
#else
      READ(IULTMP) ((PSTPS(JJ,KFLEV+JK,JN),JK=1,KFLEV),JJ=1,KFLEV+1),ICHKWD
#endif
=======
      READ(IULTMP) ((PSTPS(JJ,KFLEVG+JK,JN),JK=1,KFLEVG),JJ=1,KFLEVG+1),ICHKWD
>>>>>>> mf-CY46T1_bf.02
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO

   !  GSA set 5 : SHUM/Pb matrices
   WRITE(NULOUT,*) ' reading GSA set 5 '
   READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   READ(IULTMP)
   READ(IULTMP)
   IF((IPAR1/=16).OR.(IPAR2/=15))&
        & CALL ABOR1('Not Pb->qb operator in GSA set 5')  
   DO JN=0,KSMAX
      READ(IULTMP)
<<<<<<< HEAD
#ifdef PARKIND1_SINGLE
      READ(IULTMP) ((ZARR8(JJ,JK),JK=1,KFLEV),JJ=1,KFLEV),ICHKWD
      PSHUM(1:KFLEV,1:KFLEV,JN) = ZARR8(1:KFLEV,1:KFLEV)
#else
      READ(IULTMP) ((PSHUM(JJ,JK,JN),JK=1,KFLEV),JJ=1,KFLEV),ICHKWD
#endif
=======
      READ(IULTMP) ((PSHUM(JJ,JK,JN),JK=1,KFLEVG),JJ=1,KFLEVG),ICHKWD
>>>>>>> mf-CY46T1_bf.02
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO

   !  GSA set 6 : SHUM/divu matrices
   WRITE(NULOUT,*) ' reading GSA set 6 '
   READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   READ(IULTMP)
   READ(IULTMP)
   IF((IPAR1/=16).OR.(IPAR2/=12))&
        & CALL ABOR1('Not divu->qb operator in GSA set 6')  
   DO JN=0,KSMAX
      READ(IULTMP)
<<<<<<< HEAD
#ifdef PARKIND1_SINGLE
      READ(IULTMP) ((ZARR8(JJ,JK),JK=1,KFLEV),JJ=1,KFLEV),ICHKWD
      PSHUM(1:KFLEV,KFLEV+1:2*KFLEV,JN) = ZARR8(1:KFLEV,1:KFLEV)
#else
      READ(IULTMP) ((PSHUM(JJ,JK+KFLEV,JN),JK=1,KFLEV),JJ=1,KFLEV),ICHKWD
#endif
=======
      READ(IULTMP) ((PSHUM(JJ,JK+KFLEVG,JN),JK=1,KFLEVG),JJ=1,KFLEVG),ICHKWD
>>>>>>> mf-CY46T1_bf.02
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO

   !  GSA set 7 : SHUM/Tpsu matrices
   WRITE(NULOUT,*) ' reading GSA set 7 '
   READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
   READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
   READ(IULTMP)
   READ(IULTMP)
   IF((IPAR1/=16).OR.(IPAR2/=14))&
        & CALL ABOR1('Not Tpsu->qb operator in GSA set 7')  
   DO JN=0,KSMAX
      READ(IULTMP)
<<<<<<< HEAD
#ifdef PARKIND1_SINGLE
      READ(IULTMP) ((ZARR8(JJ,JK),JK=1,KFLEV+1),JJ=1,KFLEV),ICHKWD
      PSHUM(1:KFLEV,2*KFLEV+1:3*KFLEV+1,JN) = ZARR8(1:KFLEV,1:KFLEV+1)
#else
      READ(IULTMP) ((PSHUM(JJ,JK+2*KFLEV,JN)&
           & ,JK=1,KFLEV+1),JJ=1,KFLEV),ICHKWD  
#endif
=======
      READ(IULTMP) ((PSHUM(JJ,JK+2*KFLEVG,JN)&
           & ,JK=1,KFLEVG+1),JJ=1,KFLEVG),ICHKWD  
>>>>>>> mf-CY46T1_bf.02
      IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
   ENDDO
   CLOSE(IULTMP)
   CALL FREE_LUN(IULTMP)
   CALL GSTATS(1706,1)

#ifdef PARKIND1_SINGLE
   DEALLOCATE(ZARR8)
#endif
ENDIF

IF (MYPROC/=IOMASTER) THEN
   CLOSE(IULTMP)
   CALL FREE_LUN(IULTMP)
ENDIF

!  2. Distribute to other processors
!     -----------------------------------------------------------------

IF (NPROC>1) THEN
   CALL ECOMMJBBAL(KFLEVG,KSMAX,ISPEC2,PBFACT,PSDIV,PSTPS,PSHUM)
ENDIF
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READJBBAL',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE READJBBAL
