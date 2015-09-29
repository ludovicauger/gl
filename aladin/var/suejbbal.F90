SUBROUTINE SUEJBBAL(YDGEOMETRY,CDJBTYPE,YD_JB_STRUCT)

!**** *SUEJBBAL* - Prepare balance specifications for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUEJBBAL
!     ----------

!     Explicit arguments : In : CDJBTYPE = config string for Jb
!     -------------------- 

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------

!     Externals: see below.
!     ----------

!     Author : Andras Horanyi *CNRM/GMAP/EXT*
!     --------
!      97-11-21 ORIGINAL

!     Modifications :
!     ---------------
!      02-03-26 M. Jerczynski : removal of LGSA
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R.El Ouaraini 18-Feb-2004 Beta-plane balance for Aladin
!      C.Soci        07-Oct-2004 CY29 cleaning 
!      B.Chapnik     20-aug-2008 truncate statistics for minim in reduced space.
!      K. Yessad (Aug 2009): cleaning
!      A. Bogatchev (Sep 2010) : cleaning KPRT
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMJG, ONLY : TYPE_JB_STRUCT
                               ! LJBBALBETA, NSMAX_JB, NMSMAX_JB
USE YOMLUN   ,ONLY : NULOUT   ,RESERVE_LUN, FREE_LUN
USE YOMLAP   ,ONLY : YRLAP 
USE YOMMP0   ,ONLY : NPROC    ,MYPROC
USE YEMLAP   ,ONLY : YRLEP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
CHARACTER(LEN=10) ,INTENT(IN)    :: CDJBTYPE 
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

!     ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZSTPS(:,:,:),ZSDIV(:,:,:),ZSHUM(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZBFACT(:),ZIBFACT(:)
!        GSA file-specific data
CHARACTER :: CLID*10,CLCOM*70

INTEGER(KIND=JPIM) :: ICHKWD, IDATE, IDIM1, IDIM2, IFLEV, ILENDEF,&
 & INBMAT, INBSET, IORIG, IPAR1, IPAR2, ISETDIST,&
 & ISPEC2, ITIME, ITRUNC, ITYPDI1, ITYPDI2,&
 & ITYPMAT, IWEIGHT, JJ, JK, JN, IDGL, IDGUX,&
 & IDLON, IDLUX, IFLEVG, IMSMAX, IISMAX,&
 & IOMASTER, INMLOC, INMG, JMLOC, IM, IULTMP 
INTEGER(KIND=JPIM) :: ICONT1,ICONT2,ISTOP1,ISTOP2,III
INTEGER(KIND=JPIM),ALLOCATABLE :: ISIDOR1(:),ISIDOR2(:),ISOREL1(:),ISOREL2(:) 

REAL(KIND=JPRB) :: ZLAT0, ZLAT1, ZLAT2, ZLON0, ZLON1, ZLON2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "ecommjbbal.intfb.h"
#include "suejbbalbeta.intfb.h"
#include "edog.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBBAL',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NUMP=>YDGEOMETRY%YRDIM%NUMP, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, NSPEC2G=>YDGEOMETRY%YRDIM%NSPEC2G)
!     -----------------------------------------------------------------

!        0. Preliminary printouts

WRITE(NULOUT,*) 'SUEJBBAL: Jb balance, config=',CDJBTYPE
IF(CDJBTYPE=='STABAL96') THEN
  WRITE(NULOUT,*) ' Statistical linear balance (BALSTAT)'
ELSE
  CALL ABOR1('Unknown Jb balance config')
ENDIF
!-----------------------------------------------------------------------

!  1. Setup of the statistical balance operator (J.Derber, L.Berre)

IOMASTER = 1
WRITE(NULOUT,*) 'Read data for statistical balance operator'


!!NO MORE ASSUMED FILE GEOMETRY
!!EVERYTHING IS READ FROM THE STABAL FILE
!!SO LET4S FIRST HAVE A LOOK AT ITS HEADER
!! This is now slightly =/= from what is done in arpege sujbbal
!   1.1 Read STABAL file



!    1.1.1 Read STABAL file, GSA style

!  GSA file header
  IULTMP = RESERVE_LUN()
  OPEN(IULTMP,FILE='stabal96.bal',FORM='unformatted')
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
   & .OR.(ITYPDI1/=0).OR.(ITYPDI2/=0)) CALL ABOR1&
   & ('Nonexpected parameters for model geometry description')  

  READ(IULTMP)
  READ(IULTMP)

  READ(IULTMP) ZLON1,ZLAT1,ZLON2,ZLAT2,ZLON0,ZLAT0,&
   & IDGL,IDLON,IDGUX,IDLUX,IISMAX,IMSMAX,IFLEVG,ICHKWD  
  IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')

!  check model geometry description
!  (LELAM case, adapted for some files only, check your festat prog. !)

!!optional last argument set to false so that we won't abort if stabal
!! truncature ~= guess truncature
  CALL EDOG(YDGEOMETRY,ZLON0,ZLAT0,ZLON1,ZLAT1,ZLON2,ZLAT2,&
   & IDGL,IDLON,IDGUX,IDLUX,IISMAX,IMSMAX,IFLEVG,.FALSE.)  
   

!! lets us initialize some variables and allocate a few arrays
YD_JB_STRUCT%CONFIG%NSMAX_JB=IISMAX
YD_JB_STRUCT%CONFIG%NMSMAX_JB=IMSMAX
ITRUNC=IISMAX
IFLEV=IFLEVG
!!number of coefficients in the elipse for
!!IISMAX,IMSMAX. We also get info. about the elipse (NSMAX, NMSMAX)
!!since it will be needed later (to truncate ZBFACT).
ALLOCATE(ISOREL1(0:NSMAX))
ALLOCATE(ISIDOR1(0:NMSMAX))
ALLOCATE(ISOREL2(0:YD_JB_STRUCT%CONFIG%NSMAX_JB))
ALLOCATE(ISIDOR2(0:YD_JB_STRUCT%CONFIG%NMSMAX_JB))
ISOREL1(:)=0
ISOREL2(:)=0
ISIDOR1(:)=0
ISIDOR2(:)=0
CALL ELLIPS(NSMAX,NMSMAX,ISIDOR1,ISOREL1) !!petite trunc
CALL ELLIPS(YD_JB_STRUCT%CONFIG%NSMAX_JB,YD_JB_STRUCT%CONFIG%NMSMAX_JB,ISIDOR2,ISOREL2) !!grosse trunc
ISPEC2=0
DO III=0,YD_JB_STRUCT%CONFIG%NMSMAX_JB
ISPEC2=ISPEC2+4*(ISIDOR2(III)+1)
ENDDO 


!WRITE(NULOUT,*) 'file geometry : ',&
! & ' nsmax(file)=',ITRUNC,' nflev(file)=',iflev,' NSPECG2(file)=',ISPEC2 

ALLOCATE(ZSDIV(IFLEV,IFLEV,0:ITRUNC),&
 & ZSTPS(IFLEV+1,2*IFLEV,0:ITRUNC),&
 & ZSHUM(IFLEV,3*IFLEV+1,0:ITRUNC),ZBFACT(ISPEC2)  )  

ALLOCATE(ZIBFACT(NSPEC2G)) !!BC


WRITE(NULOUT,9990) 'ZSTPS   ',SIZE(ZSTPS),SHAPE(ZSTPS)
WRITE(NULOUT,9990) 'ZSDIV   ',SIZE(ZSDIV),SHAPE(ZSDIV)
WRITE(NULOUT,9990) 'ZSHUM   ',SIZE(ZSHUM),SHAPE(ZSHUM)
WRITE(NULOUT,9990) 'ZBFACT  ',SIZE(ZBFACT),SHAPE(ZBFACT)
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
  READ(IULTMP) (ZBFACT(JJ),JJ=1,ISPEC2),ICHKWD
  IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')

!  GSA set 2 : SDIV matrices

  WRITE(NULOUT,*) ' reading GSA set 2'
  READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(IULTMP)
  READ(IULTMP)
  IF(ITYPMAT/=5) CALL ABOR1('Not vert balance in GSA set 2')
  IF((IDIM1/=IFLEV).OR.(IDIM2/=IFLEV))&
   & CALL ABOR1('Bad vertical resolution in GSA set 2')  
  IF((IPAR1/=11).OR.(IPAR2/=15))&
   & CALL ABOR1('Not Pb->divb operator in GSA set 2')  
  DO JN=0,ITRUNC
    READ(IULTMP)
    READ(IULTMP) ((ZSDIV(JJ,JK,JN),JK=1,IFLEV),JJ=1,IFLEV),ICHKWD
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
  ENDDO

!  GSA set 3 : STPS/Pb matrices

  WRITE(NULOUT,*) ' reading GSA set 3'
  READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  READ(IULTMP)
  READ(IULTMP)
  IF((IPAR1/=13).OR.(IPAR2/=15))&
   & CALL ABOR1('Not Pb->Tpsb operator in GSA set 3')  
  DO JN=0,ITRUNC
    READ(IULTMP)
    READ(IULTMP) ((ZSTPS(JJ,JK,JN),JK=1,IFLEV),JJ=1,IFLEV+1),ICHKWD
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
  DO JN=0,ITRUNC
    READ(IULTMP)
    READ(IULTMP) ((ZSTPS(JJ,IFLEV+JK,JN),JK=1,IFLEV),JJ=1,IFLEV+1),ICHKWD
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
  DO JN=0,ITRUNC
    READ(IULTMP)
    READ(IULTMP) ((ZSHUM(JJ,JK,JN),JK=1,IFLEV),JJ=1,IFLEV),ICHKWD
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
  DO JN=0,ITRUNC
    READ(IULTMP)
    READ(IULTMP) ((ZSHUM(JJ,JK+IFLEV,JN),JK=1,IFLEV),JJ=1,IFLEV),ICHKWD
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
  DO JN=0,ITRUNC
    READ(IULTMP)
    READ(IULTMP) ((ZSHUM(JJ,JK+2*IFLEV,JN)&
     & ,JK=1,IFLEV+1),JJ=1,IFLEV),ICHKWD  
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
  ENDDO
  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)
  CALL GSTATS(1706,1)
ENDIF
IF (MYPROC/=IOMASTER) THEN
  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)
ENDIF

  
!  2.1 Distribute to other processors

IF (NPROC>1) THEN
  CALL ECOMMJBBAL(IFLEV,ITRUNC,ISPEC2,ZBFACT,ZSDIV,ZSTPS,ZSHUM)
ENDIF

!  2.2 Convert into model geometry

IF (IFLEV/=NFLEVG)CALL ABOR1(' Vertical balance interpol not implemented')
IF (NSMAX>ITRUNC) CALL ABOR1(' Stat balance is only up to NSMAX')
IF (NSMAX<ITRUNC) WRITE(NULOUT,*) 'Truncating balance'
YD_JB_STRUCT%JB_DATA%SDIV(:,:,:)=ZSDIV(:,:,0:NSMAX)
YD_JB_STRUCT%JB_DATA%STPS(:,:,:)=ZSTPS(:,:,0:NSMAX)
YD_JB_STRUCT%JB_DATA%SHUM(:,:,:)=ZSHUM(:,:,0:NSMAX)

!  distribute zbfact among procs in state vector-type
!  because bfact is of size nspec2

!! first fill zibfact with zbfact coeficients truncated


ICONT1=1
ICONT2=1
!!now copying components of ZBFACT vector (with dim NSPEC2 corresponding to the large trunc NSMAX_JB) into
!!ZIBFACT (smaller array with dim nspec2 correspondin to nsmax<=nsmax_jb) 
DO III=0,NMSMAX
ISTOP1=4*(ISIDOR1(III)+1)
ISTOP2=4*(ISIDOR2(III)+1)
!!write(nulout,*)'merid nB0 ', III, 'Rank of coef. in trunc. array', ICONT1,':',ICONT1+ISTOP1-1,&
!! &'Rang of coef. in full array ',ICONT2,':',ICONT2+ISTOP1-1
ZIBFACT(ICONT1:ICONT1+ISTOP1-1)=ZBFACT(ICONT2:ICONT2+ISTOP1-1)
ICONT1=ICONT1+ISTOP1
ICONT2=ICONT2+ISTOP2
ENDDO

DO JMLOC = 1, NUMP
  IM=YRLAP%MYMS(JMLOC)
  DO JN = 0, YRLEP%NCPL4M(IM)-1
    INMLOC = YRLEP%NESM0(IM)+JN
    INMG = YRLEP%NESM0G(IM)+JN
    YD_JB_STRUCT%JB_DATA%BFACT(INMLOC) = ZIBFACT(INMG)
  ENDDO
ENDDO

IF (YD_JB_STRUCT%CONFIG%LJBBALBETA) THEN
  CALL SUEJBBALBETA(YDGEOMETRY,YRLAP%MYMS,YRLEP%NCPL4M,YRLEP%NESM0)
ENDIF

IF (ALLOCATED(ZSTPS)) DEALLOCATE(ZSTPS)
IF (ALLOCATED(ZSDIV)) DEALLOCATE(ZSDIV)
IF (ALLOCATED(ZSHUM)) DEALLOCATE(ZSHUM)
IF (ALLOCATED(ZBFACT)) DEALLOCATE(ZBFACT)
IF (ALLOCATED(ZIBFACT)) DEALLOCATE(ZIBFACT)

!     ------------------------------------------------------------------
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('SUEJBBAL',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBBAL
