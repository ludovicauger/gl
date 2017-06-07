SUBROUTINE EINCLI9(YDGEOMETRY,YDPHNC,YDGFL,YDEPHY,YDML_PHY_MF)

!**** *EINCLI9*

!     PURPOSE.
!     --------

!      Interpolation or computation of aerosol fields

!**   INTERFACE.
!     ----------

!     CALL EINCLI9

!     METHOD.
!     -------

!      The data are read on unit 11, if available, then interpolated.
!      Finally they are written on ALADIN clim file (unit 3).

!     EXTERNALS.
!     ----------

!     ABOR1
!     EGEO923
!     EINTER2
!     EBICLI
!     FA-LFI package (FAITOU,LFILAF,FAIRME)
!     CCHIEN

!     AUTHORS.
!     --------
!      D. GIARD SEPT. 04 (from EINCLIR modified by F. BOUYSSEL)

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      Modified 03-10-01 by M.Hamrud : CY28 Cleaning
!      Modified 04-06-15 by F. Bouyssel : change of format and scaling
!                      for input climatological data, AEROS.URBAN
!                      by AEROS.SOOT accordingly
!      Modified 04-09-15 by D. Giard : new version renamed EINCLI9 and 
!                      phased EINCLIR kept for older versions
!      Modified 04-11-30 Cleaning pre29
!      Modified 05-04-07 by D. Giard : new call to EBICLI
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOEPHY       , ONLY : TEPHY
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCLI   , ONLY : NPINT    ,NDATX    ,NDATY    ,LIEEE
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOPHNC   , ONLY : TPHNC

!     ------------------------------------------------------------------

IMPLICIT NONE

!     JPBY : Extra-latitudes
!          2 when INTER2 or INTER3 are used (even NDATY)
!          1 when INTER4 or INTER5 are used (odd  NDATY)
!     JPNCH: Number of fields to be processed.
TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(TPHNC)        ,INTENT(INOUT):: YDPHNC
TYPE(TYPE_GFLD)    ,INTENT(INOUT):: YDGFL
TYPE(TEPHY)    ,INTENT(INOUT)   :: YDEPHY
TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(INOUT):: YDML_PHY_MF
INTEGER(KIND=JPIM) :: JPBX
INTEGER(KIND=JPIM) :: JPBY
INTEGER(KIND=JPIM) :: JPNCH
PARAMETER (JPBX=2,JPBY=2,JPNCH=4)

REAL(KIND=JPRB) :: ZS(YDGEOMETRY%YRDIM%NDGLG*YDGEOMETRY%YRDIM%NDLON,JPNCH)
REAL(KIND=JPRB),ALLOCATABLE :: ZFLD(:,:), ZRES(:), ZZLA(:), ZZLO(:)

REAL(KIND=JPRB) :: ZSCALE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: INIVL(JPNCH)
INTEGER(KIND=JPIM) :: IARI, IARP, ICO, IDATX, IDATY, IFLD, IINF, IMES,&
 & INUM, IOS, IREP, ITFING, IXFING, IYFING, J, JF, JJ

CHARACTER :: CLPRE(JPNCH)*8,CLSUF(JPNCH)*12
CHARACTER :: CLNOMC*16, CLNOMF*10, CLFORM*12

LOGICAL :: LLBIP(JPNCH),LLWRI(JPNCH),LLPAC(JPNCH)
LOGICAL :: LLIMST, LLDATA, LLOPEN

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cchien.intfb.h"
#include "ebicli.intfb.h"
#include "egeo923.intfb.h"
#include "einter2.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EINCLI9',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & NDGUNG=>YDGEOMETRY%YRDIM%NDGUNG, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, NDLUNG=>YDGEOMETRY%YRDIM%NDLUNG, &
 & NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG, NDGLG=>YDGEOMETRY%YRDIM%NDGLG, NDLON=>YDGEOMETRY%YRDIM%NDLON, &
 & EDELX=>YDGEOMETRY%YREGEO%EDELX, EDELY=>YDGEOMETRY%YREGEO%EDELY)
!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------

!     Constants

ZSCALE=1._JPRB

!     Grids.

ICO=NPINT*NPINT
IDATX=NDATX+2*JPBX
IDATY=NDATY+2*JPBY
IXFING=NDLUXG-NDLUNG+1
IYFING=NDGUXG-NDGUNG+1
ITFING=IXFING*IYFING

CALL EGEO923(YDGEOMETRY%YRGEM)

!     ALADIN fields

DO J=1,JPNCH
  INIVL(J) =0
  LLBIP(J)=.TRUE.
  LLWRI(J)=.TRUE.
  LLPAC(J)=.TRUE.
  CLPRE(J)='SURF'
ENDDO
CLSUF(1)='AEROS.SEA   '
CLSUF(2)='AEROS.LAND  '
CLSUF(3)='AEROS.SOOT  '
CLSUF(4)='AEROS.DESERT'
ZS(:,:)=0.0_JPRB

!     ALADIN file identifiers

INUM=3
IREP=0
IARI=0
IARP=1
CLNOMF='Const.Clim'
CLNOMC='Const.Clim.Surfa'
LLIMST=.TRUE.
IMES=1

IINF=0

!     Data type

IF (LIEEE) THEN
  CLFORM='UNFORMATTED'
  CALL ABOR1('EINCLI9 : STANDARD INPUT FILES NOT YET READY !')
ELSE
  CLFORM='FORMATTED'
ENDIF

!     ------------------------------------------------------------------
!*
!     2. OPEN FILES.
!        -----------

!     ALADIN clim file

CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,&
 & IMES,IARP,IARI,CLNOMC)  
CALL CCHIEN(YDGEOMETRY,CLNOMC,INUM,IINF)

!     External input data

LLDATA=.FALSE.
LLOPEN=.FALSE.
IOS= 0
INQUIRE(FILE='aero_GL',IOSTAT=IOS,EXIST=LLDATA,OPENED=LLOPEN)
LLDATA= LLDATA .AND. (IOS == 0) .AND. .NOT.LLOPEN

IF (LLDATA) THEN
  OPEN(UNIT=11,FILE='aero_GL',FORM=CLFORM)
ELSE
  CALL ABOR1('EINCLI9 : INPUT DATA NOT AVAILABLE !')
ENDIF

!     ------------------------------------------------------------------
!*
!     3. READ AND INTERPOLATE DATA.
!        --------------------------

!     Allocate temporary space

ALLOCATE ( ZFLD(IDATX,IDATY) )
ALLOCATE ( ZZLA(NDATY) )
ALLOCATE ( ZZLO(NDATX) )
ALLOCATE ( ZRES(ITFING) )

!     Read file header

READ(11,9901) ZZLA
READ(11,9901) ZZLO
9901 FORMAT(5F15.4)

!     Loop on fields

DO JF=1,JPNCH

  ZFLD(:,:)=0.0_JPRB
  ZRES(:)=0.0_JPRB

!     Read data
  DO JJ=JPBY+NDATY,JPBY+1,-1
    READ (11,9902) (ZFLD(J,JJ),J=JPBX+1,JPBX+NDATX)
  ENDDO

!     Horizontal interpolation (12 points)
  IFLD=1
  CALL EINTER2(YDGEOMETRY%YREGEO,ZFLD,IDATY,IDATX,IFLD,ZRES,IYFING,IXFING,ITFING,&
   & EDELX,EDELY,NPINT,ICO,NULOUT)  

!     Copy and scale interpolated data
  DO J=1,ITFING
    ZS(J,JF)=MAX(0.0_JPRB,ZRES(J)/ZSCALE)
  ENDDO

ENDDO
9902 FORMAT(12F10.6)

!     Deallocate temporary space

DEALLOCATE ( ZRES )
DEALLOCATE ( ZFLD )
DEALLOCATE ( ZZLA )
DEALLOCATE ( ZZLO )

!     Close input file

CLOSE(11)

!     ------------------------------------------------------------------
!*
!     4. WRITE FIELDS.
!        -------------

!     Biperiodize and write fields

IFLD=JPNCH
CALL EBICLI(YDGEOMETRY,YDPHNC,YDGFL,YDEPHY,YDML_PHY_MF,IFLD,INIVL,CLPRE,CLSUF,INUM,ZS,LLBIP,LLWRI,LLPAC)

!     Close ALADIN clim file

CALL LFILAF (IREP,INUM,.TRUE.)
CALL FAIRME (IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EINCLI9',1,ZHOOK_HANDLE)
END SUBROUTINE EINCLI9
