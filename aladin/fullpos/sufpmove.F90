SUBROUTINE SUFPMOVE(YDGEOMETRY,YDGFL,YDGFL5,PMUCEN,PLOCEN,PGELAM,PGELAT,KDLUX,KDGUX)

!**** *SUFPMOVE*  - Setup post-processing horizontal translation

!     Purpose.
!     --------
!         To define the translation of the fields to apply 
!         during post-processing ; the translation is defined as the
!         trajectory from the modellized to the observed cyclone.

!**   Interface.
!     ----------    
!        *CALL* *SUFPMOVE(.....)*

!        Explicit arguments :
!        --------------------
!        PMUCEN : sine of latitude of the observed cyclone
!        PLOCEN : longitude of the observed cyclone
!        PGELAM : longitudes of gridpoints to translate
!        PGELAT : latitudes of gridpoints to translate
!        KDLUX  : number of longitudes
!        KDGUX  : number of latitudes

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*
!        Original : 99-07-30

!     Modifications.
!     --------------
!      Ryad El Khatib : 01-03-15 Remove Shared Memory code
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 03-04-17 Phasing/B-level distribution
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R.Zaaboul     12-Dec-2003 CY28 phasing call to BROADCINT
!      A.Bogatchev   08-Oct-2004 CY29 remove include  BROADCINT
!      O.Spaniel     03-03-2006 CY31 Phasing
!      R. El Khatib : 23-Apr-2010 use diwgrid_mod instead of diwgrid
!      S. Martinez  : 27-Sep-2010 replace calls to BROADCINT by direct calls to MPL_BROADCAST
!      P. Marguinaud: 18-Jun-2012 fix array bounds
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                              and renamed functions 
!                              O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!                              O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0 , ONLY   : LELAM
USE YOMLUN , ONLY   : NULOUT   ,NULNAM
USE YOMMP0 , ONLY   : NPROC, MYPROC   ,MYSETV 
USE YOMGSGEOM  , ONLY   : YRGSGEOM_NB
USE YOM_YGFL , ONLY : YGFL
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE MPL_MODULE , ONLY : MPL_BROADCAST

!     ----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGELAM(KDLUX,KDGUX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGELAT(KDLUX,KDGUX) 
!     ----------------------------------------------------------------------------
! IFILE  : Kind of file to open
! IOMASTER : Processor in charge of localization of the cyclone
! LLINOR : .TRUE. to read orography
! ZSPVOR : local spectral vorticity
! ZGPVOR : local gridpoint vorticity
! ZSPSP  : local spectral surface pressure
! ZGPSP  : local gridpoint surface pressure
! ZGPVORG: global gridpoint vorticity
! ZGPSPG : global gridpoint surface pressure
! ZGELAMG: longitude of each model gridpoint for the global grid
! ZGELATG: latitude of each model gridpoint for the global grid
! ZTLA     : Translation to apply : latitude component (in rad.)
! ZTLO     : Translation to apply : longitude component (in rad.)
! ZGELOC : ZGELOC(0,.) = value of extrema
! ZGELOC : ZGELOC(1,.) = longitude of extrema
! ZGELOC : ZGELOC(2,.) = latitude of extrema
INTEGER(KIND=JPIM) :: IFILE, IOMASTER, JF, ITAG, JLON, JGLG, IGP, IDIM, ILON, JJ
INTEGER(KIND=JPIM) :: IGLG, IPUICOS, ILVGUESS 
INTEGER(KIND=JPIM) :: ILOC0(2), ILOC(2,0:YDGEOMETRY%YRDIMV%NFLEVG), IILOC(2*(YDGEOMETRY%YRDIMV%NFLEVG+1))
INTEGER(KIND=JPIM) :: IZGELOC(6*(YDGEOMETRY%YRDIMV%NFLEVG+1))
LOGICAL   :: LLDATA, LLINOR
REAL(KIND=JPRB)    :: ZSPVOR(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2), ZSPSP(YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB)    :: ZCORE(YDGEOMETRY%YRDIM%NDLUXG,YDGEOMETRY%YRDIM%NDGUXG)
REAL(KIND=JPRB)    :: ZGELOC(0:2,0:YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB)    :: ZDUMGFL(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YGFL%NUMSPFLDS), ZOROG(YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB)    :: ZDUM(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2), ZUB(YDGEOMETRY%YRDIMV%NFLSUR),&
 &  ZVB(YDGEOMETRY%YRDIMV%NFLSUR)

REAL(KIND=JPRB)    :: ZTLA, ZTLO

REAL(KIND=JPRB), ALLOCATABLE :: ZGPVOR(:,:), ZGPSP(:), ZGPVORG(:,:), ZGPSPG(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGELAMG(:), ZGELATG(:)

REAL(KIND=JPRB) :: ZTLAM(KDLUX,KDGUX), ZTLAT(KDLUX,KDGUX)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "esperee.intfb.h"
#include "etranscub.intfb.h"
#include "posnam.intfb.h"
#include "speree.intfb.h"
#include "suspeca.intfb.h"

!     ----------------------------------------------------------------------------

NAMELIST/NAMFPMOVE/IPUICOS, ILVGUESS

!     ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPMOVE',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, NFLEVL=>YDGEOMETRY%YRDIMV%NFLEVL, NFLSUR=>YDGEOMETRY%YRDIMV%NFLSUR, &
       &  NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG,  &
       & NDLON=>YDGEOMETRY%YRDIM%NDLON, NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, NGPTOTG=>YDGEOMETRY%YRGEM%NGPTOTG, NBSETSP=>YDGEOMETRY%YRMP%NBSETSP)
!     ----------------------------------------------------------------------------

!*       0. PREPARATION
!           -----------

IOMASTER=1
IPUICOS=1
ILVGUESS=NFLEVG
CALL POSNAM(NULNAM,'NAMFPMOVE')
READ(NULNAM,NAMFPMOVE)

WRITE(NULOUT,'('' IPUICOS = '',I2,'' ILVGUESS = '',I3)') IPUICOS, ILVGUESS

IF (ILVGUESS < 0 .OR. ILVGUESS > NFLEVG) THEN
  CALL ABOR1('SUFPMOVE : INCORRECT VALUE ILVGUESS')
ENDIF

ILOC(:,:)=-999999
ZGELOC(:,:)=-999999._JPRB

!*       1. LOCALIZE THE CYCLONE
!           --------------------

!*       1.1 READ SPECTRAL FIELDS

IFILE=0
LLINOR=.FALSE.
CALL SUSPECA(YDGEOMETRY,YDGFL,YDGFL5,IFILE,LLDATA,ZSPVOR,ZDUM,ZDUM,ZDUMGFL,ZSPSP,ZOROG,&
 & ZDUM,ZDUM,ZUB,ZVB,LLINOR)  

!*       1.2 CONVERT SPECTRAL PS & VOR TO GLOBAL GRIDPOINT FIELDS

ALLOCATE(ZGPVOR(NGPTOT,NFLEVL))
ALLOCATE(ZGPSP(NGPTOT))
IF (MYSETV == NBSETSP) THEN
  IF (LELAM) THEN
    CALL ESPEREE(YDGEOMETRY,1,1,ZSPSP,ZGPSP)
  ELSE
    CALL SPEREE(YDGEOMETRY,1,1,ZSPSP,ZGPSP)
  ENDIF
ENDIF
IF (LELAM) THEN
  CALL ESPEREE(YDGEOMETRY,NFLSUR,NFLEVL,ZSPVOR,ZGPVOR)
ELSE
  CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVL,ZSPVOR,ZGPVOR)
ENDIF
IF (MYPROC /= IOMASTER) THEN
! Send data to IOMASTER
  ITAG=1
  CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IOMASTER,1,ZGPSP,ITAG)
  DO JF=1,NFLEVG
    ITAG=1+JF
    CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IOMASTER,1,ZGPVOR(1,JF),ITAG)
  ENDDO
  ITAG=1+NFLEVG+1
  CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IOMASTER,1,YRGSGEOM_NB%GELAM,ITAG)
  ITAG=1+NFLEVG+2
  CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IOMASTER,1,YRGSGEOM_NB%GELAT,ITAG)
ELSE
! Receive data
  ALLOCATE(ZGPVORG(NGPTOTG,NFLEVL))
  ALLOCATE(ZGPSPG(NGPTOTG))
  ALLOCATE(ZGELAMG(NGPTOTG))
  ALLOCATE(ZGELATG(NGPTOTG))
  IF (NPROC > 1) THEN
    ITAG=1
    CALL DIWRGRID_RECV(YDGEOMETRY,1,ZGPSP,ITAG,ZGPSPG)
    DO JF=1,NFLEVG
      ITAG=1+JF
      CALL DIWRGRID_RECV(YDGEOMETRY,1,ZGPVOR(:,JF),ITAG,ZGPVORG(:,JF))
    ENDDO
    ITAG=1+NFLEVG+1
    CALL DIWRGRID_RECV(YDGEOMETRY,1,YRGSGEOM_NB%GELAM,ITAG,ZGELAMG)
    ITAG=1+NFLEVG+2
    CALL DIWRGRID_RECV(YDGEOMETRY,1,YRGSGEOM_NB%GELAT,ITAG,ZGELATG)
  ELSE
    ZGELAMG(1:NGPTOT)=YRGSGEOM_NB%GELAM(1:NGPTOT)
    ZGELATG(1:NGPTOT)=YRGSGEOM_NB%GELAT(1:NGPTOT)
    ZGPSPG (1:NGPTOT)=ZGPSP (1:NGPTOT)
    DO JF=1,NFLEVG
      ZGPVORG(1:NGPTOT,JF)=ZGPVOR(1:NGPTOT,JF)
    ENDDO
  ENDIF
ENDIF

!*       1.3 LOCALIZE THE CYCLONE ON THE MODEL GRID

IF (MYPROC == IOMASTER) THEN
  IF (LELAM) THEN
!   Select Inner zone C+I for surface pressure
    DO JGLG=1,NDGUXG
      DO JLON=1,NDLUXG
        IGP=(JGLG-1)*NDLON + JLON
        ZCORE(JLON,JGLG)=ZGPSPG(IGP)
      ENDDO
    ENDDO
!   Localize minimum value
    ILOC0(:)=MINLOC(ZCORE)
    ZGELOC(0,0)=EXP(ZCORE(ILOC0(1),ILOC0(2)))
    ILOC(1,0)=ILOC0(1)
    ILOC(2,0)=ILOC0(2)
!   Select Inner zone C+I for vorticity
    DO JF=1,NFLEVG
      DO JGLG=1,NDGUXG
        DO JLON=1,NDLUXG
          IGP=(JGLG-1)*NDLON + JLON
!         Remark : min or max ? it depends of the hemisphere
          ZCORE(JLON,JGLG)=ZGPVORG(IGP,JF)*SIGN(1.0_JPRB,ZGELATG(IGP))
        ENDDO
      ENDDO
!     Localize maximum values
      ILOC0(:)=MAXLOC(ZCORE)
      ZGELOC(0,JF)=ZCORE(ILOC0(1),ILOC0(2))
      ILOC(1,JF)=ILOC0(1)
      ILOC(2,JF)=ILOC0(2)
    ENDDO
!   Define geographical coordinates of found extrema
    DO JF=0,NFLEVG
      ILON=ILOC(1,JF)
      IGLG=ILOC(2,JF)
      IGP=(IGLG-1)*NDLON + ILON
      ZGELOC(1,JF)=ZGELAMG(IGP)
      ZGELOC(2,JF)=ZGELATG(IGP)
    ENDDO
  ELSE
    CALL ABOR1('SUFPMOVE : CYCLONE RESEARCH NOT YET CODED IN ARPEGE/IFS')
  ENDIF
ENDIF

!*       1.4 BROADCAST THE LOCATION OF CYCLONE

IF (NPROC > 1) THEN
  IDIM=2*(NFLEVG+1)
  ITAG=2+NFLEVG
  IGP=1
  DO JF=0,NFLEVG
    DO JJ=1,2
      IILOC(IGP)=ILOC(JJ,JF)
      IGP=IGP+1
    ENDDO
  ENDDO
  CALL MPL_BROADCAST(IILOC(1:IDIM),KROOT=IOMASTER,KTAG=ITAG,CDSTRING='SUFPMOVE:')
  IGP=1
  DO JF=0,NFLEVG
    DO JJ=1,2
      ILOC(JJ,JF)=IILOC(IGP)
      IGP=IGP+1
    ENDDO
  ENDDO
  IDIM=2*(3*(NFLEVG+1))  ! why is this string overdimensioned Ryad ?
  ITAG=2+NFLEVG+1
  IGP=1
  DO JF=0,NFLEVG
    DO JJ=0,2
! trick: keep enough digits before converting to integer
      IZGELOC(IGP)=INT(ZGELOC(JJ,JF)*1000000._JPRB)
      IGP=IGP+1
    ENDDO
  ENDDO
  CALL MPL_BROADCAST(IZGELOC(1:IDIM),KROOT=IOMASTER,KTAG=ITAG,CDSTRING='SUFPMOVE:')
  IGP=1
  DO JF=0,NFLEVG
    DO JJ=0,2
! trick: keep enough digits before converting to integer
      ZGELOC(JJ,JF)=REAL(IZGELOC(IGP),JPRB)/1000000._JPRB
      IGP=IGP+1
    ENDDO
  ENDDO
ELSE
! same trick for reproducibility on 1 PE
  IGP=1
  DO JF=0,NFLEVG
    DO JJ=0,2
! trick: keep enough digits before converting to integer
      IZGELOC(IGP)=INT(ZGELOC(JJ,JF)*1000000._JPRB)
      ZGELOC(JJ,JF)=REAL(IZGELOC(IGP),JPRB)/1000000._JPRB
      IGP=IGP+1
    ENDDO
  ENDDO
ENDIF

!*       1.5 PRINTS OUT LOCATION OF CYCLONE

WRITE(NULOUT,'('' SUFPMOVE PRINTS OUT '')')
WRITE(NULOUT,'('' LEVEL = '',''SURFACE '',''MIN OF PRESSURE = '',&
 & E21.14,'' X = '',I4.4,'' Y = '',I4.4,'' LON = '',F9.5,&
 & '' LAT = '',F9.5)')&
 & ZGELOC(0,0), ILOC(1,0), ILOC(2,0), ZGELOC(1,0),ZGELOC(2,0)   
DO JF=1,NFLEVG
  WRITE(NULOUT,'('' LEVEL = '',I3.3,''    MAX OF VORTICITY = '',&
   & E21.14,'' X = '',I4.4,'' Y = '',I4.4,'' LON = '',F9.5,&
   & '' LAT = '',F9.5)')&
   & JF,ZGELOC(0,JF), ILOC(1,JF), ILOC(2,JF), ZGELOC(1,JF),ZGELOC(2,JF)  
ENDDO
WRITE(NULOUT,'('' GUESSED LOCATION OF CYCLONE : '')')
WRITE(NULOUT,'('' LEVEL = '',I3.3,'' X = '',I4.4,'' Y = '',I4.4,&
 & '' LON = '',F9.5,'' LAT = '',F9.5)') ILVGUESS,&
 & ILOC(1,ILVGUESS), ILOC(2,ILVGUESS), ZGELOC(1,ILVGUESS),ZGELOC(2,ILVGUESS)  

!*       1.6 RELEASE WORKING ARRAYS

DEALLOCATE(ZGPVOR)
DEALLOCATE(ZGPSP)
IF (MYPROC == IOMASTER) THEN
  DEALLOCATE(ZGPVORG)
  DEALLOCATE(ZGPSPG)
  DEALLOCATE(ZGELAMG)
  DEALLOCATE(ZGELATG)
ENDIF

!*       2. COMPUTE THE TRANSLATION
!           -----------------------

ZTLO=ZGELOC(1,ILVGUESS)-PLOCEN
ZTLA=ZGELOC(2,ILVGUESS)-ASIN(PMUCEN)
CALL ETRANSCUB(PGELAT,PGELAM,KDLUX,KDGUX,ZTLO,ZTLA,IPUICOS,ZTLAT,ZTLAM)
PGELAT(:,:)=ZTLAT(:,:)
PGELAM(:,:)=ZTLAM(:,:)

!     ----------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPMOVE',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPMOVE
