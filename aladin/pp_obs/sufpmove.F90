SUBROUTINE SUFPMOVE(PMUCEN,PLOCEN,PGELAM,PGELAT,KDLUX,KDGUX)

#include "tsmbkind.h"

USE YOMCT0 , ONLY   : LMESSP   ,NPROC    ,LELAM    ,NPRTRV
USE YOMDIM , ONLY   : NFLEVL   ,NFLSUR   ,NSPEC2   ,NFPASS   ,NDGUXG   ,&
           &NDLUXG   ,NDLON    ,NDGLG    ,NFLEVG
USE YOMLUN , ONLY   : NULOUT
USE YOMGEM , ONLY   : NGPTOT   ,NGPTOTG  , NSTAGP  ,NBDYSZ
USE YOMMP  , ONLY   : MYPROC
USE YOMGC  , ONLY   : GELAM    ,GELAT
USE YOMLUN , ONLY   : NULOUT
USE YOMDYN , ONLY   : NLOSP
USE YOMFPC , ONLY   : LFPSPLIT ,NFPSPLIT 

#ifdef DOC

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

!     Modifications.
!     --------------
!        Original : 99-07-30
!     ----------------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY :
INTEGER_M, INTENT(IN)    :: KDLUX, KDGUX
REAL_B,    INTENT(IN)    :: PMUCEN, PLOCEN
REAL_B,    INTENT(INOUT) :: PGELAM(KDLUX,KDGUX), PGELAT(KDLUX,KDGUX)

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
! ZTLA	 : Translation to apply : latitude component (in rad.)
! ZTLO	 : Translation to apply : longitude component (in rad.)
! ZGELOC : ZGELOC(0,.) = value of extrema
! ZGELOC : ZGELOC(1,.) = longitude of extrema
! ZGELOC : ZGELOC(2,.) = latitude of extrema

INTEGER_M :: IFILE, IOMASTER, JF, ITAG, JLON, JGLG, IGP, IDIM, ILON
INTEGER_M :: IGLG, IPUICOS, ILVGUESS 
INTEGER_M :: ILOC0(2), ILOC(2,0:NFLEVG) 
LOGICAL   :: LLDATA, LLINOR
REAL_B    :: ZSPVOR(NFLSUR,NSPEC2), ZSPSP(NSPEC2)
REAL_B    :: ZCORE(NDLUXG,NDGUXG)
REAL_B    :: ZGELOC(0:2,0:NFLEVG)

REAL_B    :: ZDUMV(NFLSUR,NSPEC2,NFPASS), ZOROG(NSPEC2)
REAL_B    :: ZDUM(NFLSUR,NSPEC2), ZUB(NFLSUR), ZVB(NFLSUR)

REAL_B    :: ZTLA, ZTLO

REAL_B, ALLOCATABLE :: ZGPVOR(:,:), ZGPSP(:), ZGPVORG(:,:), ZGPSPG(:)
REAL_B, ALLOCATABLE :: ZGELAMG(:), ZGELATG(:)

REAL_B :: ZTLAM(KDLUX,KDGUX), ZTLAT(KDLUX,KDGUX)

!      -----------------------------------------------------------

!*       0. PREPARATION
!           -----------

IOMASTER=1
IF (NPRTRV > 1) THEN
  CALL ABOR1('SUFPMOVE : NOT YET CODED FOR NPRTRV > 1')
ENDIF   
! temporarily development : use namelist variables LFPSPLIT & NFPSPLIT
! to choose the power of the function (NFPSPLIT/100) and the level to localize
! the cyclone through the max of vorticity
IF (LFPSPLIT) THEN
  CALL ABOR1('SUFPMOVE : LFPSPLIT IS EXPECTED TO BE .FALSE. !!')
ELSE
  IPUICOS=NFPSPLIT/100
  ILVGUESS=NFPSPLIT-(IPUICOS*100)
  IF (ILVGUESS < 0 .OR. ILVGUESS > NFLEVG) THEN
    CALL ABOR1('SUFPMOVE : INCORRECT VALUE NFPSPLIT')
  ENDIF
ENDIF

!*       1. LOCALIZE THE CYCLONE
!           --------------------


!*       1.1 READ SPECTRAL FIELDS

IFILE=0
LLINOR=.FALSE.
CALL SUSPECA(IFILE,LLDATA,ZSPVOR,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUMV,&
 &ZSPSP,ZOROG,ZDUM,ZDUM,ZDUM,ZDUM,ZUB,ZVB,LLINOR)


!*       1.2 CONVERT SPECTRAL PS & VOR TO GLOBAL GRIDPOINT FIELDS

IF (LMESSP) THEN
  ALLOCATE(ZGPVOR(NGPTOT,NFLEVL))
  ALLOCATE(ZGPSP(NGPTOT))
  IF (LELAM) THEN
    CALL ESPEREEDM(1,1,ZSPSP,ZGPSP)
  ELSE
    CALL SPEREEDM(1,1,ZSPSP,ZGPSP)
  ENDIF
  IF (LELAM) THEN
    CALL ESPEREEDM(NFLSUR,NFLEVL,ZSPVOR,ZGPVOR)
  ELSE
    CALL SPEREEDM(NFLSUR,NFLEVL,ZSPVOR,ZGPVOR)
  ENDIF
  IF (MYPROC /= IOMASTER) THEN
!   Send data to IOMASTER
    ITAG=1
    CALL DIWRGRID(IOMASTER,ITAG,0,NGPTOT,ZGPSP)
    DO JF=1,NFLEVG
      ITAG=1+JF
      CALL DIWRGRID(IOMASTER,ITAG,0,NGPTOT,ZGPVOR(1,JF))
    ENDDO
    ITAG=1+NFLEVG+1
    CALL DIWRGRID(IOMASTER,ITAG,0,NGPTOT,GELAM)
    ITAG=1+NFLEVG+2
    CALL DIWRGRID(IOMASTER,ITAG,0,NGPTOT,GELAT)
  ELSE
!   Receive data
    ALLOCATE(ZGPVORG(NGPTOTG,NFLEVL))
    ALLOCATE(ZGPSPG(NGPTOTG))
    ALLOCATE(ZGELAMG(NGPTOTG))
    ALLOCATE(ZGELATG(NGPTOTG))
    ZGELAMG(1:NGPTOT)=GELAM(1:NGPTOT)
    ZGELATG(1:NGPTOT)=GELAT(1:NGPTOT)
    ZGPSPG (1:NGPTOT)=ZGPSP (1:NGPTOT)
    DO JF=1,NFLEVG
      ZGPVORG(1:NGPTOT,JF)=ZGPVOR(1:NGPTOT,JF)
    ENDDO
    IF (NPROC > 1) THEN
      ITAG=1
      CALL DIWRGRID(IOMASTER,ITAG,1,NGPTOTG,ZGPSPG)
      DO JF=1,NFLEVG
        ITAG=1+JF
        CALL DIWRGRID(IOMASTER,ITAG,1,NGPTOTG,ZGPVORG(1,JF))
      ENDDO
      ITAG=1+NFLEVG+1
      CALL DIWRGRID(IOMASTER,ITAG,1,NGPTOTG,ZGELAMG)
      ITAG=1+NFLEVG+2
      CALL DIWRGRID(IOMASTER,ITAG,1,NGPTOTG,ZGELATG)
    ENDIF
  ENDIF
ELSE
  ALLOCATE(ZGPVORG(NBDYSZ,NFLEVL))
  ALLOCATE(ZGPSPG(NBDYSZ))
  IF (LELAM) THEN
    CALL ESPEREESM(1,1,ZSPSP,ZGPSPG)
    CALL ESPEREESM(NFLSUR,NFLEVL,ZSPVOR,ZGPVORG)
  ELSE
    CALL SPEREESM(1,1,ZSPSP,ZGPSPG)
    CALL SPEREESM(NFLSUR,NFLEVL,ZSPVOR,ZGPVORG)
  ENDIF
  ALLOCATE(ZGELAMG(NBDYSZ))
  ALLOCATE(ZGELATG(NBDYSZ))
  ZGELAMG(:)=GELAM(:)
  ZGELATG(:)=GELAT(:)
ENDIF


!*       1.3 LOCALIZE THE CYCLONE ON THE MODEL GRID

IF (MYPROC == IOMASTER) THEN
  IF (LELAM) THEN
!   Select Inner zone C+I for surface pressure
    DO JGLG=1,NDGUXG
      DO JLON=1,NDLUXG
        IF (LMESSP) THEN
          IGP=(JGLG-1)*NDLON + JLON
        ELSE
          IGP=NSTAGP(JGLG) + JLON
        ENDIF
        ZCORE(JLON,JGLG)=ZGPSPG(IGP)
      ENDDO
    ENDDO
!   Localize minimum value
    ILOC0(:)=MINLOC(ZCORE)
    ZGELOC(0,0)=ZCORE(ILOC0(1),ILOC0(2))
    IF (NLOSP == 0) THEN
      ZGELOC(0,0)=EXP(ZGELOC(0,0))
    ENDIF
    ILOC(1,0)=ILOC0(1)
    ILOC(2,0)=ILOC0(2)
!   Select Inner zone C+I for vorticity
    DO JF=1,NFLEVG
      DO JGLG=1,NDGUXG
        DO JLON=1,NDLUXG
          IF (LMESSP) THEN
            IGP=(JGLG-1)*NDLON + JLON
          ELSE
            IGP=NSTAGP(JGLG) + JLON
          ENDIF
!         Remark : min or max ? it depends of the hemisphere
          ZCORE(JLON,JGLG)=ZGPVORG(IGP,JF)*SIGN(_ONE_,ZGELATG(IGP))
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
      IF (LMESSP) THEN
        IGP=(IGLG-1)*NDLON + ILON
      ELSE
        IGP=NSTAGP(IGLG) + ILON
      ENDIF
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
  CALL BROADCINT(ILOC,IDIM,IOMASTER,ITAG)
  IDIM=2*(3*(NFLEVG+1))
  ITAG=2+NFLEVG+1
  CALL BROADCINT(ZGELOC,IDIM,IOMASTER,ITAG)
ENDIF

!*       1.5 PRINTS OUT LOCATION OF CYCLONE


WRITE(NULOUT,'('' SUFPMOVE PRINTS OUT '')')
WRITE(NULOUT,'('' LEVEL = '',''SURFACE '',''MIN OF PRESSURE = '',&
 &E21.15,'' X = '',I4.4,'' Y = '',I4.4,'' LON = '',F9.5,&
 &'' LAT = '',F9.5)') &
 &ZGELOC(0,0), ILOC(1,0), ILOC(2,0), ZGELOC(1,0),ZGELOC(2,0) 
DO JF=1,NFLEVG
  WRITE(NULOUT,'('' LEVEL = '',I3.3,''    MAX OF VORTICITY = '',&
   &E21.15,'' X = '',I4.4,'' Y = '',I4.4,'' LON = '',F9.5,&
   &'' LAT = '',F9.5)') &
   &JF,ZGELOC(0,JF), ILOC(1,JF), ILOC(2,JF), ZGELOC(1,JF),ZGELOC(2,JF)
ENDDO
WRITE(NULOUT,'('' GUESSED LOCATION OF CYCLONE : '')')
WRITE(NULOUT,'('' LEVEL = '',I3.3,'' X = '',I4.4,'' Y = '',I4.4,&
 &'' LON = '',F9.5,'' LAT = '',F9.5)') ILVGUESS, &
 &ILOC(1,ILVGUESS), ILOC(2,ILVGUESS), ZGELOC(1,ILVGUESS),ZGELOC(2,ILVGUESS)

!*       1.6 RELEASE WORKING ARRAYS

IF (LMESSP) THEN
  DEALLOCATE(ZGPVOR)
  DEALLOCATE(ZGPSP)
ENDIF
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

RETURN
END SUBROUTINE SUFPMOVE
