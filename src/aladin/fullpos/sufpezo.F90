<<<<<<< HEAD
SUBROUTINE SUFPEZO(YDGEOMETRY,KLUX,KGUX,KLON,KLAT,PLONC,PLATC,PLON0,PLAT0,PDELX,PDELY,PGELAM,PGELAT,PGM,PGNORX,PGNORY)
=======
SUBROUTINE SUFPEZO(PCO_EZO)
>>>>>>> mf-CY46T1_bf.02

!**** *SUFPEZO*  - Setup of variables related to postprocessing on EZONE ;
!                  * number of mpi tasks used for computation of E zone
!                  * a threshold to ensure the virtual E-zone to be inside the model C+I area

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPEZO*

!        EXPLICIT ARGUMENTS
!        ------------------

!        IMPLICIT ARGUMENTS
!        --------------------
! See above USE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     Calls FPBIPERE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      G. Radnoti
!      980909 ORIGINAL

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A. Stanesic   18-Apr-2008 Externalise biperiodicisation
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 29-Apr-2013 RCO_EZO in namelist
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                              and renamed namelists and functions
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
<<<<<<< HEAD
!      R. El Khatib 11-Dec-2018 : fix virtual location of E-zone if spline method used for biperiodicization
=======
!      R. El Khatib 13-Oct-2017 Abandon NSTREFP (NPROC will be used instead)
>>>>>>> mf-CY46T1_bf.02
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

<<<<<<< HEAD
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMCT0   , ONLY : LELAM
USE YOMMP0   , ONLY : NPROC
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCST   , ONLY : RPI
USE YOMFPC   , ONLY : NFPBOYD
USE YOMFPG   , ONLY : LFPEZO
USE YOMFPEZO , ONLY : NSTREFP  ,RCO_EZO
USE MPL_MODULE, ONLY: MPL_BROADCAST

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),     INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM), INTENT(IN)    :: KLUX
INTEGER(KIND=JPIM), INTENT(IN)    :: KGUX
INTEGER(KIND=JPIM), INTENT(IN)    :: KLON
INTEGER(KIND=JPIM), INTENT(IN)    :: KLAT
REAL(KIND=JPRB),    INTENT(IN)    :: PLONC
REAL(KIND=JPRB),    INTENT(IN)    :: PLATC
REAL(KIND=JPRB),    INTENT(IN)    :: PLON0
REAL(KIND=JPRB),    INTENT(IN)    :: PLAT0
REAL(KIND=JPRB),    INTENT(IN)    :: PDELX
REAL(KIND=JPRB),    INTENT(IN)    :: PDELY
REAL(KIND=JPRB),    INTENT(INOUT) :: PGELAM(:) 
REAL(KIND=JPRB),    INTENT(INOUT) :: PGELAT(:) 
REAL(KIND=JPRB),    INTENT(INOUT) :: PGM(:) 
REAL(KIND=JPRB),    INTENT(INOUT) :: PGNORX(:) 
REAL(KIND=JPRB),    INTENT(INOUT) :: PGNORY(:) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IGP,IND, ISTART, JLAT, JLON
INTEGER(KIND=JPIM) :: ITO(1), ISHIFT

REAL(KIND=JPRB), ALLOCATABLE :: ZGELAMG(:,:), ZGELATG(:,:)
REAL(KIND=JPRB), POINTER :: ZPTRGELAM(:,:,:), ZPTRGELAT(:,:,:)
REAL(KIND=JPRB) :: ZLONE, ZLATE, Z180SPI
=======
USE YOMLUN   , ONLY : NULOUT   ,NULNAM

IMPLICIT NONE

REAL(KIND=JPRB),    INTENT(OUT) :: PCO_EZO

! RCO_EZO  : number of rows to shift the virtual extension zone from the limits toward the center of the input domain
REAL(KIND=JPRB) :: RCO_EZO ! Sorry Doctor : namelist variable
INTEGER(KIND=JPIM) :: NSTREFP ! dummy for namelist

>>>>>>> mf-CY46T1_bf.02
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

<<<<<<< HEAD
#include "fpbipere.h"
#include "egath_grid.h"

#include "abor1.intfb.h"
=======
>>>>>>> mf-CY46T1_bf.02
#include "posnam.intfb.h"

#include "nemfpezo.nam.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPEZO',0,ZHOOK_HANDLE)

<<<<<<< HEAD
ASSOCIATE(YDEGEO=>YDGEOMETRY%YREGEO,YDGEM=>YDGEOMETRY%YRGEM, YDDIM=>YDGEOMETRY%YRDIM)
ASSOCIATE( &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG, &
 & NDLON=>YDDIM%NDLON, NDGUXG=>YDDIM%NDGUXG, NDLUXG=>YDDIM%NDLUXG, NRESOL=>YDDIM%NRESOL, &
 & ELON1=>YDEGEO%ELON1, ELON2=>YDEGEO%ELON2, ELAT1=>YDEGEO%ELAT1, &
 & ELAT2=>YDEGEO%ELAT2, EDELX=>YDEGEO%EDELX, EDELY=>YDEGEO%EDELY, &
 & ELONC=>YDEGEO%ELONC, ELATC=>YDEGEO%ELATC )

=======
>>>>>>> mf-CY46T1_bf.02
!     1. READ NAMELIST
!        -------------

!*    Set defaults

RCO_EZO=80.0_JPRB

!*    Read namelist

CALL POSNAM(NULNAM,'NEMFPEZO')
READ(NULNAM,NEMFPEZO)

PCO_EZO=RCO_EZO

WRITE(NULOUT,'('' MODULE YOMFPEZO : '')')
<<<<<<< HEAD
WRITE(UNIT=NULOUT,FMT='('' NSTREFP = '',I5,'' RCO_EZO = '',E13.6)') NSTREFP, RCO_EZO

!     2. COMPUTE E-ZONE
!        --------------

! Since the E-zone is included in the 'real data' flow, its initialization must
! take place even if there is no extension zone to compute

IGP=KLON*KLAT
IF (IGP /= SIZE(PGM,1)) CALL ABOR1('SUFPEZO : INTERNAL ERROR IGP/SIZE(PGM)')
IF (IGP /= SIZE(PGNORX,1)) CALL ABOR1('SUFPEZO : INTERNAL ERROR IGP/SIZE(PGNORX)')
IF (IGP /= SIZE(PGNORY,1)) CALL ABOR1('SUFPEZO : INTERNAL ERROR IGP/SIZE(PGNORY)')
IF (IGP /= SIZE(PGELAM,1)) CALL ABOR1('SUFPEZO : INTERNAL ERROR IGP/SIZE(PGELAM)')
IF (IGP /= SIZE(PGELAT,1)) CALL ABOR1('SUFPEZO : INTERNAL ERROR IGP/SIZE(PGELAT)')

IF (NFPBOYD == 0) THEN
  ! Fill the extension zone with appropriate geographical values (spline method)
  ! Set the coordinates of E-zone points at the same location but
  ! as far as possible from the target C+I domain. Shift this location toward the inside by 1 row
  ! for numerical security.
  Z180SPI = 180.0_JPRB/RPI
  IF (LELAM) THEN
    ALLOCATE(ZGELAMG(NGPTOTG,1))
    ALLOCATE(ZGELATG(NGPTOTG,1))
    ITO(1)=1
    ZPTRGELAM(1:NGPTOT,1:1,1:1)=>YDGEOMETRY%YRGSGEOM_NB%GELAM(1:NGPTOT)
    ZPTRGELAT(1:NGPTOT,1:1,1:1)=>YDGEOMETRY%YRGSGEOM_NB%GELAT(1:NGPTOT)
    CALL EGATH_GRID(PGPG=ZGELAMG,KRESOL=NRESOL,KFGATHG=1,KTO=ITO,PGP=ZPTRGELAM)
    CALL EGATH_GRID(PGPG=ZGELATG,KRESOL=NRESOL,KFGATHG=1,KTO=ITO,PGP=ZPTRGELAT)
    ! RCO_EZO should not be helpful anymore. For security however, it is re-used if negative.
    ! Then its absolute value is the number of rows the E-zone is shifted toward the center
    ! of the input domain (this is exactly what I wanted to do !!!). REK
    IF (RCO_EZO < 0._JPRB) THEN
      ISHIFT=MAX(1,MIN(MIN(-NINT(RCO_EZO),NDLUXG/2),NDGUXG/2))
    ELSE
      ISHIFT=1
    ENDIF
    IF (ISHIFT > 1) THEN
      WRITE(NULOUT,'(''VIRTUAL LOCATION OF E-ZONE WILL BE SHIFTED BY '',I5,'' ROWS '')') ISHIFT
    ENDIF
    IF (PLATC > ELATC) THEN
      IF (PLONC > ELONC) THEN
        ! South-West :
        ZLATE=ZGELATG(1+ISHIFT,1)
        ZLONE=ZGELAMG(1+ISHIFT,1)
      ELSE
        ! South-East :
        ZLATE=ZGELATG(NDLON+NDLUXG-ISHIFT,1)
        ZLONE=ZGELAMG(NDLON+NDLUXG-ISHIFT,1)
      ENDIF
    ELSE
      IF (PLONC > ELONC) THEN
        ! North-West :
        ZLATE=ZGELATG(NDLON*(NDGUXG-1-ISHIFT)+1+ISHIFT,1)
        ZLONE=ZGELAMG(NDLON*(NDGUXG-1-ISHIFT)+1+ISHIFT,1)
      ELSE
        ! North-East :
        ZLATE=ZGELATG(NDLON*(NDGUXG-1-ISHIFT)+NDLUXG-ISHIFT,1)
        ZLONE=ZGELAMG(NDLON*(NDGUXG-1-ISHIFT)+NDLUXG-ISHIFT,1)
      ENDIF
    ENDIF
    DEALLOCATE(ZGELAMG)
    DEALLOCATE(ZGELATG)
    CALL MPL_BROADCAST(ZLONE,KTAG=1,KROOT=1,CDSTRING='SUFPEZO:')
    CALL MPL_BROADCAST(ZLATE,KTAG=1,KROOT=1,CDSTRING='SUFPEZO:')
  ELSE
    ZLONE=MOD(PLONC+RPI,2._JPRB*RPI)
    ZLATE=-PLATC
  ENDIF
  WRITE(NULOUT,*) ' LOCATION OF E-ZONE IN DEGREES : LONGITUDE = ', &
   & ZLONE*Z180SPI,'LATITUDE = ',ZLATE*Z180SPI
  CALL FPBIPERE(KLUX,KGUX,KLON,KLAT,1,IGP,PGM,0,LDZON=.TRUE.)
  DO JLAT=1,KLAT
    ISTART=1+KLUX*MIN(1,KGUX/JLAT)
    DO JLON=ISTART,KLON
      IND=(JLAT-1)*KLON + JLON
      PGELAM(IND)=ZLONE
      PGELAT(IND)=ZLATE 
      PGNORX(IND)=0._JPRB
      PGNORY(IND)=1._JPRB
    ENDDO
  ENDDO
ENDIF


END ASSOCIATE
END ASSOCIATE
=======
WRITE(UNIT=NULOUT,FMT='('' RCO_EZO = '',E13.6)') RCO_EZO

>>>>>>> mf-CY46T1_bf.02
IF (LHOOK) CALL DR_HOOK('SUFPEZO',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPEZO
