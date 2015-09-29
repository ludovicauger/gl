SUBROUTINE EINTER0(YDGEOMETRY,KPX,KPY,KPINT)

!     PURPOSE.
!     --------
!       Determination of the size of interpolation boxes.

!**   INTERFACE.
!     ----------
!      CALL EINTER0 (...)
!     Input :
!       KPX,KPY : equivalent global resolution of data (longitude,latitude)
!     Output :
!       KPINT :  minimum size of interpolation boxes

!     METHOD.
!     -------
!       KPINT must be odd and at least max( KPX*EDELX/(2*PI) , KPY*EDELY/PI) )

!     EXTERNALS : None.
!     ----------

!     AUTHORS.
!     --------
!      D. Giard  MARCH 97 (from INCLI0)

!     MODIFICATIONS.
!     --------------
!      Modified 01/03/15 by M. Szczech phasing->al15 (lmessp cleaning)
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!    ---------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LRPLANE
USE YEMGEO   , ONLY : YREGEO
USE YOMGSGEOM    , ONLY : YRGSGEOM_NB
USE YOMCST   , ONLY : RPI      ,RA

!    ---------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KPX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPY 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KPINT 

!    ---------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IADL(YDGEOMETRY%YRDIM%NDGLG)
INTEGER(KIND=JPIM) :: IP, JI, JJ

REAL(KIND=JPRB) :: ZD, ZEPS, ZM, ZP, ZR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    ---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EINTER0',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & NTSTAGP=>YDGEOMETRY%YRGEM%NTSTAGP, &
 & NDGUNG=>YDGEOMETRY%YRDIM%NDGUNG, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, NDLUNG=>YDGEOMETRY%YRDIM%NDLUNG, &
 & NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG, NDGLG=>YDGEOMETRY%YRDIM%NDGLG, &
 & ELAT1=>YREGEO%ELAT1, ELAT2=>YREGEO%ELAT2, EDELX=>YREGEO%EDELX, &
 & EDELY=>YREGEO%EDELY)
!    ---------------------------------------------------------------------

ZEPS=1.E-12_JPRB

IADL(1:NDGLG)=NTSTAGP(1:NDGLG)-1

IF (LRPLANE) THEN
  ZM= 1.E10_JPRB
  DO JJ=NDGUNG,NDGUXG
    DO JI=NDLUNG,NDLUXG
      ZM= MIN(ZM,YRGSGEOM_NB%GM(JI+IADL(JJ)))
    ENDDO
  ENDDO
  ZM= ZM*RA
  ZM= MAX(ZEPS,ZM)
  ZR= COS(MAX(ABS(ELAT1),ABS(ELAT2)))
  ZR= MAX(ZEPS,ZR)
ELSE
  ZM= 1.0_JPRB
  ZR= 1.0_JPRB
ENDIF
ZD= MAX(REAL(KPX,JPRB)/ZR,REAL(2*KPY,JPRB))
ZP= ZD*MAX(EDELX,EDELY)/(2.0_JPRB*RPI*ZM)

IP= MAX(1,INT(ZP))
IF ((ABS(IP-ZP) <= ZEPS) .AND. (MOD(IP,2) == 1)) THEN
  KPINT= IP
ELSE
  KPINT= ((IP+1)/2)*2+1
ENDIF

!    ---------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EINTER0',1,ZHOOK_HANDLE)
END SUBROUTINE EINTER0
