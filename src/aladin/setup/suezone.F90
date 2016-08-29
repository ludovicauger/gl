SUBROUTINE SUEZONE(YDGEOMETRY)

!**** *SUEZONE * - Routine to initialize parallel environment

!     Purpose.
!     --------
!           Calculation of ALADIN's zone's parameters
!           Calculation of distribution of grid points to processors :
!           Splitting of grid in b direction

!**   Interface.
!     ----------
!        *CALL* *SUEZONE *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        METEO-FRANCE Research Department documentation of the ALADIN

!     Author.
!     -------
!      MPP Group *METEO-FRANCE*
!      Original : 95-12-01

!     Modifications.
!     --------------
!      C. Fischer:01-03-14 ngptota -> ngptot_cap and remove lmessp
!      R. El Khatib : Ergonomic test on NGPTOT_CAP versus NPROMA
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A.Bogatchev   08-Oct-2004 CY29 Cleaning
!      R. El Khatib   03-Oct-2008 Remove penalizing abort on NGPTOT_CAP/NPROMA
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                              and renamed namelists and functions
!                              O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : MYSETB, NPRGPNS  ,NPRGPEW  ,LOUTPUT  ,LMPDIAG 
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IGL, IGL1, IGL2, IGLOFF, IPROCB, JA, JB, JGL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEZONE',0,ZHOOK_HANDLE)

ASSOCIATE(NSTA=>YDGEOMETRY%YRMP%NSTA, NONL=>YDGEOMETRY%YRMP%NONL, NPTRFRSTLAT=>YDGEOMETRY%YRMP%NPTRFRSTLAT, &
 & NFRSTLAT=>YDGEOMETRY%YRMP%NFRSTLAT, NLSTLAT=>YDGEOMETRY%YRMP%NLSTLAT, NPTRFLOFF=>YDGEOMETRY%YRMP%NPTRFLOFF, &
 & NGPTOT_CAP=>YDGEOMETRY%YRGEM%NGPTOT_CAP, &
 & NDLUNL=>YDGEOMETRY%YRDIM%NDLUNL, NDLUXL=>YDGEOMETRY%YRDIM%NDLUXL, NDGLG=>YDGEOMETRY%YRDIM%NDGLG, &
 & NDGSAG=>YDGEOMETRY%YRDIM%NDGSAG, NDGENG=>YDGEOMETRY%YRDIM%NDGENG, &
 & NDGUNL=>YDGEOMETRY%YRDIM%NDGUNL, NDGUXL=>YDGEOMETRY%YRDIM%NDGUXL, &
 & NDLUNG=>YDGEOMETRY%YRDIM%NDLUNG, NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG)

!     ------------------------------------------------------------------

!     Extension  to the E ZONE
DO JB=1,NPRGPEW
  DO JGL=NDGSAG,NDGLG+NPRGPNS-1
    NDLUNL(JGL,JB)   = 0
    NDLUXL(JGL,JB)   = 0
  ENDDO
ENDDO

DO JB=1,NPRGPEW
  DO JGL=1,NDGENG+NPRGPNS-1
    IF (NSTA(JGL,JB) /= -1) THEN
      IF (NSTA(JGL,JB) <= NDLUNG) THEN
        NDLUNL(JGL,JB)=NDLUNG
      ELSEIF (NSTA(JGL,JB) < NDLUXG) THEN
        NDLUNL(JGL,JB)=NSTA(JGL,JB)
      ELSE
        NDLUNL(JGL,JB)=0
      ENDIF

      IF (NSTA(JGL,JB)+NONL(JGL,JB) > NDLUXG) THEN
        NDLUXL(JGL,JB)=NDLUXG
      ELSEIF (NSTA(JGL,JB)+NONL(JGL,JB) > NDLUNG) THEN
        NDLUXL(JGL,JB)=NSTA(JGL,JB)+NONL(JGL,JB)-1
      ELSE
        NDLUXL(JGL,JB)=0
      ENDIF
    ENDIF
  ENDDO
ENDDO

NGPTOT_CAP=0
DO JGL=NDGUNL,NDGUXL
  NGPTOT_CAP=NGPTOT_CAP+NONL(NPTRFLOFF+JGL,MYSETB)
ENDDO

IF (LOUTPUT.AND.LMPDIAG) THEN
  WRITE(UNIT=NULOUT,FMT='('' OUTPUT FROM ROUTINE SUEZONE '')')
  WRITE(UNIT=NULOUT,FMT='(" NGPTOT_CAP = ",I5)')NGPTOT_CAP
  WRITE(UNIT=NULOUT,FMT='('' '')')
  WRITE(UNIT=NULOUT,FMT='('' PARTITIONING INFORMATION '')')
  WRITE(UNIT=NULOUT,FMT='('' '')')
  IPROCB=MIN(32,NPRGPEW)
  WRITE(UNIT=NULOUT,FMT='(17X," SETB=",32(1X,I3))')(JB,JB=1,IPROCB)
  DO JA=1,NPRGPNS
    WRITE(UNIT=NULOUT,FMT='('' '')')
    IGLOFF=NPTRFRSTLAT(JA)
    IGL1=NFRSTLAT(JA)
    IGL2=NLSTLAT(JA)
    DO JGL=IGL1,IGL2
      IGL=IGLOFF+JGL-IGL1
      WRITE(UNIT=NULOUT,FMT='(" SETA=",I3," LAT=",I3," NDLUNL=",&
       & 32(1X,I3))') JA,JGL,(NDLUNL(IGL,JB),JB=1,IPROCB)  
      WRITE(UNIT=NULOUT,FMT='(" SETA=",I3," LAT=",I3," NDLUXL=",&
       & 32(1X,I3))') JA,JGL,(NDLUXL(IGL,JB),JB=1,IPROCB)  
      WRITE(UNIT=NULOUT,FMT='('' '')')
    ENDDO
    WRITE(UNIT=NULOUT,FMT='('' '')')
  ENDDO
  WRITE(UNIT=NULOUT,FMT='('' '')')
  WRITE(UNIT=NULOUT,FMT='('' '')')
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEZONE',1,ZHOOK_HANDLE)
END SUBROUTINE SUEZONE
