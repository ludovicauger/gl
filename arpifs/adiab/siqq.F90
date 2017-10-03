SUBROUTINE SIQQ(YDGEOMETRY,YDDYN,KLEV,KLON,KNLON,PIN,POUT)

!**** *SIQQ* - Semi-implicit scheme: compute QQstar X

!     Purpose.
!     --------
!           Semi-implicit scheme: compute QQstar X
!           This routine is called in the linear system of NHQE model

!**   Interface.
!     ----------
!        *CALL* *SIQQ(...)

!        Explicit arguments :
!        --------------------
!        * INPUT:
!          YDGEOMETRY    : structure containing geometry
!          YDDYN         : structure containing dynamics
!          KLEV,KLON     : couple of dimensions; ex: (NPROMA,1) for grid-point array; (1,NFLEVG) for spectral array
!          KNLON         : number of vertical columns treated
!          PIN           : input array

!        * OUTPUT:
!          POUT          : output array

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation (IDSI)

!     Author.
!     -------
!      K. Yessad (METEO-FRANCE/CNRM/GMAP)
!      Original : march 2017

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMDYN   , ONLY : TDYN
USE YOMVERT  , ONLY : VP00,TOPPRES

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TDYN)        ,INTENT(IN)    :: YDDYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KNLON
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZQSTAR(YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: IDT, JLEV, JLON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SIQQ',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

! * Compute ZQSTAR:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV)
DO JLEV=1,YDGEOMETRY%YRDIMV%NFLEVG
  ZQSTAR(JLEV)=YDDYN%SILNPR(JLEV)-2.0_JPRB*YDDYN%SIALPH(JLEV)
ENDDO
!$OMP END PARALLEL DO
IF(YDGEOMETRY%YRVAB%VAH(0)+YDGEOMETRY%YRVAB%VBH(0)*VP00 <= TOPPRES) ZQSTAR(1)=0.0_JPRB

! * Multiply by ZQSTAR:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLON,JLEV,IDT)
  DO JLON=1,KNLON
    DO JLEV=1,YDGEOMETRY%YRDIMV%NFLEVG
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      POUT(IDT)=ZQSTAR(JLEV)*PIN(IDT)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SIQQ',1,ZHOOK_HANDLE)
END SUBROUTINE SIQQ
