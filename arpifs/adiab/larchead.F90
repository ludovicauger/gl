! This directive is necessary to stop pre-computing the reciprocal of ZCOSLA5
! leads to bad test of adjoint /MH
!OCL NOEVAL
SUBROUTINE LARCHEAD(KPROMA,KSTART,KPROF,KFLEV,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,PCOLON,PSILON,&
 & PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
 & KROT,PLON,PLAT,PO,PQ,&
 & PLON5,PLAT5,PO5,PQ5)  

#ifdef DOC
!**** *LARCHEAD - semi-LAgrangian scheme:   (adjoint version)
!                 Research of the Coordinates (of the medium or origin
!                 point).

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.

!**   Interface.
!     ----------
!        *CALL* *LARCHEAD(........)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PLOCEN  - geographic longitude of the stretching pole.
!          PMUCEN  - sinus of the geographic latitude of the stretching
!                    pole.
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
!          PLON    - longitude of the interpolation point in the
!                    work sphere.
!          PLAT    - latitude of the interpolation point in the
!                    work sphere.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
! ----------------------- trajectory variables -------------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA5 - sinus of the interpolation point geographic latitude.
!          PCOPHI5 - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
! ----------------------------------------------------------------------
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.

!        OUTPUT:
! ----------------------- trajectory variables -------------------------
!          PLON5   - longitude of the interpolation point in the
!                    work sphere.
!          PLAT5   - latitude of the interpolation point in the
!                    work sphere.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
! ----------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD, LARCIN2AD

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 98/10/20
!      Modified 00-06-13 by C. Temperton: More careful treatment of    
!                  strange angles (to match modifications in LARCHETL).
!      Modified 00-11-10 by C. Temperton: bugfix (compatibility with TL)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif
!     INPUT:

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)                  :: PDSTRET ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)                  :: PC2P1 ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)                  :: PLOCEN ! Argument NOT used
REAL(KIND=JPRB)                  :: PMUCEN ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)                  :: PGECLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGESLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ5(KPROMA,KFLEV) 
!     OUTPUT:
!     INPUT/OUTPUT:
INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZCOSLA5(KPROMA)
REAL(KIND=JPRB) :: ZXX5(KPROMA)
REAL(KIND=JPRB) :: ZYY5(KPROMA)
REAL(KIND=JPRB) :: ZZW5(KPROMA)
REAL(KIND=JPRB) :: ZZA5(KPROMA)
REAL(KIND=JPRB) :: ZCOSLR5(KPROMA)
REAL(KIND=JPRB) :: ZCOSLR(KPROMA)
REAL(KIND=JPRB) :: ZDECO5(KPROMA)
REAL(KIND=JPRB) :: Z1ST5(KPROMA)
REAL(KIND=JPRB) :: Z1ST, ZCOSLA,  &
 & ZDECO, ZEPS,  &
 & ZMU, &
 & ZXX, ZYY, ZZA, &
 & ZZW  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "larche5.intfb.h"

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCHEAD',0,ZHOOK_HANDLE)
ZEPS=1.E-14_JPRB

IF(KSTTYP == 1.AND.ABS(PC2M1) < ZEPS) THEN

!        POLE STRETCHING, NO POLE TILTING.

  DO JLEV=1,KFLEV

    CALL LARCHE5(KPROMA,KSTART,KPROF,KFLEV,JLEV,&
     & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
     & PLOCEN,PMUCEN,PCOLON,PSILON,&
     & PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
     & KROT,PLON5,PLAT5,PO5,PQ5,&
     & ZCOSLR5,ZCOSLA5,ZXX5,ZYY5,ZZW5,ZZA5,ZDECO5,Z1ST5)  

    ZCOSLR(:) = 0.0_JPRB

    IF (KROT == 1) THEN
      DO JROF=KSTART,KPROF

        PSINLA(JROF,JLEV)=PSINLA(JROF,JLEV)&
         & -PSINCO5(JROF,JLEV)*Z1ST5(JROF)*ZDECO5(JROF)*PQ(JROF,JLEV)  
        ZDECO=-(PGEMU(JROF)+PSINLA5(JROF,JLEV))*&
         & PSINCO5(JROF,JLEV)*Z1ST5(JROF)*PQ(JROF,JLEV)  
        Z1ST=-(PGEMU(JROF)+PSINLA5(JROF,JLEV))*&
         & PSINCO5(JROF,JLEV)*ZDECO5(JROF)*PQ(JROF,JLEV)  
        PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)&
         & -(PGEMU(JROF)+PSINLA5(JROF,JLEV))&
         & *Z1ST5(JROF)*ZDECO5(JROF)*PQ(JROF,JLEV)  
        ZDECO=ZDECO+(PGSQM2(JROF)*ZCOSLR5(JROF) &
         & +(1.0_JPRB+PGEMU(JROF)*PSINLA5(JROF,JLEV))&
         & *PCOSCO5(JROF,JLEV)*Z1ST5(JROF))*PO(JROF,JLEV)  
        ZCOSLR(JROF)=ZCOSLR(JROF)+ZDECO5(JROF)*PGSQM2(JROF)*PO(JROF,JLEV)
        Z1ST=Z1ST+ZDECO5(JROF)*(1.0_JPRB+PGEMU(JROF)*PSINLA5(JROF,JLEV))&
         & *PCOSCO5(JROF,JLEV)*PO(JROF,JLEV)  
        PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)&
         & +ZDECO5(JROF)*Z1ST5(JROF)*(1.0_JPRB+PGEMU(JROF)*&
         & PSINLA5(JROF,JLEV))*PO(JROF,JLEV)  
        PSINLA(JROF,JLEV)=PSINLA(JROF,JLEV)&
         & +ZDECO5(JROF)*Z1ST5(JROF)*PCOSCO5(JROF,JLEV)*PGEMU(JROF)&
         & *PO(JROF,JLEV)  
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)-ZDECO5(JROF)*ZDECO5(JROF)*ZDECO
        ZCOSLR(JROF)=ZCOSLR(JROF)-Z1ST5(JROF)*Z1ST5(JROF)*Z1ST
        PO(JROF,JLEV)=0.0_JPRB
        PQ(JROF,JLEV)=0.0_JPRB
      ENDDO
    ENDIF

    DO JROF=KSTART,KPROF

      IF (ABS(ZZA5(JROF)) >= SQRT(0.5_JPRB)) THEN
        ZZW = -PLON(JROF,JLEV)/ZZA5(JROF)
        ZXX = ZZW/ZCOSLA5(JROF)
        ZCOSLA = -(ZXX5(JROF)*ZZW/ZCOSLA5(JROF))/ZCOSLA5(JROF)
        PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)+PCOLON(JROF)*ZXX
        PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)-PSILON(JROF)*ZXX
      ELSE
        ZZA = PLON(JROF,JLEV)/ZZW5(JROF)
        ZYY = ZZA/ZCOSLA5(JROF)
        ZCOSLA = -(ZYY5(JROF)*ZZA/ZCOSLA5(JROF))/ZCOSLA5(JROF)
        PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)+PSILON(JROF)*ZYY
        PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)+PCOLON(JROF)*ZYY
      ENDIF

      ZMU=PLAT(JROF,JLEV)/ZCOSLA5(JROF)
        
      PSINLA(JROF,JLEV)=PSINLA(JROF,JLEV)+ZMU
      ZCOSLR(JROF)=ZCOSLR(JROF)+ZCOSLA
      PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)+PCOSCO5(JROF,JLEV)*&
       & ZCOSLR(JROF)/ZCOSLR5(JROF)  
      PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)+PSINCO5(JROF,JLEV)*&
       & ZCOSLR(JROF)/ZCOSLR5(JROF)  
      PLON(JROF,JLEV)=0.0_JPRB
      PLAT(JROF,JLEV)=0.0_JPRB

    ENDDO
  ENDDO

ELSEIF(KSTTYP == 1.AND.ABS(PC2M1) >= ZEPS) THEN

!        POLE STRETCHING, NO POLE TILTING.   !!!!! TEMPORARILY SUPPRESSED !!!!

  CALL ABOR1('LARCHEAD:POLE STRETCHING NOT CODED')  

ELSEIF(KSTTYP == 2) THEN

!        POLE STRETCHING AND TILTING. **** AD NOT YET DONE FOR THIS CASE ****

  CALL ABOR1('LARCHEAD:POLE STRETCHING AND TILTING NOT CODED')  

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCHEAD',1,ZHOOK_HANDLE)
END SUBROUTINE LARCHEAD
