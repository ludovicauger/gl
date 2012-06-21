! This directive is necessary to stop pre-computing the reciprocal of PCOSLA5
! leads to bad test of adjoint /MH
!OCL NOEVAL
SUBROUTINE LARCHE5(KPROMA,KSTART,KPROF,KFLEV,KLEV &
                 &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
                 &,PLOCEN,PMUCEN,PCOLON,PSILON &
                 &,PGEMU,PGSQM2,PGECLO,PGESLO &
                 &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
                 &,KROT,PLON5,PLAT5,PO5,PQ5 &
                 &,PCOSLR5,PCOSLA5,PXX5,PYY5,PZW5,PZA5,PDECO5,P1ST5)

#ifdef DOC
!**** *LARCHE5 -  semi-LAgrangian scheme:
!                 Research of the Coordinates (of the medium or origin
!                 point).
!                 Computation of trajectory.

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
!        *CALL* *LARCHE5(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KLEV    - current level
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
!          PCOSCO5  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO5  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA5  - sinus of the interpolation point geographic latitude.
!          PCOPHI5  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.

!        OUTPUT (trajectory):
!          PLON5   - longitude of the interpolation point in the
!                    computational sphere.
!          PLAT5   - latitude of the interpolation point in the
!                    computational sphere.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PCOSLR5 -
!          PCOSLA5 -
!          PXX5    -
!          PYY5    -
!          PZW5    -
!          PZA5    -
!          PDECO5  -
!          P1ST5   -

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCIN.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutine LAGINT0 written by Maurice IMBARD
!        Alain CRAPLET and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMJFH, ONLY : N_VMASS

IMPLICIT NONE

!     ------------------------------------------------------------------

! * INPUT:
INTEGER_M,INTENT(IN)  :: KPROMA
INTEGER_M,INTENT(IN)  :: KSTART
INTEGER_M,INTENT(IN)  :: KPROF
INTEGER_M,INTENT(IN)  :: KFLEV
INTEGER_M,INTENT(IN)  :: KLEV
INTEGER_M,INTENT(IN)  :: KSTTYP
REAL_B,INTENT(IN)     :: PDSTRET
REAL_B,INTENT(IN)     :: PC2M1
REAL_B,INTENT(IN)     :: PC2P1
REAL_B,INTENT(IN)     :: PI
REAL_B,INTENT(IN)     :: PDEPI
REAL_B,INTENT(IN)     :: PLOCEN
REAL_B,INTENT(IN)     :: PMUCEN
REAL_B,INTENT(IN)     :: PCOLON(KPROMA)
REAL_B,INTENT(IN)     :: PSILON(KPROMA)
REAL_B,INTENT(IN)     :: PGEMU (KPROMA)
REAL_B,INTENT(IN)     :: PGSQM2(KPROMA)
REAL_B,INTENT(IN)     :: PGECLO(KPROMA)
REAL_B,INTENT(IN)     :: PGESLO(KPROMA)
! ------- (trajectory) ---------------------------
REAL_B,INTENT(IN)     :: PCOSCO5(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PSINCO5(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PSINLA5(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PCOPHI5(KPROMA,KFLEV)
INTEGER_M,INTENT(IN)  :: KROT
! ------------------------------------------------

! * OUTPUT (trajectory):
REAL_B,INTENT(OUT)    :: PCOSLR5(KPROMA)
REAL_B,INTENT(OUT)    :: PCOSLA5(KPROMA)
REAL_B,INTENT(OUT)    :: PXX5(KPROMA)
REAL_B,INTENT(OUT)    :: PYY5(KPROMA)
REAL_B,INTENT(OUT)    :: PZW5(KPROMA)
REAL_B,INTENT(OUT)    :: PZA5(KPROMA)
REAL_B,INTENT(OUT)    :: PDECO5(KPROMA)
REAL_B,INTENT(OUT)    :: P1ST5(KPROMA)
REAL_B,INTENT(OUT)    :: PLAT5(KPROMA,KFLEV)
REAL_B,INTENT(OUT)    :: PLON5(KPROMA,KFLEV)
REAL_B,INTENT(OUT)    :: PO5(KPROMA,KFLEV)
REAL_B,INTENT(OUT)    :: PQ5(KPROMA,KFLEV)

!     ------------------------------------------------------------------

! Vector MASS unrolling factor

! * LOCAL REAL ARRAYS:
! Temporaries for fast path
REAL_B :: ZTMP0(KPROF-KSTART+N_VMASS)
REAL_B :: ZTMP1(KPROF-KSTART+N_VMASS)
REAL_B :: ZTMP2(KPROF-KSTART+N_VMASS)
REAL_B :: ZTMP3(KPROF-KSTART+N_VMASS)
REAL_B :: ZTMP4(KPROF-KSTART+N_VMASS)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JROF, JLEN

! * LOCAL REAL SCALARS:
REAL_B :: ZEPS,ZMU5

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


ZEPS=1.E-14_JPRB

IF(KSTTYP == 1.AND.ABS(PC2M1) < ZEPS) THEN

!        NO POLE STRETCHING, NO POLE TILTING.

  IF(N_VMASS <= 0) THEN  ! Not using VMASS lib

    DO JROF=KSTART,KPROF
      PCOSLR5(JROF)=SQRT(PCOSCO5(JROF,KLEV)*PCOSCO5(JROF,KLEV)&
       &+PSINCO5(JROF,KLEV)*PSINCO5(JROF,KLEV))
      PCOSLR5(JROF)=MAX(PCOSLR5(JROF),ZEPS)
      PCOSLA5(JROF)=PCOSLR5(JROF)
      PXX5(JROF)=PCOLON(JROF)*PCOSCO5(JROF,KLEV)&                    
       &-PSILON(JROF)*PSINCO5(JROF,KLEV)
      PYY5(JROF)=PSILON(JROF)*PCOSCO5(JROF,KLEV)&
       &+PCOLON(JROF)*PSINCO5(JROF,KLEV)
      ZMU5=PSINLA5(JROF,KLEV)
      IF (ABS(ZMU5) >= _ONE_) THEN
        ZMU5=SIGN(_ONE_,ZMU5)
      ENDIF
      PLAT5(JROF,KLEV)=ASIN(ZMU5)
      PZW5(JROF)=PXX5(JROF)/PCOSLA5(JROF)
      IF (ABS(PZW5(JROF)) >= _ONE_) THEN
        PZW5(JROF) = SIGN(_ONE_,PZW5(JROF))
      ENDIF
      
      PLON5(JROF,KLEV)=MOD(PI+SIGN(_ONE_,PYY5(JROF))*&
       & (ACOS(PZW5(JROF))-PI),PDEPI)
      
      PZA5(JROF)=PYY5(JROF)/PCOSLA5(JROF)
      IF (ABS(PZA5(JROF)) >= _ONE_) THEN
        PZA5(JROF) = SIGN(_ONE_,PZA5(JROF))
      ENDIF
    ENDDO
    
  ELSE  ! Using VMASS lib

    JLEN=KPROF-KSTART+N_VMASS-MOD(KPROF-KSTART,N_VMASS)

    DO JROF=KSTART,KPROF
      PCOSLR5(JROF)=SQRT(PCOSCO5(JROF,KLEV)*PCOSCO5(JROF,KLEV)&
       &+PSINCO5(JROF,KLEV)*PSINCO5(JROF,KLEV))
      PCOSLR5(JROF)=MAX(PCOSLR5(JROF),ZEPS)
      PCOSLA5(JROF)=PCOSLR5(JROF)
!     ZTMP1(JROF-KSTART+1)=PCOSLR5(JROF)
    ENDDO
!   IF(KPROF-KSTART+1 < JLEN) THEN
!     ZTMP1(KPROF+1:KSTART+JLEN-1)=_ONE_
!   ENDIF
!   CALL VREC(ZTMP0,ZTMP1,JLEN)     ! Not used in order to get bit reproducibility
    DO JROF=KSTART,KPROF
      PXX5(JROF)=PCOLON(JROF)*PCOSCO5(JROF,KLEV)&                    
       &-PSILON(JROF)*PSINCO5(JROF,KLEV)
      PYY5(JROF)=PSILON(JROF)*PCOSCO5(JROF,KLEV)&
       &+PCOLON(JROF)*PSINCO5(JROF,KLEV)
      ZMU5=PSINLA5(JROF,KLEV)
      IF (ABS(ZMU5) >= _ONE_) THEN
        ZMU5=SIGN(_ONE_,ZMU5)
      ENDIF
      ZTMP1(JROF-KSTART+1)=ZMU5
      PZW5(JROF)=PXX5(JROF)/PCOSLA5(JROF)
!     PZW5(JROF)=PXX5(JROF)*ZTMP0(JROF-KSTART+1)
      IF (ABS(PZW5(JROF)) >= _ONE_) THEN
        PZW5(JROF) = SIGN(_ONE_,PZW5(JROF))
      ENDIF
      ZTMP2(JROF-KSTART+1)=PZW5(JROF)
    ENDDO
    
    IF(KPROF-KSTART+1 < JLEN) THEN
      ZTMP1(KPROF+1:KSTART+JLEN-1)=_HALF_
      ZTMP2(KPROF+1:KSTART+JLEN-1)=_HALF_
    ENDIF
    CALL VASIN(ZTMP3,ZTMP1,JLEN)
    CALL VACOS(ZTMP4,ZTMP2,JLEN)
!   DO JROF=KSTART,KPROF
!     ZTMP3(JROF)=(PI/_TWO_)-ACOS(ZTMP1(JROF))
!     ZTMP4(JROF)=ACOS(ZTMP2(JROF))
!   ENDDO
  
    DO JROF=KSTART,KPROF
      PLAT5(JROF,KLEV)=ZTMP3(JROF-KSTART+1)
      PLON5(JROF,KLEV)=PI+SIGN(_ONE_,PYY5(JROF))*(ZTMP4(JROF-KSTART+1)-PI)
      PZA5(JROF)=PYY5(JROF)/PCOSLA5(JROF)
!     PZA5(JROF)=PYY5(JROF)*ZTMP0(JROF-KSTART+1)
      IF (ABS(PZA5(JROF)) >= _ONE_) THEN
        PZA5(JROF) = SIGN(_ONE_,PZA5(JROF))
      ENDIF
    ENDDO
  
    CALL JFH_VMOD(PLON5(KSTART,KLEV),PDEPI,KPROF-KSTART+1)
!   DO JROF=KSTART,KPROF
!     PLON5(JROF,KLEV)=MOD(PLON5(JROF,KLEV),PDEPI)
!   ENDDO

  ENDIF
      
  IF (KROT == 1) THEN
    DO JROF=KSTART,KPROF
      PDECO5(JROF)=_ONE_/(_ONE_+PCOPHI5(JROF,KLEV))
      P1ST5(JROF) = _ONE_/PCOSLA5(JROF)
      PO5(JROF,KLEV)=(PGSQM2(JROF)*PCOSLA5(JROF) &
       &+(_ONE_+PGEMU(JROF)*PSINLA5(JROF,KLEV))&
       &*PCOSCO5(JROF,KLEV)*P1ST5(JROF))*PDECO5(JROF)
      PQ5(JROF,KLEV)=-(PGEMU(JROF)+PSINLA5(JROF,KLEV))&
       &*PSINCO5(JROF,KLEV)*P1ST5(JROF)*PDECO5(JROF)
    ENDDO
  ENDIF

ELSE

!        POLE STRETCHING
  CALL ABOR1('LARCHE5:POLE STRETCHING  NOT CODED')  

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LARCHE5



