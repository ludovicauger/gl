! This directive is necessary to stop pre-computing the reciprocal of PCOSLA5
! leads to bad test of adjoint /MH
!OCL NOEVAL
SUBROUTINE LARCHE5(KPROMA,KSTART,KPROF,KFLEV,KLEV,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,PCOLON,PSILON,&
 & PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
 & KROT,PLON5,PLAT5,PO5,PQ5,&
 & PCOSLR5,PCOSLA5,PXX5,PYY5,PZW5,PZA5,PDECO5,P1ST5)  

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMJFH, ONLY : N_VMASS

IMPLICIT NONE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSLR5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSLA5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXX5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PYY5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZW5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZA5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDECO5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P1ST5(KPROMA) 

!     ------------------------------------------------------------------

! Vector MASS unrolling factor

! Temporaries for fast path
REAL(KIND=JPRB) :: ZTMP1(KPROF-KSTART+1+N_VMASS)
REAL(KIND=JPRB) :: ZTMP2(KPROF-KSTART+1+N_VMASS)
REAL(KIND=JPRB) :: ZTMP3(KPROF-KSTART+1+N_VMASS)
REAL(KIND=JPRB) :: ZTMP4(KPROF-KSTART+1+N_VMASS)

INTEGER(KIND=JPIM) :: JROF, JLEN

REAL(KIND=JPRB) :: ZEPS,ZMU5
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCHE5',0,ZHOOK_HANDLE)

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
       & +PSINCO5(JROF,KLEV)*PSINCO5(JROF,KLEV))  
      PCOSLR5(JROF)=MAX(PCOSLR5(JROF),ZEPS)
      PCOSLA5(JROF)=PCOSLR5(JROF)
      PXX5(JROF)=PCOLON(JROF)*PCOSCO5(JROF,KLEV)                    &
       & -PSILON(JROF)*PSINCO5(JROF,KLEV)  
      PYY5(JROF)=PSILON(JROF)*PCOSCO5(JROF,KLEV)&
       & +PCOLON(JROF)*PSINCO5(JROF,KLEV)  
      ZMU5=PSINLA5(JROF,KLEV)
      IF (ABS(ZMU5) >= 1.0_JPRB) THEN
        ZMU5=SIGN(1.0_JPRB,ZMU5)
      ENDIF
      PLAT5(JROF,KLEV)=ASIN(ZMU5)
      PZW5(JROF)=PXX5(JROF)/PCOSLA5(JROF)
      IF (ABS(PZW5(JROF)) >= 1.0_JPRB) THEN
        PZW5(JROF) = SIGN(1.0_JPRB,PZW5(JROF))
      ENDIF
      
      PLON5(JROF,KLEV)=MOD(PI+SIGN(1.0_JPRB,PYY5(JROF))*&
       & (ACOS(PZW5(JROF))-PI),PDEPI)  
      
      PZA5(JROF)=PYY5(JROF)/PCOSLA5(JROF)
      IF (ABS(PZA5(JROF)) >= 1.0_JPRB) THEN
        PZA5(JROF) = SIGN(1.0_JPRB,PZA5(JROF))
      ENDIF
    ENDDO
    
  ELSE  ! Using VMASS lib

    JLEN=KPROF-KSTART+N_VMASS-MOD(KPROF-KSTART,N_VMASS)

    DO JROF=KSTART,KPROF
      PCOSLR5(JROF)=SQRT(PCOSCO5(JROF,KLEV)*PCOSCO5(JROF,KLEV)&
       & +PSINCO5(JROF,KLEV)*PSINCO5(JROF,KLEV))  
      PCOSLR5(JROF)=MAX(PCOSLR5(JROF),ZEPS)
      PCOSLA5(JROF)=PCOSLR5(JROF)
!     ZTMP1(JROF-KSTART+1)=PCOSLR5(JROF)
    ENDDO
!   IF(KPROF-KSTART+1 < JLEN) THEN
!     ZTMP1(KPROF+1:KSTART+JLEN-1)=_ONE_
!   ENDIF
!   CALL VREC(ZTMP0,ZTMP1,JLEN)     ! Not used in order to get bit reproducibility
    DO JROF=KSTART,KPROF
      PXX5(JROF)=PCOLON(JROF)*PCOSCO5(JROF,KLEV)                    &
       & -PSILON(JROF)*PSINCO5(JROF,KLEV)  
      PYY5(JROF)=PSILON(JROF)*PCOSCO5(JROF,KLEV)&
       & +PCOLON(JROF)*PSINCO5(JROF,KLEV)  
      ZMU5=PSINLA5(JROF,KLEV)
      IF (ABS(ZMU5) >= 1.0_JPRB) THEN
        ZMU5=SIGN(1.0_JPRB,ZMU5)
      ENDIF
      ZTMP1(JROF-KSTART+1)=ZMU5
      PZW5(JROF)=PXX5(JROF)/PCOSLA5(JROF)
!     PZW5(JROF)=PXX5(JROF)*ZTMP0(JROF-KSTART+1)
      IF (ABS(PZW5(JROF)) >= 1.0_JPRB) THEN
        PZW5(JROF) = SIGN(1.0_JPRB,PZW5(JROF))
      ENDIF
      ZTMP2(JROF-KSTART+1)=PZW5(JROF)
    ENDDO
    
    IF(KPROF-KSTART+1 < JLEN) THEN
      ZTMP1(KPROF+1:KSTART+JLEN-1)=0.5_JPRB
      ZTMP2(KPROF+1:KSTART+JLEN-1)=0.5_JPRB
    ENDIF
    CALL VASIN(ZTMP3,ZTMP1,JLEN)
    CALL VACOS(ZTMP4,ZTMP2,JLEN)
!   DO JROF=KSTART,KPROF
!     ZTMP3(JROF)=(PI/_TWO_)-ACOS(ZTMP1(JROF))
!     ZTMP4(JROF)=ACOS(ZTMP2(JROF))
!   ENDDO
  
    DO JROF=KSTART,KPROF
      PLAT5(JROF,KLEV)=ZTMP3(JROF-KSTART+1)
      PLON5(JROF,KLEV)=PI+SIGN(1.0_JPRB,PYY5(JROF))*(ZTMP4(JROF-KSTART+1)-PI)
      PZA5(JROF)=PYY5(JROF)/PCOSLA5(JROF)
!     PZA5(JROF)=PYY5(JROF)*ZTMP0(JROF-KSTART+1)
      IF (ABS(PZA5(JROF)) >= 1.0_JPRB) THEN
        PZA5(JROF) = SIGN(1.0_JPRB,PZA5(JROF))
      ENDIF
    ENDDO
  
    CALL JFH_VMOD(PLON5(KSTART,KLEV),PDEPI,KPROF-KSTART+1)
!   DO JROF=KSTART,KPROF
!     PLON5(JROF,KLEV)=MOD(PLON5(JROF,KLEV),PDEPI)
!   ENDDO

  ENDIF
      
  IF (KROT == 1) THEN
    DO JROF=KSTART,KPROF
      PDECO5(JROF)=1.0_JPRB/(1.0_JPRB+PCOPHI5(JROF,KLEV))
      P1ST5(JROF) = 1.0_JPRB/PCOSLA5(JROF)
      PO5(JROF,KLEV)=(PGSQM2(JROF)*PCOSLA5(JROF) &
       & +(1.0_JPRB+PGEMU(JROF)*PSINLA5(JROF,KLEV))&
       & *PCOSCO5(JROF,KLEV)*P1ST5(JROF))*PDECO5(JROF)  
      PQ5(JROF,KLEV)=-(PGEMU(JROF)+PSINLA5(JROF,KLEV))&
       & *PSINCO5(JROF,KLEV)*P1ST5(JROF)*PDECO5(JROF)  
    ENDDO
  ENDIF

ELSE

!        POLE STRETCHING
  CALL ABOR1('LARCHE5:POLE STRETCHING  NOT CODED')  

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCHE5',1,ZHOOK_HANDLE)
END SUBROUTINE LARCHE5

