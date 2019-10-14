! This directive is necessary to stop pre-computing the reciprocal of PCOSLA5
! leads to bad test of adjoint /MH
!OCL NOEVAL
SUBROUTINE LARCHE5(YDTCCO,YDTSCO,KPROMA,KSTART,KPROF,KFLEV,KLEV,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,YDGSGEOM,YDCSGEOM,&
 & PSCO5,KROT,PCCO5,&
 & PCOSLR5,PCOSLA5,PCOSL25,PXX5,PYY5,PZW5,PZA5,PDECO5,P1ST5,&
 & PFACT5,PZSINLA5,PZCOSLA5,PZSILON5,&
 & PZY5,PZX5,PDI5,PZZ5,PZP5,P1STT5,PRP5,PRQ5,PCA5,PSA5)  

!**** *LARCHE5 -  semi-LAgrangian scheme:
!                 Research of the Coordinates (of the medium or origin point).
!                 Version of LARCHE for computation of trajectory.

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.

!       The differences with LARCHE are the following ones:
!       - treatment of one level (KLEV).
!       - Some variables which are local in LARCHE become
!         output dummy arguments in LARCHE5: 
!         PCOSLR5,PCOSLA5,PCOSL25,PXX5,PYY5,PZW5,PZA5,PDECO5,P1ST5,
!         PFACT5,PZSINLA5,PZCOSLA5,PZSILON5,
!         PZY5,PZX5,PDI5,PZZ5,PZP5,P1STT5,PRP5,PRQ5,PCA5,PSA5.
!       - Separation of the cases "no tilting, c=1" and
!         "no tilting, c>1" only for optimisations (this
!         type of optimisation could be done also in LARCHE).

!**   Interface.
!     ----------
!        *CALL* *LARCHE5(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KSTART   - first element of arrays where computations are performed.
!          KPROF    - depth of work.
!          KFLEV    - vertical dimension.
!          KLEV     - current level.
!          KSTTYP   - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET  - 2*c (where c is the stretching factor).
!          PC2M1    - c*c-1.
!          PC2P1    - c*c+1.
!          PI       - number PI
!          PDEPI    - 2 * PI
!          PLOCEN   - geographic longitude of the stretching pole.
!          PMUCEN   - sinus of the geographic latitude of the stretching pole.
!          YDGSGEOM - grid point geometry.
!          YDCSGEOM - computational sphere geometry.
!          PSCO5    - information about geographic position of interpol. point.
!          KROT     - KROT=1: computation of the elements po and pq
!                     of the wind displacement matrix.
!                     KROT=0: no computation.

!        OUTPUT (trajectory):
!          PCCO5    - information about comput. space position of interpol. point.
!          And some intermediate quantities which are local variables
!          (or not computed at all) in LARCHE.
!          PCOSLR5  -
!          PCOSLA5  -
!          PCOSL25  -
!          PXX5     -
!          PYY5     -
!          PZW5     -
!          PZA5     -
!          PDECO5   -
!          P1ST5    -
!          PFACT5   -
!          PZSINLA5 - sin(PCCO5(.,.,YYTCCO%M_RLAT)) in all cases (including tilting/stretching)
!                     (sinus of the interpol point lat in the comput. sphere)
!          PZCOSLA5 - cos(PCCO5(.,.,YYTCCO%M_RLAT)) in all cases (including tilting/stretching)
!                     (cosinus of the interpol point lat in the comput. sphere)
!          PZSILON5 - sin(PCCO5(.,.,YYTCCO%M_RLON)) in all cases (including tilting/stretching)
!                     (sinus of the interpol point lon in the comput. sphere)
!          PZY5     -
!          PZX5     -
!          PDI5     -
!          PZZ5     -
!          PZP5     -
!          P1STT5   -
!          PRP5     -
!          PRQ5     -
!          PCA5     -
!          PSA5     -

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCHETL and LARCHEAD.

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
!        K. Yessad: Aug 2005 : code AD+TL for variable mesh.
!        K. Yessad (Sep 2008): update comments + cleanings.
!        K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!        K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!        G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TCSGEOM
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1    , ONLY : JPIM, JPRB
USE YOMHOOK     , ONLY : LHOOK, DR_HOOK
USE YOMCSGEOM   , ONLY : TCSGEOM
USE YOMGSGEOM   , ONLY : TGSGEOM
USE YOMJFH      , ONLY : N_VMASS
USE INTDYNSL_MOD, ONLY : TSCO,TCCO
USE LARCHE_HLP  , ONLY : JFH_VMOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCCO)        ,INTENT(IN)    :: YDTCCO
TYPE(TSCO)        ,INTENT(IN)    :: YDTSCO
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCO5(KPROMA,KFLEV,YDTSCO%NDIM)
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCCO5(KPROMA,KFLEV,YDTCCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSLR5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSLA5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSL25(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXX5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PYY5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZW5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZA5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDECO5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P1ST5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFACT5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZSINLA5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZCOSLA5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZSILON5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZY5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZX5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDI5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZ5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZP5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P1STT5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRP5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRQ5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCA5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSA5(KPROMA) 

!     ------------------------------------------------------------------

! Temporaries for fast path
REAL(KIND=JPRB) :: ZTMP1(KPROF-KSTART+1)
REAL(KIND=JPRB) :: ZTMP2(KPROF-KSTART+1)
REAL(KIND=JPRB) :: ZTMP3(KPROF-KSTART+1)
REAL(KIND=JPRB) :: ZTMP4(KPROF-KSTART+1)

INTEGER(KIND=JPIM) :: JROF, JLEN

REAL(KIND=JPRB) :: ZCOSCO,ZSINCO,ZPSLAP,ZPCLAP,ZPSLOP,ZPCLOP
REAL(KIND=JPRB) :: ZEPS1,ZEPS,ZMU5

LOGICAL         :: LLSTR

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
!              PCCO(.,.,YYTCCO%M_RQX)= ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PCCO(.,.,YYTCCO%M_RQY)= (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------

! K.Y.: definition of LLSTR (c>1) must be the same everywhere in the code.
ZEPS1=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(0.5_JPRB*PDSTRET-1.0_JPRB)>ZEPS1)

ZEPS=1.E-14_JPRB

IF(KSTTYP == 1.AND.(.NOT.LLSTR)) THEN

!        NO POLE STRETCHING, NO POLE TILTING.

  IF(N_VMASS <= 0) THEN  ! Not using VMASS lib

    DO JROF=KSTART,KPROF
      PCOSLR5(JROF)=SQRT(PSCO5(JROF,KLEV,YDTSCO%M_COSCO)*PSCO5(JROF,KLEV,YDTSCO%M_COSCO)&
       & +PSCO5(JROF,KLEV,YDTSCO%M_SINCO)*PSCO5(JROF,KLEV,YDTSCO%M_SINCO))  
      PCOSLR5(JROF)=MAX(PCOSLR5(JROF),ZEPS)
      PCOSLA5(JROF)=PCOSLR5(JROF)
      PXX5(JROF)=YDCSGEOM%RCOLON(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_COSCO)&
       & -YDCSGEOM%RSILON(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_SINCO)  
      PYY5(JROF)=YDCSGEOM%RSILON(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_COSCO)&
       & +YDCSGEOM%RCOLON(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_SINCO)  
      ZMU5=PSCO5(JROF,KLEV,YDTSCO%M_SINLA)
      IF (ABS(ZMU5) >= 1.0_JPRB) THEN
        ZMU5=SIGN(1.0_JPRB,ZMU5)
      ENDIF
      PCCO5(JROF,KLEV,YDTCCO%M_RLAT)=ASIN(ZMU5)
      PZW5(JROF)=PXX5(JROF)/PCOSLA5(JROF)
      IF (ABS(PZW5(JROF)) >= 1.0_JPRB) THEN
        PZW5(JROF) = SIGN(1.0_JPRB,PZW5(JROF))
      ENDIF
      
      PCCO5(JROF,KLEV,YDTCCO%M_RLON)=MOD(PI+SIGN(1.0_JPRB,PYY5(JROF))*&
       & (ACOS(PZW5(JROF))-PI),PDEPI)  
      
      PZA5(JROF)=PYY5(JROF)/PCOSLA5(JROF)
      IF (ABS(PZA5(JROF)) >= 1.0_JPRB) THEN
        PZA5(JROF) = SIGN(1.0_JPRB,PZA5(JROF))
      ENDIF
    ENDDO
    
  ELSE  ! Using VMASS lib

    JLEN=KPROF-KSTART+1

    DO JROF=KSTART,KPROF
      PCOSLR5(JROF)=SQRT(PSCO5(JROF,KLEV,YDTSCO%M_COSCO)*PSCO5(JROF,KLEV,YDTSCO%M_COSCO)&
       & +PSCO5(JROF,KLEV,YDTSCO%M_SINCO)*PSCO5(JROF,KLEV,YDTSCO%M_SINCO))  
      PCOSLR5(JROF)=MAX(PCOSLR5(JROF),ZEPS)
      PCOSLA5(JROF)=PCOSLR5(JROF)
!     ZTMP1(JROF-KSTART+1)=PCOSLR5(JROF)
    ENDDO
!   CALL VREC(ZTMP0,ZTMP1,JLEN) ! Not used in order to get bit reproducibility
    DO JROF=KSTART,KPROF
      PXX5(JROF)=YDCSGEOM%RCOLON(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_COSCO)&
       & -YDCSGEOM%RSILON(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_SINCO)  
      PYY5(JROF)=YDCSGEOM%RSILON(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_COSCO)&
       & +YDCSGEOM%RCOLON(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_SINCO)  
      ZMU5=PSCO5(JROF,KLEV,YDTSCO%M_SINLA)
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
    
    CALL VASIN(ZTMP3,ZTMP1,JLEN)
    CALL VACOS(ZTMP4,ZTMP2,JLEN)
!   DO JROF=KSTART,KPROF
!     ZTMP3(JROF)=(PI/_TWO_)-ACOS(ZTMP1(JROF))
!     ZTMP4(JROF)=ACOS(ZTMP2(JROF))
!   ENDDO
  
    DO JROF=KSTART,KPROF
      PCCO5(JROF,KLEV,YDTCCO%M_RLAT)=ZTMP3(JROF-KSTART+1)
      PCCO5(JROF,KLEV,YDTCCO%M_RLON)=PI+SIGN(1.0_JPRB,PYY5(JROF))*(ZTMP4(JROF-KSTART+1)-PI)
      PZA5(JROF)=PYY5(JROF)/PCOSLA5(JROF)
!     PZA5(JROF)=PYY5(JROF)*ZTMP0(JROF-KSTART+1)
      IF (ABS(PZA5(JROF)) >= 1.0_JPRB) THEN
        PZA5(JROF) = SIGN(1.0_JPRB,PZA5(JROF))
      ENDIF
    ENDDO
  
    CALL JFH_VMOD(PCCO5(KSTART,KLEV,YDTCCO%M_RLON),PDEPI,KPROF-KSTART+1)
!   DO JROF=KSTART,KPROF
!     PCCO5(JROF,KLEV,YYTCCO%M_RLON)=MOD(PCCO5(JROF,KLEV,YYTCCO%M_RLON),PDEPI)
!   ENDDO

  ENDIF
      
  IF (KROT == 1) THEN
    DO JROF=KSTART,KPROF
      PDECO5(JROF)=1.0_JPRB/(1.0_JPRB+PSCO5(JROF,KLEV,YDTSCO%M_COPHI))
      P1ST5(JROF) = 1.0_JPRB/PCOSLA5(JROF)
      PCCO5(JROF,KLEV,YDTCCO%M_RQX)=(YDGSGEOM%GSQM2(JROF)*PCOSLA5(JROF)&
       & +(1.0_JPRB+YDGSGEOM%GEMU(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_SINLA))&
       & *PSCO5(JROF,KLEV,YDTSCO%M_COSCO)*P1ST5(JROF))*PDECO5(JROF)  
      PCCO5(JROF,KLEV,YDTCCO%M_RQY)=-(YDGSGEOM%GEMU(JROF)+PSCO5(JROF,KLEV,YDTSCO%M_SINLA))&
       & *PSCO5(JROF,KLEV,YDTSCO%M_SINCO)*P1ST5(JROF)*PDECO5(JROF)  
    ENDDO
  ENDIF

ELSEIF(KSTTYP == 1.AND.LLSTR) THEN

  !        STRETCHING, NO POLE TILTING.

  ! Remark: this code is also valid for the case ksttyp=1, c=1.

  IF(N_VMASS <= 0) THEN  ! Not using VMASS lib

    DO JROF=KSTART,KPROF
      PCOSLR5(JROF)=SQRT(PSCO5(JROF,KLEV,YDTSCO%M_COSCO)*PSCO5(JROF,KLEV,YDTSCO%M_COSCO)&
       & +PSCO5(JROF,KLEV,YDTSCO%M_SINCO)*PSCO5(JROF,KLEV,YDTSCO%M_SINCO))  
      PCOSLR5(JROF)=MAX(PCOSLR5(JROF),ZEPS)

      PFACT5(JROF)=PDSTRET/(PC2P1-PC2M1*PSCO5(JROF,KLEV,YDTSCO%M_SINLA))
      ZCOSCO=PSCO5(JROF,KLEV,YDTSCO%M_COSCO)*PFACT5(JROF)
      ZSINCO=PSCO5(JROF,KLEV,YDTSCO%M_SINCO)*PFACT5(JROF)

      PCOSLA5(JROF)=PCOSLR5(JROF)*PFACT5(JROF)
      PZSINLA5(JROF)=&
       & (PC2P1*PSCO5(JROF,KLEV,YDTSCO%M_SINLA)-PC2M1)/(PC2P1-PC2M1*PSCO5(JROF,KLEV,YDTSCO%M_SINLA))
      PXX5(JROF)=YDCSGEOM%RCOLON(JROF)*ZCOSCO-YDCSGEOM%RSILON(JROF)*ZSINCO  
      PYY5(JROF)=YDCSGEOM%RSILON(JROF)*ZCOSCO+YDCSGEOM%RCOLON(JROF)*ZSINCO
      ZMU5=PZSINLA5(JROF)
      IF (ABS(ZMU5) >= 1.0_JPRB) THEN
        ! * bound PZSINLA5 and ZMU5 in [-1,1].
        ZMU5=SIGN(1.0_JPRB,ZMU5)
        PZSINLA5(JROF)=ZMU5
      ENDIF
      PCCO5(JROF,KLEV,YDTCCO%M_RLAT)=ASIN(ZMU5)
      ! * Provides cos(pcco5(.,.,YYTCCO%M_RLAT)) in [0,1], we then prevent to have 0
      !   and we keep cos(pcco5(.,.,YYTCCO%M_RLAT)) in [zeps,1] to avoid divisions by zero.
      PZCOSLA5(JROF)=MAX(COS(PCCO5(JROF,KLEV,YDTCCO%M_RLAT)),ZEPS)

      PZW5(JROF)=PXX5(JROF)/PCOSLA5(JROF)
      IF (ABS(PZW5(JROF)) >= 1.0_JPRB) THEN
        PZW5(JROF) = SIGN(1.0_JPRB,PZW5(JROF))
      ENDIF

      ! * this is equivalent to the expression
      !   " pcco5(.,.,YYTCCO%M_RLON)=mod(pi+sign(1,pyy5)*(acos(pzw5)-pi),2*pi) "
      !   but more understandable.
      !   Provides sin(pcco5(.,.,YYTCCO%M_RLON)) in [-1,1]; we then prevent to have 0
      !   and we keep abs(sin(pcco5(.,.,YYTCCO%M_RLON))) in [zeps,1] to avoid divisions by zero.
      IF (PYY5(JROF) >= 0) THEN
        ! * in this case pcco5(.,.,YYTCCO%M_RLON) is in [0,pi] and sin(pcco5(.,.,YYTCCO%M_RLON)) is in [0,1].
        PCCO5(JROF,KLEV,YDTCCO%M_RLON)=ACOS(PZW5(JROF))
        PZSILON5(JROF)=MAX(ZEPS,SIN(PCCO5(JROF,KLEV,YDTCCO%M_RLON)))
      ELSE
        ! * in this case pcco5(.,.,YYTCCO%M_RLON) is either 0 or in ]pi,2*pi[
        !   and sin(pcco5(.,.,YYTCCO%M_RLON)) is in [-1,0].
        PCCO5(JROF,KLEV,YDTCCO%M_RLON)=MOD(PDEPI-ACOS(PZW5(JROF)),PDEPI)
        PZSILON5(JROF)=-MAX(ZEPS,-SIN(PCCO5(JROF,KLEV,YDTCCO%M_RLON)))
      ENDIF
    ENDDO

  ELSE  ! Using VMASS lib

    ! Not yet coded.
    CALL ABOR1(' LARCHE5: VMASS lib not yet coded with c>1')

  ENDIF
      
  IF (KROT == 1) THEN
    DO JROF=KSTART,KPROF
      PDECO5(JROF)=1.0_JPRB/(1.0_JPRB+PSCO5(JROF,KLEV,YDTSCO%M_COPHI))
      P1ST5(JROF) = 1.0_JPRB/PCOSLR5(JROF)
      PCCO5(JROF,KLEV,YDTCCO%M_RQX)=(YDGSGEOM%GSQM2(JROF)*PCOSLR5(JROF)&
       & +(1.0_JPRB+YDGSGEOM%GEMU(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_SINLA))&
       & *PSCO5(JROF,KLEV,YDTSCO%M_COSCO)*P1ST5(JROF))*PDECO5(JROF)
      PCCO5(JROF,KLEV,YDTCCO%M_RQY)=-(YDGSGEOM%GEMU(JROF)+PSCO5(JROF,KLEV,YDTSCO%M_SINLA))&
       & *PSCO5(JROF,KLEV,YDTSCO%M_SINCO)*P1ST5(JROF)*PDECO5(JROF)
    ENDDO
  ENDIF

ELSEIF(KSTTYP == 2) THEN

  !        TILTING

  ZPSLAP = PMUCEN
  ZPCLAP = SQRT(1.0_JPRB-PMUCEN*PMUCEN)
  ZPSLOP = SIN(PLOCEN)
  ZPCLOP = COS(PLOCEN)

  IF(N_VMASS <= 0) THEN  ! Not using VMASS lib

    DO JROF=KSTART,KPROF

      PZY5(JROF)=YDGSGEOM%GESLO(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_COSCO)&
       & +YDGSGEOM%GECLO(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_SINCO)
      PZX5(JROF)=YDGSGEOM%GECLO(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_COSCO)&
       & -YDGSGEOM%GESLO(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_SINCO)
      PCOSL25(JROF)=PZY5(JROF)*PZY5(JROF)+PZX5(JROF)*PZX5(JROF)

      PCOSLR5(JROF)=SQRT(PCOSL25(JROF))
      PCOSLR5(JROF)=MAX(PCOSLR5(JROF),ZEPS)

      PZZ5(JROF)=ZPCLOP*PZX5(JROF)+ZPSLOP*PZY5(JROF)
      PZP5(JROF)=ZPSLAP*PSCO5(JROF,KLEV,YDTSCO%M_SINLA)+ZPCLAP*PZZ5(JROF)
      PDI5(JROF)=1.0_JPRB/(PC2P1-PC2M1*PZP5(JROF))

      PYY5(JROF)=PDSTRET*PDI5(JROF)*(-ZPCLOP*PZY5(JROF)+ZPSLOP*PZX5(JROF))
      PXX5(JROF)=PDSTRET*PDI5(JROF)&
       & *(ZPCLAP*PSCO5(JROF,KLEV,YDTSCO%M_SINLA)-ZPSLAP*PZZ5(JROF))

      PCOSLA5(JROF)=SQRT(PXX5(JROF)*PXX5(JROF)+PYY5(JROF)*PYY5(JROF))
      PCOSLA5(JROF)=MAX(PCOSLA5(JROF),ZEPS)

      PZSINLA5(JROF)=-(PC2M1-PC2P1*PZP5(JROF))*PDI5(JROF)
      ZMU5=PZSINLA5(JROF)
      IF (ABS(ZMU5) >= 1.0_JPRB) THEN
        ! * bound PZSINLA5 and ZMU5 in [-1,1].
        ZMU5=SIGN(1.0_JPRB,ZMU5)
        PZSINLA5(JROF)=ZMU5
      ENDIF
      PCCO5(JROF,KLEV,YDTCCO%M_RLAT)=ASIN(ZMU5)
      ! * Provides cos(pcco5(.,.,YYTCCO%M_RLAT)) in [0,1], we then prevent to have 0
      !   and we keep cos(pcco5(.,.,YYTCCO%M_RLAT)) in [zeps,1] to avoid divisions by zero.
      PZCOSLA5(JROF)=MAX(COS(PCCO5(JROF,KLEV,YDTCCO%M_RLAT)),ZEPS)

      PZW5(JROF)=PXX5(JROF)/PCOSLA5(JROF)
      IF (ABS(PZW5(JROF)) >= 1.0_JPRB) THEN
        PZW5(JROF) = SIGN(1.0_JPRB,PZW5(JROF))
      ENDIF
      
      ! * this is equivalent to the expression
      !   " pcco5(.,.,YYTCCO%M_RLON)=mod(pi+sign(1,pyy5)*(acos(pzw5)-pi),2*pi) "
      !   but more understandable.
      !   Provides sin(pcco5(.,.,YYTCCO%M_RLON)) in [-1,1]; we then prevent to have 0
      !   and we keep abs(sin(pcco5(.,.,YYTCCO%M_RLON))) in [zeps,1] to avoid divisions by zero.
      IF (PYY5(JROF) >= 0) THEN
        ! * in this case pcco5(.,.,YYTCCO%M_RLON) is in [0,pi] and sin(pcco5(.,.,YYTCCO%M_RLON)) is in [0,1].
        PCCO5(JROF,KLEV,YDTCCO%M_RLON)=ACOS(PZW5(JROF))
        PZSILON5(JROF)=MAX(ZEPS,SIN(PCCO5(JROF,KLEV,YDTCCO%M_RLON)))
      ELSE
        ! * in this case pcco5(.,.,YYTCCO%M_RLON) is either 0 or in ]pi,2*pi[
        !   and sin(pcco5(.,.,YYTCCO%M_RLON)) is in [-1,0].
        PCCO5(JROF,KLEV,YDTCCO%M_RLON)=MOD(PDEPI-ACOS(PZW5(JROF)),PDEPI)
        PZSILON5(JROF)=-MAX(ZEPS,-SIN(PCCO5(JROF,KLEV,YDTCCO%M_RLON)))
      ENDIF
    ENDDO
      
  ELSE  ! Using VMASS lib

    ! Not yet coded.
    CALL ABOR1(' LARCHE5: VMASS lib not yet coded with NSTTYP=2')

  ENDIF

  IF (KROT == 1) THEN
    DO JROF=KSTART,KPROF
      PDECO5(JROF)=1.0_JPRB/(1.0_JPRB+PSCO5(JROF,KLEV,YDTSCO%M_COPHI))
      P1ST5(JROF) = 1.0_JPRB/PCOSLR5(JROF)

      PRP5(JROF)=(YDGSGEOM%GSQM2(JROF)*PCOSLR5(JROF)&
       & +(1.0_JPRB+YDGSGEOM%GEMU(JROF)*PSCO5(JROF,KLEV,YDTSCO%M_SINLA))&
       & *PSCO5(JROF,KLEV,YDTSCO%M_COSCO)*P1ST5(JROF) )*PDECO5(JROF)
      PRQ5(JROF)=-(YDGSGEOM%GEMU(JROF)+PSCO5(JROF,KLEV,YDTSCO%M_SINLA))&
       &*(PSCO5(JROF,KLEV,YDTSCO%M_SINCO)*P1ST5(JROF) )*PDECO5(JROF)

      P1STT5(JROF)=P1ST5(JROF)/PCOSLA5(JROF)
      PCA5(JROF)=PDSTRET*PDI5(JROF)*(ZPSLAP*PCOSL25(JROF)&
       &-ZPCLAP*PSCO5(JROF,KLEV,YDTSCO%M_SINLA)*PZZ5(JROF))*P1STT5(JROF)
      PSA5(JROF)=-PYY5(JROF)*ZPCLAP*P1STT5(JROF)

      PCCO5(JROF,KLEV,YDTCCO%M_RQX)=PRP5(JROF)*PCA5(JROF)+PRQ5(JROF)*PSA5(JROF)
      PCCO5(JROF,KLEV,YDTCCO%M_RQY)=PRQ5(JROF)*PCA5(JROF)-PRP5(JROF)*PSA5(JROF)
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCHE5',1,ZHOOK_HANDLE)
END SUBROUTINE LARCHE5

